#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Barcode to cell tables from a cell annotation, for any platform (generalises make_stereo_cell_tables.py).

Inputs:
  --cells           cell annotation, CSV or TSV with a header (or name the columns of a headerless file with
                    --cells_header); one row per cell, --cell_column is the cell id;
  --barcode_to_cell optional TSV with a header mapping barcodes to cell ids (e.g. Visium HD 2 um bins to segmented
                    cells); without it, a barcode is its own cell (single-cell, Visium spots, Visium HD 8 um bins).
Cell ids are compared without a trailing "-1" and with numbers as integers (91689.0 == 91689).

A cell has a type when --type_column is given, the cell is a singlet (if --singlet_column is given), the type maps
through --type_map (if given) and is in --types (if given); otherwise its type is NA. With --region_column, the
region maps through --region_map (if given), and cells without a region or with one in --exclude_regions are
dropped. --barcoded_reads keeps only barcodes that occur in IsoQuant barcoded reads tables.

Outputs:
  PREFIX.barcode2spot.tsv     barcode, cell_id, cell_type, region (IsoQuant --barcode2spot FILE:0:COLUMNS);
  PREFIX.barcode_types.tsv    barcode, cell type, typed cells only (celltype_filter.py, region_filter.py);
  PREFIX.barcode_to_cell.tsv  barcode, cell_id (spatial_filter.py);
  PREFIX.cell_coords.tsv      cell_id, x, y, with --x_column and --y_column (spatial_filter.py);
  PREFIX.stats.txt            counts.

--check_labeled_allinfo compares with a labelled allinfo (column 3 TYPE_REGION, column 4 barcode; untyped is
"other") on 1% of reads, and exits with an error below --min_agreement. Only the parts of the label this run
assigns are compared: the type, and the region when --region_column is given.
"""

import argparse
import csv
import gzip
import sys
import zlib
from collections import Counter

NO_TYPE = "NA"
CHECK_NO_TYPE = "other"


def open_text(fname):
    return gzip.open(fname, "rt") if fname.endswith(".gz") else open(fname)


def norm_id(value):
    if value.endswith("-1"):
        value = value[:-2]
    try:
        return str(int(float(value)))
    except ValueError:
        return value


def load_map(fname):
    """Two-column TSV without header: value -> mapped value."""
    mapping = {}
    for line in open_text(fname):
        if line.startswith("#") or not line.strip():
            continue
        v = line.rstrip("\n").split("\t")
        mapping[v[0]] = v[1]
    return mapping


def read_rows(fname, header):
    """Rows of a CSV or TSV (told apart by the first line) as dicts."""
    with open_text(fname) as f:
        delimiter = "\t" if "\t" in f.readline() else ","
    f = open_text(fname)
    if header:
        return csv.DictReader(f, fieldnames=header.split(","), delimiter=delimiter)
    return csv.DictReader(f, delimiter=delimiter)


def load_cells(args, stats):
    type_map = load_map(args.type_map) if args.type_map else None
    region_map = load_map(args.region_map) if args.region_map else None
    types = set(args.types.split(",")) if args.types else None
    exclude = set(args.exclude_regions.split(",")) if args.exclude_regions else set()
    cells = {}
    for row in read_rows(args.cells, args.cells_header):
        if args.sample_column and row[args.sample_column] != args.sample:
            continue
        stats["annotated cells"] += 1
        cell_type = NO_TYPE
        if args.type_column and (not args.singlet_column or row[args.singlet_column] == args.singlet_value):
            cell_type = row[args.type_column]
            if type_map is not None:
                cell_type = type_map.get(cell_type, NO_TYPE)
            if not cell_type or (types is not None and cell_type not in types):
                cell_type = NO_TYPE
        region = NO_TYPE
        if args.region_column:
            region = row[args.region_column]
            if region_map is not None:
                region = region_map.get(region.replace(" ", "_"), "")
            if not region or region in exclude:
                stats["cells dropped for region"] += 1
                continue
        xy = (row[args.x_column], row[args.y_column]) if args.x_column else None
        cells[norm_id(row[args.cell_column])] = (cell_type, region, xy)
    return cells


def load_read_barcodes(fnames):
    barcodes = set()
    for fname in fnames:
        for line in open_text(fname):
            if line.startswith("#") or line.startswith("read_id\t"):
                continue
            barcodes.add(line.split("\t", 2)[1])
    barcodes.discard("*")
    return barcodes


def barcode_cells(args, cells):
    """Yield (barcode, cell id) for every barcode of a kept cell."""
    if not args.barcode_to_cell:
        for cell in cells:
            yield cell, cell
        return
    for row in read_rows(args.barcode_to_cell, None):
        cell = norm_id(row[args.map_cell_column])
        if cell in cells:
            yield norm_id(row[args.map_barcode_column]), cell


def check_labeled_allinfo(args, barcode_labels):
    checked = same = 0
    for line in open_text(args.check_labeled_allinfo):
        v = line.split("\t", 4)
        if zlib.crc32(v[0].encode()) % 100 != 0:
            continue
        checked += 1
        expected_type, expected_region = v[2].split("_", 1)
        label = barcode_labels.get(v[3])
        if label is None:
            continue
        cell_type = CHECK_NO_TYPE if label[0] == NO_TYPE else label[0]
        if cell_type == expected_type and (not args.region_column or label[1] == expected_region):
            same += 1
    return checked, same


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cells", required=True, help="cell annotation CSV / TSV")
    parser.add_argument("--cells_header", help="comma-separated column names of a headerless --cells")
    parser.add_argument("--cell_column", required=True, help="cell id column of --cells")
    parser.add_argument("--sample_column", help="keep only rows with --sample in this column")
    parser.add_argument("--sample")
    parser.add_argument("--type_column", help="cell type column")
    parser.add_argument("--singlet_column", help="type only cells with --singlet_value in this column")
    parser.add_argument("--singlet_value", default="singlet")
    parser.add_argument("--type_map", help="TSV: annotated type -> reported type; unlisted types become NA")
    parser.add_argument("--types", help="comma-separated types to keep; others become NA")
    parser.add_argument("--region_column", help="region column; cells without a region are dropped")
    parser.add_argument("--region_map", help="TSV: annotated region -> reported region (spaces read as _); "
                                             "cells of unlisted regions are dropped")
    parser.add_argument("--exclude_regions", help="comma-separated regions whose cells are dropped")
    parser.add_argument("--x_column", help="x coordinate column")
    parser.add_argument("--y_column", help="y coordinate column")
    parser.add_argument("--barcode_to_cell", help="TSV with a header: barcode -> cell id")
    parser.add_argument("--map_barcode_column", default="barcode")
    parser.add_argument("--map_cell_column", default="CellID-original")
    parser.add_argument("--barcoded_reads", nargs="+", help="keep only barcodes of these IsoQuant barcoded reads")
    parser.add_argument("--check_labeled_allinfo", help="labelled allinfo to compare with")
    parser.add_argument("--min_agreement", type=float, default=0.99, help="[%(default)s]")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()
    if bool(args.x_column) != bool(args.y_column):
        parser.error("give both --x_column and --y_column, or neither")

    stats = Counter()
    cells = load_cells(args, stats)
    read_barcodes = load_read_barcodes(args.barcoded_reads) if args.barcoded_reads else None
    barcode_labels = {}
    cells_with_barcodes = set()
    with open(args.output + ".barcode2spot.tsv", "w") as spot_out, \
            open(args.output + ".barcode_types.tsv", "w") as type_out, \
            open(args.output + ".barcode_to_cell.tsv", "w") as cell_out:
        spot_out.write("#barcode\tcell_id\tcell_type\tregion\n")
        type_out.write("#barcode\tcell_type\n")
        cell_out.write("#barcode\tcell_id\n")
        for barcode, cell in barcode_cells(args, cells):
            stats["barcodes of kept cells"] += 1
            if read_barcodes is not None and barcode not in read_barcodes:
                continue
            cell_type, region = cells[cell][:2]
            stats["written barcodes"] += 1
            cells_with_barcodes.add(cell)
            barcode_labels[barcode] = (cell_type, region)
            spot_out.write("%s\t%s\t%s\t%s\n" % (barcode, cell, cell_type, region))
            cell_out.write("%s\t%s\n" % (barcode, cell))
            if cell_type != NO_TYPE:
                stats["written typed barcodes"] += 1
                type_out.write("%s\t%s\n" % (barcode, cell_type))
    if args.x_column:
        with open(args.output + ".cell_coords.tsv", "w") as outf:
            outf.write("#cell_id\tx\ty\n")
            for cell in sorted(cells_with_barcodes):
                outf.write("%s\t%s\t%s\n" % (cell, cells[cell][2][0], cells[cell][2][1]))

    stats["kept cells"] = len(cells)
    stats["typed cells"] = sum(1 for c in cells.values() if c[0] != NO_TYPE)
    stats["kept cells with written barcodes"] = len(cells_with_barcodes)
    if read_barcodes is not None:
        stats["read barcodes"] = len(read_barcodes)
    with open(args.output + ".stats.txt", "w") as outf:
        for key in ["annotated cells", "cells dropped for region", "kept cells", "typed cells", "read barcodes",
                    "barcodes of kept cells", "written barcodes", "written typed barcodes",
                    "kept cells with written barcodes"]:
            outf.write("%s\t%d\n" % (key, stats[key]))
        for t, n in sorted(Counter(c[0] for c in cells.values()).items()):
            outf.write("cells of type %s\t%d\n" % (t, n))
        if args.region_column:
            for r, n in sorted(Counter(c[1] for c in cells.values()).items()):
                outf.write("cells of region %s\t%d\n" % (r, n))
        if args.check_labeled_allinfo:
            checked, same = check_labeled_allinfo(args, barcode_labels)
            agreement = same / max(1, checked)
            outf.write("labelled allinfo reads checked\t%d\n" % checked)
            outf.write("of them with the same label\t%d\n" % same)
            outf.write("agreement\t%.5f\n" % agreement)
    print(open(args.output + ".stats.txt").read(), end="")
    if args.check_labeled_allinfo and agreement < args.min_agreement:
        sys.exit("agreement with %s is %.4f, below %g" % (args.check_labeled_allinfo, agreement, args.min_agreement))


if __name__ == "__main__":
    main()
