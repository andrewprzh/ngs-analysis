#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Bin and cell tables from a Space Ranger (>= 4.0) Visium HD run with nucleus segmentation.

Input: the Space Ranger outs folder (barcode_mappings.parquet with square_002um, square_008um, square_016um, cell_id,
in_nucleus, in_cell; binned_outputs/square_XXXum/spatial/tissue_positions.parquet). Space Ranger ids lose their "-1"
suffix, so they match spot ids of IsoQuant barcoded reads tables (visium_hd_spot_barcodes.py).

Outputs:
  PREFIX.bin2um_to_cell.tsv.gz  2 um bin, cell_id, in_nucleus (bins inside a segmented cell only);
  PREFIX.cell_coords.tsv        cell_id, x, y (mean full-resolution pixel column and row of its 2 um bins), bins;
  PREFIX.bin8_coords.tsv.gz     8 um bin, in_tissue, x, y (full-resolution pixels), and the same for 16 um bins;
  PREFIX.read_groups.tsv.gz     with --barcoded_reads_2um: read_id, 2 um bin, 16 um bin, cell_id (NA outside cells), for
                                IsoQuant --read_group file:PREFIX.read_groups.tsv.gz:0:1,2,3; 16 um bins and cells come
                                from Space Ranger's barcode mappings of the read's 2 um bin;
  PREFIX.stats.txt              cells, bins per cell, share of in-tissue 2 um bins inside cells, reads per group.

--barcoded_reads_8um (the IsoQuant input, same reads in the same order as --barcoded_reads_2um) is used to check that
Space Ranger's 8 um bin of every read's 2 um bin is the read's 8 um spot id.

--check_barcoded_reads compares an IsoQuant barcoded reads table with 8 um spot ids against Space Ranger: the share of
reads in 8 um bins under tissue, and the Pearson correlation of reads per bin with Space Ranger UMIs per bin (raw
matrix, log1p), also for the transposed spot ids. It exits with an error below --min_in_tissue or --min_correlation.
"""

import argparse
import gzip
import os
import sys
from collections import Counter

import h5py
import numpy as np
import pandas as pd


def strip_suffix(ids):
    return ids.str.replace(r"-1$", "", regex=True)


def transposed(spot):
    prefix, size, row, col = spot.split("_")
    return "_".join((prefix, size, col, row))


def tissue_positions(outs, size):
    t = pd.read_parquet(os.path.join(outs, "binned_outputs", "square_%03dum" % size, "spatial",
                                     "tissue_positions.parquet"))
    t["barcode"] = strip_suffix(t["barcode"])
    return t


def spaceranger_umis(outs, size):
    with h5py.File(os.path.join(outs, "binned_outputs", "square_%03dum" % size, "raw_feature_bc_matrix.h5")) as h5:
        barcodes = [b.decode().removesuffix("-1") for b in h5["matrix/barcodes"][:]]
        indptr = h5["matrix/indptr"][:]
        cumulative = np.concatenate(([0], np.cumsum(h5["matrix/data"][:], dtype=np.int64)))
    return pd.Series(cumulative[indptr[1:]] - cumulative[indptr[:-1]], index=barcodes)


def check_barcoded_reads(fname, bins8, outs, stats):
    reads = Counter()
    with gzip.open(fname, "rt") as inf:
        for line in inf:
            if line.startswith("#") or line.startswith("read_id\t"):
                continue
            reads[line.split("\t", 2)[1]] += 1
    in_tissue = set(bins8.loc[bins8["in_tissue"] == 1, "barcode"])
    umis = spaceranger_umis(outs, 8)
    results = {}
    for name, counts in (("as is", reads), ("transposed", Counter({transposed(k): v for k, v in reads.items()}))):
        total = sum(counts.values())
        tissue_share = sum(v for k, v in counts.items() if k in in_tissue) / max(1, total)
        ours = pd.Series(counts).reindex(umis.index, fill_value=0)
        shown = (ours > 0) | (umis > 0)
        corr = np.corrcoef(np.log1p(ours[shown]), np.log1p(umis[shown]))[0, 1]
        results[name] = (tissue_share, corr)
        stats.append(("reads in 8 um bins under tissue (%s)" % name, "%.4f" % tissue_share))
        stats.append(("correlation with Space Ranger UMIs per 8 um bin (%s)" % name, "%.4f" % corr))
    stats.append(("barcoded reads checked", sum(reads.values())))
    return results["as is"]


def read_groups(reads_2um, reads_8um, mappings, output, stats, chunk_size=5000000):
    """Write read_id, 2 um bin, 16 um bin and cell (NA outside cells) for every read of the 2 um barcoded reads table;
    count reads whose 8 um spot id differs from Space Ranger's 8 um bin of their 2 um bin."""
    by_bin = mappings.set_index("square_002um")
    cell = by_bin["cell_id"].where(by_bin["in_cell"].astype(bool) & by_bin["cell_id"].notna())
    cell = strip_suffix(cell.dropna().astype(str))
    columns = dict(sep="\t", comment=None, header=None, usecols=[0, 1], names=["read_id", "bin"], dtype=str,
                   chunksize=chunk_size)
    reads, in_cells, unknown, checked, mismatched, not_aligned = 0, 0, 0, 0, 0, 0
    chunks8 = pd.read_csv(reads_8um, skiprows=1, **columns) if reads_8um else None
    with gzip.open(output + ".read_groups.tsv.gz", "wt", compresslevel=3) as outf:
        outf.write("#read_id\tbin_2um\tbin_16um\tcell_id\n")
        for chunk in pd.read_csv(reads_2um, skiprows=1, **columns):
            bin16 = chunk["bin"].map(by_bin["square_016um"])
            known = bin16.notna()
            unknown += int((~known).sum())
            chunk = chunk[known].assign(bin16=bin16[known], cell=chunk.loc[known, "bin"].map(cell).fillna("NA"))
            reads += len(chunk)
            in_cells += int((chunk["cell"] != "NA").sum())
            chunk[["read_id", "bin", "bin16", "cell"]].to_csv(outf, sep="\t", header=False, index=False)
            if chunks8 is not None:
                chunk8 = next(chunks8, None)
                if chunk8 is None or len(chunk8) != len(known) or not (chunk8["read_id"].values[known.values] ==
                                                                        chunk["read_id"].values).all():
                    not_aligned += 1
                    chunks8 = None
                    continue
                expected = chunk["bin"].map(by_bin["square_008um"])
                checked += len(chunk)
                mismatched += int((expected.values != chunk8["bin"].values[known.values]).sum())
    stats.append(("reads in read groups", reads))
    stats.append(("reads in cells", in_cells))
    stats.append(("reads with a 2 um bin unknown to Space Ranger (left out)", unknown))
    if reads_8um:
        stats.append(("reads checked against 8 um spot ids", checked if not not_aligned else "tables not aligned"))
        stats.append(("reads whose 8 um spot id differs from Space Ranger", mismatched))
    return mismatched == 0 and not not_aligned


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--spaceranger_outs", required=True, help="Space Ranger outs folder")
    parser.add_argument("--check_barcoded_reads", help="IsoQuant barcoded reads table with 8 um spot ids")
    parser.add_argument("--barcoded_reads_2um", help="barcoded reads table with 2 um spot ids: write read groups")
    parser.add_argument("--barcoded_reads_8um", help="the same reads with 8 um spot ids, to check the bin nesting")
    parser.add_argument("--min_in_tissue", type=float, default=0.95,
                        help="minimal share of checked reads in bins under tissue [%(default)s]")
    parser.add_argument("--min_correlation", type=float, default=0.9,
                        help="minimal correlation of reads and Space Ranger UMIs per 8 um bin [%(default)s]")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()
    outs = args.spaceranger_outs

    mappings = pd.read_parquet(os.path.join(outs, "barcode_mappings.parquet"))
    for column in ("square_002um", "square_008um", "square_016um"):
        mappings[column] = strip_suffix(mappings[column])
    in_cell = mappings[mappings["in_cell"].astype(bool) & mappings["cell_id"].notna()].copy()
    in_cell["cell_id"] = strip_suffix(in_cell["cell_id"].astype(str))
    in_cell["in_nucleus"] = in_cell["in_nucleus"].astype(bool).astype(int)
    in_cell[["square_002um", "cell_id", "in_nucleus"]].rename(columns={"square_002um": "#bin_2um"}).to_csv(
        args.output + ".bin2um_to_cell.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 3})

    bins2 = tissue_positions(outs, 2).set_index("barcode")
    cell_bins = in_cell.join(bins2[["pxl_col_in_fullres", "pxl_row_in_fullres"]], on="square_002um")
    cells = cell_bins.groupby("cell_id").agg(x=("pxl_col_in_fullres", "mean"), y=("pxl_row_in_fullres", "mean"),
                                             bins=("square_002um", "size"))
    cells.reset_index().rename(columns={"cell_id": "#cell_id"}).to_csv(args.output + ".cell_coords.tsv", sep="\t",
                                                                      index=False, float_format="%.1f")

    bins8 = tissue_positions(outs, 8)
    for size, table in ((8, bins8), (16, tissue_positions(outs, 16))):
        table[["barcode", "in_tissue", "pxl_col_in_fullres", "pxl_row_in_fullres"]].set_axis(
            ["#bin", "in_tissue", "x", "y"], axis=1).to_csv(args.output + ".bin%d_coords.tsv.gz" % size, sep="\t",
                                                            index=False, float_format="%.1f",
                                                            compression={"method": "gzip", "compresslevel": 3})

    tissue2 = int(bins2["in_tissue"].sum())
    stats = [("cells", len(cells)),
             ("2 um bins per cell, median", "%.0f" % cells["bins"].median()),
             ("2 um bins per cell, mean", "%.1f" % cells["bins"].mean()),
             ("2 um bins under tissue", tissue2),
             ("2 um bins in cells", len(in_cell)),
             ("2 um bins in nuclei", int(in_cell["in_nucleus"].sum())),
             ("share of 2 um bins under tissue in cells",
              "%.4f" % (bins2.loc[in_cell["square_002um"], "in_tissue"].sum() / max(1, tissue2))),
             ("8 um bins under tissue", int(bins8["in_tissue"].sum()))]
    failed = False
    if args.check_barcoded_reads:
        tissue_share, corr = check_barcoded_reads(args.check_barcoded_reads, bins8, outs, stats)
        failed = tissue_share < args.min_in_tissue or corr < args.min_correlation
    nested = True
    if args.barcoded_reads_2um:
        nested = read_groups(args.barcoded_reads_2um, args.barcoded_reads_8um, mappings, args.output, stats)
    with open(args.output + ".stats.txt", "w") as outf:
        for key, value in stats:
            outf.write("%s\t%s\n" % (key, value))
    print(open(args.output + ".stats.txt").read(), end="")
    if not nested:
        sys.exit("8 um spot ids of reads do not match Space Ranger's 8 um bins of their 2 um bins")
    if failed:
        sys.exit("spot ids do not match Space Ranger: share under tissue %.4f (min %g), correlation %.4f (min %g)"
                 % (tissue_share, args.min_in_tissue, corr, args.min_correlation))


if __name__ == "__main__":
    main()
