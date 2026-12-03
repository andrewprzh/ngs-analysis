#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Depth per Visium HD unit (bins, segmented cells) from IsoQuant grouped gene counts.

IsoQuant runs with 8 um spot ids as barcodes (UMIs deduplicated per 8 um bin) and with the read groups of
visium_hd_segmented_cells.py (2 um bin, 16 um bin, cell; NA outside cells), e.g.
  --read_group no_auto barcode file:cells.read_groups.tsv.gz:0:1,2,3
which gives gene_grouped_{barcode,file2_col1,file2_col2,file2_col3}_counts matrices (genes x groups).
--units names them, e.g. bin8=barcode bin2=file2_col1 bin16=file2_col2 cell=file2_col3.

Units named bin8 and bin16 are reported over all bins under tissue (CELLS.binN_coords.tsv.gz, empty bins included),
cell over all segmented cells (CELLS.cell_coords.tsv), other units over the groups that have molecules. The NA group
(reads without a group) is left out of units but counted in the totals.

Outputs:
  PREFIX.UNIT.units.tsv.gz   unit, molecules, genes (and in_tissue, x, y where known);
  PREFIX.depth.tsv           per unit type: units, median and mean molecules and genes, shares with >= 20, 50, 100
                             molecules, molecules in the reported units and their share of all molecules;
  PREFIX.stats.txt           molecules per grouping (they must be equal), molecules in the NA group.
"""

import argparse
import sys

import numpy as np
import pandas as pd

THRESHOLDS = (20, 50, 100)


def read_grouped_counts(prefix, grouping):
    """Molecules and genes per group, and the total, from an IsoQuant grouped gene count matrix (genes x groups)."""
    base = "%s.gene_grouped_%s_counts" % (prefix, grouping)
    groups = pd.read_csv(base + ".barcodes.tsv", sep="\t", header=None, usecols=[0], dtype=str,
                         keep_default_na=False).iloc[:, 0].values
    with open(base + ".matrix.mtx") as inf:
        skip = 0
        for line in inf:
            skip += 1
            if not line.startswith("%"):
                n_genes, n_groups, _ = map(int, line.split())
                break
    entries = pd.read_csv(base + ".matrix.mtx", sep=" ", header=None, skiprows=skip, names=["gene", "group", "count"],
                          dtype={"gene": np.int32, "group": np.int32, "count": np.float64})
    if not np.allclose(entries["count"], np.round(entries["count"])):
        sys.exit("non-integer counts in %s.matrix.mtx" % base)
    if len(groups) != n_groups:
        sys.exit("%s: %d groups in barcodes.tsv, %d in the matrix" % (base, len(groups), n_groups))
    column = entries["group"].values - 1
    molecules = np.bincount(column, weights=entries["count"].values, minlength=n_groups).round().astype(np.int64)
    genes = np.bincount(column[entries["count"].values > 0], minlength=n_groups)
    return pd.DataFrame({"molecules": molecules, "genes": genes}, index=pd.Index(groups, name="#unit"))


def depth_row(name, table, covered, total):
    row = {"units": name, "count": len(table),
           "median_molecules": table["molecules"].median(), "mean_molecules": round(table["molecules"].mean(), 1),
           "median_genes": table["genes"].median()}
    for t in THRESHOLDS:
        row["share_>=%d" % t] = round((table["molecules"] >= t).mean(), 4)
    row["molecules_in_units"] = covered
    row["share_of_molecules"] = round(covered / max(1, total), 4)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--isoquant_prefix", required=True, help="IsoQuant output prefix, e.g. OUT/LABEL/LABEL")
    parser.add_argument("--units", nargs="+", required=True, help="UNIT=GROUPING, e.g. bin8=barcode cell=file2_col3")
    parser.add_argument("--cells", required=True, help="output prefix of visium_hd_segmented_cells.py")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()

    rows, totals = [], []
    for spec in args.units:
        unit, grouping = spec.split("=")
        table = read_grouped_counts(args.isoquant_prefix, grouping)
        total = int(table["molecules"].sum())
        na = int(table["molecules"].get("NA", 0))
        table = table.drop(index="NA", errors="ignore")
        totals.append((unit, grouping, total, na))
        if unit in ("bin8", "bin16"):
            coords = pd.read_csv("%s.%s_coords.tsv.gz" % (args.cells, unit), sep="\t", index_col=0)
            coords = coords[coords["in_tissue"] == 1]
            table = coords.join(table, how="left")
            name = unit + "_in_tissue"
        elif unit == "cell":
            coords = pd.read_csv(args.cells + ".cell_coords.tsv", sep="\t", index_col=0, dtype={"#cell_id": str})
            table = coords[["x", "y"]].join(table, how="left")
            name = unit
        else:
            name = unit + "_with_molecules"
        table = table.fillna({"molecules": 0, "genes": 0})
        table[["molecules", "genes"]] = table[["molecules", "genes"]].astype(np.int64)
        table.index.name = "#unit"
        table.to_csv("%s.%s.units.tsv.gz" % (args.output, unit), sep="\t", float_format="%.1f",
                     compression={"method": "gzip", "compresslevel": 3})
        rows.append(depth_row(name, table, int(table["molecules"].sum()), total))

    depth = pd.DataFrame(rows)
    depth.to_csv(args.output + ".depth.tsv", sep="\t", index=False)
    with open(args.output + ".stats.txt", "w") as outf:
        for unit, grouping, total, na in totals:
            outf.write("%s (%s)\tmolecules %d\tin NA group %d\n" % (unit, grouping, total, na))
    print(open(args.output + ".stats.txt").read() + depth.to_string(index=False))
    if len({total for _, _, total, _ in totals}) > 1:
        sys.exit("molecule totals differ between groupings")


if __name__ == "__main__":
    main()
