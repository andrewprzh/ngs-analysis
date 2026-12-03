#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Export a labelled single-cell AnnData (e.g. a CELLxGENE h5ad) as an RCTD reference: raw counts and cell types.

Raw counts are taken from .raw.X when present, otherwise from .X (checked to be integers). Cells without a label are
dropped; types with fewer than --min_cells cells are dropped (RCTD needs 25); types with more than --max_cells cells
are subsampled (RCTD's own default cap is 10,000 per type), with --seed. Gene ids are Ensembl ids without versions.

Outputs: PREFIX.counts.mtx.gz (genes x cells), PREFIX.genes.tsv.gz, PREFIX.cells.tsv.gz (cell, type), PREFIX.stats.txt.
"""

import argparse
import gzip

import anndata as ad
import numpy as np
from scipy import io, sparse


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--h5ad", required=True, help="labelled AnnData")
    parser.add_argument("--label_column", required=True, help="obs column with cell types")
    parser.add_argument("--min_cells", type=int, default=25, help="drop types with fewer cells [%(default)s]")
    parser.add_argument("--max_cells", type=int, default=10000, help="subsample types to this many cells [%(default)s]")
    parser.add_argument("--seed", type=int, default=0, help="subsampling seed [%(default)s]")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()

    adata = ad.read_h5ad(args.h5ad, backed="r")
    labels = adata.obs[args.label_column].astype(str)
    labels = labels[(labels != "nan") & (labels != "")]
    counts = labels.value_counts()
    rng = np.random.default_rng(args.seed)
    keep = []
    for cell_type, n in counts.items():
        if n < args.min_cells:
            continue
        cells = np.flatnonzero(labels.values == cell_type)
        if n > args.max_cells:
            cells = rng.choice(cells, args.max_cells, replace=False)
        keep.extend(labels.index[cells])
    keep_idx = np.sort(adata.obs_names.get_indexer(keep))

    use_raw = adata.raw is not None
    matrix = (adata.raw.X if use_raw else adata.X)[keep_idx, :]
    matrix = sparse.csr_matrix(matrix)
    if not np.allclose(matrix.data, np.round(matrix.data)):
        raise SystemExit("counts in %s are not integers" % ("raw.X" if use_raw else "X"))
    genes = (adata.raw.var_names if use_raw else adata.var_names).str.replace(r"\.\d+$", "", regex=True)
    cells = adata.obs_names[keep_idx]
    cell_types = labels.loc[cells]

    with gzip.open(args.output + ".counts.mtx.gz", "wb", compresslevel=3) as outf:
        io.mmwrite(outf, matrix.T.tocsc().astype(np.int32), field="integer")
    with gzip.open(args.output + ".genes.tsv.gz", "wt") as outf:
        outf.write("".join(g + "\n" for g in genes))
    with gzip.open(args.output + ".cells.tsv.gz", "wt") as outf:
        outf.write("cell\ttype\n" + "".join("%s\t%s\n" % (c, t) for c, t in zip(cells, cell_types)))
    with open(args.output + ".stats.txt", "w") as outf:
        outf.write("counts from\t%s\ncells\t%d\ngenes\t%d\n" % ("raw.X" if use_raw else "X", len(cells), len(genes)))
        for cell_type, n in counts.items():
            outf.write("%s\t%d\t%d\n" % (cell_type, n, int((cell_types == cell_type).sum())))
    print(open(args.output + ".stats.txt").read(), end="")


if __name__ == "__main__":
    main()
