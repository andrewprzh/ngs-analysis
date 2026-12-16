#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Phase 2 spatial filter: is the alt fraction of a variant spatially autocorrelated?

Barcodes (spots / bins) are aggregated to cells with --barcode_to_cell: alt and depth UMIs are summed per cell, and
every cell covering a variant gets the value alt / depth; cells that do not cover it are left out.
Eligibility depends on the number of covered cells in the supplied tissue coordinates. Moran's I measures
positive spatial autocorrelation on a directed binary k-nearest-neighbour graph. The analytic p and q are a
computational screen. For the final test, reallocate the observed alternate UMIs without replacement among
the fixed callable depths of the same cells. BH uses every coverage-eligible variant (within --restrict_to
if given), with p = 1 for screened-out or failed tests. The output includes test status and graph edge lengths.

Cell coordinates come from --cell_coords (cell, x, y) or are the mean of barcode coordinates (--barcode_coords).
The barcode lines of each variant must be consecutive in --barcode_counts, as call_variants.py writes them.

Output: PREFIX.spatial_sites.tsv, one line per variant.
Run in an environment with SplIsoFind (pip install SplIsoFind).
"""

import argparse
import sys
from collections import defaultdict
from multiprocessing import Pool

import esda
import numpy
import pandas
from libpysal.weights import WSP
from scipy.sparse import csc_matrix, csr_matrix
from scipy.stats import norm
from sklearn.neighbors import NearestNeighbors

from celltype_filter import add_restrict_argument, benjamini_hochberg, load_variant_ids, open_text

CHUNK_LINES = 5000000

# cell coordinates as Spl-IsoFind labels and as an array, set before the worker pool forks
LABELS = None
COORDS = None


def load_two_columns(fname):
    result = {}
    with open_text(fname) as source:
        for line in source:
            if line.startswith("#"):
                continue
            v = line.rstrip("\n").split("\t")
            if len(v) >= 2:
                result[v[0]] = v[1]
    return result


def load_coords(fname):
    coords = {}
    with open_text(fname) as source:
        for line in source:
            if line.startswith("#"):
                continue
            v = line.rstrip("\n").split("\t")
            if len(v) >= 3:
                coords[v[0]] = (float(v[1]), float(v[2]))
    return coords


def spatial_coordinates(args, barcode_to_cell):
    if args.cell_coords:
        return load_coords(args.cell_coords), barcode_to_cell
    sums = defaultdict(lambda: [0.0, 0.0, 0])
    mapped_barcodes = {}
    with open_text(args.barcode_coords) as source:
        for line in source:
            if line.startswith("#"):
                continue
            v = line.rstrip("\n").split("\t")
            cell = barcode_to_cell.get(v[0])
            if cell is None:
                continue
            mapped_barcodes[v[0]] = cell
            s = sums[cell]
            s[0] += float(v[1])
            s[1] += float(v[2])
            s[2] += 1
    return {cell: (x / n, y / n) for cell, (x, y, n) in sums.items()}, mapped_barcodes


class CellValues:
    """Per-variant cell values from barcode counts, kept only for coverage-eligible variants."""
    def __init__(self, tested, min_cells):
        self.tested = tested  # bool per variant of the sites file
        self.min_cells = min_cells
        self.covered = numpy.zeros(len(tested), dtype=numpy.int64)
        self.alt_cells = numpy.zeros(len(tested), dtype=numpy.int64)
        self.seen = numpy.zeros(len(tested), dtype=bool)
        self.eligible = {}  # variant -> (cell indices, alternate counts, callable depths)
        self.unmapped_umis = 0

    def add(self, v, c, alt, depth):
        """Variant, cell (-1: none), alt and depth per barcode line, holding every line of each variant in v."""
        if not len(v):
            return
        blocks = v[numpy.r_[True, v[1:] != v[:-1]]]
        blocks = blocks[blocks >= 0]
        if len(numpy.unique(blocks)) != len(blocks) or self.seen[blocks].any():
            sys.exit("Barcode lines of a variant are not consecutive in the barcode counts file")
        self.seen[blocks] = True
        self.unmapped_umis += int(depth[(v >= 0) & (c < 0)].sum())
        if numpy.any((alt < 0) | (alt > depth)):
            raise ValueError("Barcode counts require 0 <= alt <= depth")
        keep = (v >= 0) & (c >= 0) & (depth > 0)
        keep[keep] = self.tested[v[keep]]
        v, c, alt, depth = v[keep], c[keep], alt[keep], depth[keep]
        if not len(v):
            return
        # barcodes of the same cell are summed; cells are in ascending order within a variant
        order = numpy.lexsort((c, v))
        v, c, alt, depth = v[order], c[order], alt[order], depth[order]
        starts = numpy.flatnonzero(numpy.r_[True, (v[1:] != v[:-1]) | (c[1:] != c[:-1])])
        v, c = v[starts], c[starts]
        alt = numpy.add.reduceat(alt, starts)
        depth = numpy.add.reduceat(depth, starts)
        bounds = numpy.flatnonzero(numpy.r_[True, v[1:] != v[:-1]])
        ends = numpy.r_[bounds[1:], len(v)]
        variants = v[bounds]
        n = ends - bounds
        self.covered[variants] = n
        self.alt_cells[variants] = numpy.add.reduceat((alt > depth / 2).astype(numpy.int64), bounds)
        for i in numpy.flatnonzero(n >= self.min_cells):
            site = slice(bounds[i], ends[i])
            self.eligible[int(variants[i])] = (c[site].astype(numpy.int32), alt[site].copy(), depth[site].copy())


def read_cell_values(fname, barcode_index, barcode_cell, variant_index, cell_values):
    """Stream the barcode counts in chunks; the lines of the last variant of a chunk wait for the next chunk."""
    carry = None
    reader = pandas.read_csv(fname, sep="\t", skiprows=1, header=None, names=["v", "b", "a", "d"],
                             dtype={"v": str, "b": str, "a": numpy.int64, "d": numpy.int64}, chunksize=CHUNK_LINES)
    for chunk in reader:
        if chunk.empty:
            continue
        b = barcode_index.get_indexer(chunk["b"])
        cells = numpy.full(len(b), -1, dtype=numpy.int64)
        mapped = b >= 0
        cells[mapped] = barcode_cell[b[mapped]]
        lines = (variant_index.get_indexer(chunk["v"]), cells,
                 chunk["a"].to_numpy(), chunk["d"].to_numpy())
        if carry is not None:
            lines = tuple(numpy.concatenate([x, y]) for x, y in zip(carry, lines))
        v = lines[0]
        other = numpy.flatnonzero(v != v[-1])
        last = other[-1] + 1 if len(other) else 0
        carry = tuple(x[last:] for x in lines)
        cell_values.add(*(x[:last] for x in lines))
    if carry is not None:
        cell_values.add(*carry)


# Previous fraction-shuffling implementation, retained for internal comparisons.
def analytic_moran(task):
    """Moran's I over Spl-IsoFind's kNN weights, its randomisation z-score and one-sided p-value."""
    from SplIsoFind.spatially_variable import _calculate_weight_matrix_sklearn

    v, cells, values, k = task
    w = _calculate_weight_matrix_sklearn(COORDS[cells], k)
    res = esda.Moran(values, w, transformation="b", permutations=0)
    return v, res.I, res.z_rand, float(norm.sf(res.z_rand))


def permutation_moran(task):
    """Spl-IsoFind's permutation p-value of one variant, seeded as in a single run over all variants."""
    import SplIsoFind

    SplIsoFind.spatially_variable.tqdm = lambda iterable, **kwargs: iterable
    v, vid, cells, values, seed, params = task
    x = csc_matrix((values, (numpy.arange(len(cells)), numpy.zeros(len(cells), dtype=numpy.int64))),
                   shape=(len(cells), 1))
    _, pval, _ = SplIsoFind.sv.moransI_sparse(x, LABELS.iloc[cells], pandas.DataFrame({"Transcript ID": [vid]}),
                                              celltypes=["All"], n_jobs=1, seed=seed, **params)
    return v, float(pval["All"].iloc[0])


def spatial_graph(cells, k):
    # Querying the fitted points without X excludes the point itself, even at tied coordinates.
    locations = COORDS[cells]
    if not numpy.isfinite(locations).all():
        raise ValueError("Non-finite coordinates for a covered cell")
    model = NearestNeighbors(n_neighbors=k, algorithm="kd_tree").fit(locations)
    distances, neighbors = model.kneighbors()
    n = len(cells)
    graph = csr_matrix((numpy.ones(n * k), neighbors.ravel(), numpy.arange(0, n * k + 1, k)),
                       shape=(n, n))
    return graph, distances


def screen_site(task):
    v, cells, alt, depth, k = task
    try:
        graph, distances = spatial_graph(cells, k)
        p95 = numpy.percentile(distances, 95)
        longest = distances.max()
        fractions = alt / depth
        if fractions.max() == fractions.min():
            # No observed spatial variation. Still contributes to the final family.
            return v, numpy.nan, numpy.nan, 1.0, p95, longest, None
        if len(cells) <= 3:
            # The analytic variance needs at least four cells. Go straight to the conditional test.
            score = moran_scores(fractions[:, None], graph)[0]
            return v, score, numpy.nan, numpy.nan, p95, longest, None
        with numpy.errstate(divide="ignore", invalid="ignore"):
            weights = WSP(graph).to_W(silence_warnings=True)
            result = esda.Moran(fractions, weights, transformation="b", permutations=0)
        pvalue = norm.sf(result.z_rand) if numpy.isfinite(result.z_rand) else numpy.nan
        return v, result.I, result.z_rand, pvalue, p95, longest, None
    except (ValueError, ArithmeticError) as error:
        return v, numpy.nan, numpy.nan, numpy.nan, numpy.nan, numpy.nan, str(error)


def moran_scores(fractions, graph):
    """One Moran's I per column, on the same binary graph for observed and simulated maps."""
    # Subtracting the first value before centering also makes a constant column exactly zero.
    centered = fractions - fractions[:1]
    centered -= centered.mean(axis=0)
    numerator = numpy.einsum("ij,ij->j", centered, graph @ centered)
    denominator = numpy.einsum("ij,ij->j", centered, centered)
    scores = numpy.divide(numerator, denominator, out=numpy.zeros_like(numerator), where=denominator > 0)
    return scores * (graph.shape[0] / graph.nnz)


def depth_permutation_pvalue(alt, depth, graph, nperm, rng):
    """One-sided Monte Carlo test conditional on all covered-cell depths and the total alt count."""
    observed = moran_scores((alt / depth)[:, None], graph)[0]
    total_alt = int(alt.sum())
    # Bound temporary matrix size per worker independently of the permutation budget.
    batch_size = max(1, min(256, 262144 // len(depth)))
    extreme = 0
    for start in range(0, nperm, batch_size):
        size = min(batch_size, nperm - start)
        counts = rng.multivariate_hypergeometric(depth, total_alt, size=size)
        scores = moran_scores((counts / depth).T, graph)
        # Ties count in the upper tail, including numerical ties on symmetric graphs.
        extreme += numpy.count_nonzero(scores >= observed - 1e-12)
    return (1 + extreme) / (1 + nperm)


def check_site(task):
    v, cells, alt, depth, k, nperm, seed = task
    try:
        graph, _ = spatial_graph(cells, k)
        pvalue = depth_permutation_pvalue(alt, depth, graph, nperm, numpy.random.default_rng(seed))
        return v, pvalue, None
    except (ValueError, ArithmeticError) as error:
        return v, numpy.nan, str(error)


def fmt(x, form):
    return "NA" if numpy.isnan(x) else form % x


def main():
    global LABELS, COORDS
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sites", required=True, help="PREFIX.sites.tsv from call_variants.py")
    parser.add_argument("--barcode_counts", required=True, help="PREFIX.barcode_counts.tsv.gz from call_variants.py")
    parser.add_argument("--barcode_to_cell", required=True, help="TSV with barcode and cell id")
    coords = parser.add_mutually_exclusive_group(required=True)
    coords.add_argument("--cell_coords", help="TSV with cell id, x, y")
    coords.add_argument("--barcode_coords", help="TSV with barcode, x, y; a cell is placed at the mean of its barcodes")
    add_restrict_argument(parser)
    parser.add_argument("--fdr", type=float, default=0.05, help="BH-adjusted p-value cut-off [%(default)s]")
    parser.add_argument("--check_perm", type=int, default=1000000,
                        help="permutations checking the variants that pass the analytic test [%(default)s]")
    parser.add_argument("--k", type=int, default=10, help="nearest neighbours per covering cell [%(default)s]")
    parser.add_argument("--mincells", type=int, default=50, help="minimum covering cells [%(default)s]")
    # Accept options from older driver invocations without applying fraction-based eligibility.
    parser.add_argument("--mincellspergroup", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--imb", type=float, help=argparse.SUPPRESS)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("-t", "--threads", type=int, default=16)
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()

    if min(args.k, args.mincells, args.check_perm, args.threads) < 1 or args.seed < 0 or not 0 < args.fdr <= 1:
        parser.error("k, mincells, check_perm and threads must be positive, seed >= 0 and 0 < fdr <= 1")
    if args.mincellspergroup is not None or args.imb is not None:
        print("--mincellspergroup and --imb are ignored: spatial eligibility now uses coverage", file=sys.stderr)

    barcode_to_cell = load_two_columns(args.barcode_to_cell)
    coords, barcode_to_cell = spatial_coordinates(args, barcode_to_cell)
    cells = sorted(coords)
    cell_index = {c: i for i, c in enumerate(cells)}
    print("Cells with coordinates: %d" % len(cells), file=sys.stderr)
    LABELS = pandas.DataFrame({"x": [coords[c][0] for c in cells], "y": [coords[c][1] for c in cells]}, index=cells)
    COORDS = LABELS[["x", "y"]].to_numpy()
    barcodes = [b for b, c in barcode_to_cell.items() if c in cell_index]
    barcode_cell = numpy.array([cell_index[barcode_to_cell[b]] for b in barcodes], dtype=numpy.int64)
    barcode_index = pandas.Index(barcodes)
    del barcode_to_cell, coords, barcodes

    # seeds follow the variant index in the sites file, so restricted runs give the same permutation p-values
    all_ids = load_variant_ids(args.sites)
    variant_ids = load_variant_ids(args.sites, args.restrict_to) if args.restrict_to else all_ids
    variant_index = pandas.Index(all_ids)
    tested = numpy.zeros(len(all_ids), dtype=bool)
    tested[variant_index.get_indexer(variant_ids)] = True
    cell_values = CellValues(tested, max(args.mincells, args.k + 1))
    read_cell_values(args.barcode_counts, barcode_index, barcode_cell, variant_index, cell_values)
    print("UMIs in barcodes without a cell: %d" % cell_values.unmapped_umis, file=sys.stderr)
    eligible = sorted(cell_values.eligible)
    print("Variants: %d, coverage-eligible: %d" % (len(variant_ids), len(eligible)), file=sys.stderr)

    n = len(all_ids)
    moran_i, z_scores, pvalues, perm_pvalues = (numpy.full(n, numpy.nan) for _ in range(4))
    qvalues, final_q, edge_p95, edge_max = (numpy.full(n, numpy.nan) for _ in range(4))
    status = numpy.full(n, "ineligible", dtype=object)
    with Pool(args.threads) as pool:
        tasks = ((v, *cell_values.eligible[v], args.k) for v in eligible)
        for v, mi, z, p, p95, longest, error in pool.imap_unordered(screen_site, tasks, chunksize=16):
            moran_i[v], z_scores[v], pvalues[v] = mi, z, p
            edge_p95[v], edge_max[v] = p95, longest
            status[v] = "screened_out" if error is None else "failed"
            if error is not None:
                print(f"{all_ids[v]}: spatial screen failed: {error}", file=sys.stderr)

        # Undefined analytic variance on a variable map should not eliminate its permutation test.
        screen_p = pvalues[eligible]
        qvalues[eligible] = benjamini_hochberg(numpy.where(numpy.isfinite(screen_p), screen_p, 1.0))
        checked = [v for v in eligible if status[v] != "failed"
                   and (qvalues[v] < args.fdr or not numpy.isfinite(pvalues[v]))]
        print(f"Checking {len(checked)} of {len(eligible)} eligible variants with {args.check_perm} permutations",
              file=sys.stderr)
        tasks = ((v, *cell_values.eligible[v], args.k, args.check_perm, args.seed + v) for v in checked)
        for v, p, error in pool.imap_unordered(check_site, tasks):
            if error is None:
                perm_pvalues[v] = p
                status[v] = "tested"
            else:
                status[v] = "failed"
                print(f"{all_ids[v]}: spatial permutation test failed: {error}", file=sys.stderr)

    # Every eligible site occupies a place in BH, including failed and unpermuted sites.
    perm_p = perm_pvalues[eligible]
    final_q[eligible] = benjamini_hochberg(numpy.where(numpy.isfinite(perm_p), perm_p, 1.0))
    passed = 0
    with open(args.output + ".spatial_sites.tsv", "w") as outf:
        outf.write("#variant_id\tcovered_cells\tcells_alt_fraction_gt_0.5\tmoransI\tz_score\tpvalue\tqvalue"
                   "\tperm_pvalue\tfinal_qvalue\tpass\tstatus\tedge_length_p95\tedge_length_max\n")
        for vid in variant_ids:
            v = variant_index.get_loc(vid)
            is_pass = int(status[v] == "tested" and final_q[v] < args.fdr)
            passed += is_pass
            outf.write("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\n" % (
                vid, cell_values.covered[v], cell_values.alt_cells[v], fmt(moran_i[v], "%.4f"),
                fmt(z_scores[v], "%.3f"), fmt(pvalues[v], "%.17g"), fmt(qvalues[v], "%.17g"),
                fmt(perm_pvalues[v], "%.17g"), fmt(final_q[v], "%.17g"), is_pass, status[v],
                fmt(edge_p95[v], "%.6g"), fmt(edge_max[v], "%.6g")))
    print(f"Eligible: {len(eligible)}, tested: {sum(status == 'tested')}, failed: {sum(status == 'failed')}, "
          f"passing final FDR {args.fdr}: {passed}", file=sys.stderr)


if __name__ == "__main__":
    main()
