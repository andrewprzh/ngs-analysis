#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Phase 2 cell-type filter: is a variant enriched in a cell type?

For every variant from call_variants.py and every cell type, alt and depth UMIs are summed over the barcodes of that
type and compared with all other typed barcodes by a one-sided Fisher's exact test (alt vs other callable UMIs, type vs rest;
computed as the hypergeometric upper tail). P-values are corrected by Benjamini-Hochberg over all variant x type
tests. Untyped counts are reported separately. With --restrict_to only the variants also called in another call
set are tested (e.g. sites called on both sequencing platforms), and BH runs over their tests only.

Outputs:
  PREFIX.celltype_tests.tsv  one line per variant and cell type with depth in the type;
  PREFIX.celltype_sites.tsv  one line per variant: best type, its statistics, all types passing --fdr. A variant
                             whose typed UMIs all fall in one type cannot be tested: that type and its counts are
                             reported with "." statistics and pass 0. Without typed UMIs the type is "." with 0 0.
  PREFIX.celltype_evidence.tsv.gz  per-type molecule counts, unit support and largest unit shares.
  PREFIX.celltype_models.tsv       per-unit effect and spatial block sensitivity for pooled BH hits.
"""

import argparse
import gzip
from collections import defaultdict

import numpy
from scipy.stats import hypergeom

from celltype_evidence import iter_unit_counts, unit_blocks, write_evidence, write_models


def open_text(fname):
    return gzip.open(fname, "rt") if fname.endswith(".gz") else open(fname)


def load_variant_ids(sites, restrict_to=None):
    """Variant ids of a sites.tsv in file order, without repeats; with restrict_to only those also in that sites.tsv."""
    def read_ids(fname):
        with open(fname) as source:
            return [line.rstrip("\n").split("\t")[2] for line in source if not line.startswith("#")]
    variant_ids = list(dict.fromkeys(read_ids(sites)))
    if restrict_to:
        keep = set(read_ids(restrict_to))
        variant_ids = [v for v in variant_ids if v in keep]
    return variant_ids


def add_restrict_argument(parser):
    parser.add_argument("--restrict_to", help="sites.tsv of another call set: test only the variants called there too")


def load_cell_types(fname):
    cell_types = {}
    with open_text(fname) as source:
        for line in source:
            if line.startswith("#"):
                continue
            v = line.rstrip("\n").split("\t")
            if len(v) >= 2 and v[1] not in ("", ".", "NA"):
                if v[0] in cell_types and cell_types[v[0]] != v[1]:
                    raise ValueError(f"Conflicting assignments for {v[0]} in {fname}")
                cell_types[v[0]] = v[1]
    return cell_types


def count_rows(fname, variant_ids, barcode_type, unit_map):
    with open_text(fname) as source:
        for line in source:
            if line.startswith("#"):
                continue
            vid, barcode, alt, depth = line.rstrip("\n").split("\t")
            if vid not in variant_ids:
                continue
            alt, depth = int(alt), int(depth)
            if not 0 <= alt <= depth:
                raise ValueError(f"Invalid alt/depth for {vid}, {barcode}")
            if depth:
                unit = barcode if unit_map is None else unit_map.get(barcode)
                t = barcode_type.get(barcode, -1) if unit is not None else -2
                yield vid, unit, t, alt, depth


def load_variant_type_counts(rows, n_types):
    # The final two columns hold unmapped (-2) and mapped but untyped (-1) UMIs.
    counts = {}
    repeated = set()
    previous = None
    for vid, _, t, a, d in rows:
        if vid != previous:
            if vid in counts:
                repeated.add(vid)
            else:
                counts[vid] = numpy.zeros((2, n_types + 2), dtype=numpy.int64)
            previous = vid
        counts[vid][0, t] += a
        counts[vid][1, t] += d
    return counts, repeated


def benjamini_hochberg(pvalues):
    p = numpy.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = numpy.argsort(p)
    ranked = p[order] * n / numpy.arange(1, n + 1)
    q = numpy.minimum.accumulate(ranked[::-1])[::-1]
    result = numpy.empty(n)
    result[order] = numpy.minimum(q, 1.0)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sites", required=True, help="PREFIX.sites.tsv from call_variants.py")
    parser.add_argument("--barcode_counts", required=True, help="PREFIX.barcode_counts.tsv.gz from call_variants.py")
    parser.add_argument("--cell_types", required=True, help="TSV with barcode and cell type")
    parser.add_argument("--barcode_to_cell", help="barcode to cell/bin TSV; otherwise each barcode is a unit")
    parser.add_argument("--unit_label", help="unit name in output (e.g. RCTD-labelled 8 um bin)")
    block_input = parser.add_mutually_exclusive_group()
    block_input.add_argument("--cell_coords", help="unit, x, y TSV for four coordinate-median spatial blocks")
    block_input.add_argument("--unit_blocks", help="unit, block TSV defining spatial blocks in advance")
    add_restrict_argument(parser)
    parser.add_argument("--fdr", type=float, default=0.05, help="BH-adjusted p-value cut-off [%(default)s]")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()

    cell_types = load_cell_types(args.cell_types)
    unit_map = load_cell_types(args.barcode_to_cell) if args.barcode_to_cell else None
    if unit_map is not None:
        cell_types = {b: t for b, t in cell_types.items() if b in unit_map}
        unit_types = {}
        for barcode, label in cell_types.items():
            unit = unit_map[barcode]
            if unit_types.setdefault(unit, label) != label:
                parser.error(f"unit {unit} has conflicting type labels")
        del unit_types
    unit_kind = args.unit_label or ("mapped unit" if unit_map is not None else "barcode")
    blocks = unit_blocks(args.cell_coords, args.unit_blocks, open_text)
    types = sorted(set(cell_types.values()))
    type_index = {t: i for i, t in enumerate(types)}
    # a site covered by two loci used to be reported twice; its barcode counts are summed
    variant_ids = load_variant_ids(args.sites, args.restrict_to)
    variant_set = set(variant_ids)
    barcode_type = {b: type_index[t] for b, t in cell_types.items()}
    del cell_types
    rows = count_rows(args.barcode_counts, variant_set, barcode_type, unit_map)
    counts, repeated = load_variant_type_counts(rows, len(types))

    # one test per variant and type with depth in the type and in the rest
    tests = []  # (variant id, type index, alt_t, depth_t, alt_rest, depth_rest)
    for vid in variant_ids:
        if vid not in counts:
            continue
        alt, depth = counts[vid][:, :len(types)]
        alt_total, depth_total = alt.sum(), depth.sum()
        for t in numpy.flatnonzero(depth):
            if depth_total - depth[t] > 0:
                tests.append((vid, t, alt[t], depth[t], alt_total - alt[t], depth_total - depth[t]))
    if tests:
        a = numpy.array([x[2] for x in tests])
        d = numpy.array([x[3] for x in tests])
        ar = numpy.array([x[4] for x in tests])
        dr = numpy.array([x[5] for x in tests])
        # P(X >= a) for X ~ Hypergeom(population = d + dr, successes = a + ar, draws = d)
        pvalues = hypergeom.sf(a - 1, d + dr, a + ar, d)
        qvalues = benjamini_hochberg(pvalues)
        # odds ratio with 0.5 pseudocounts
        odds = ((a + 0.5) * (dr - ar + 0.5)) / ((d - a + 0.5) * (ar + 0.5))
    else:
        pvalues = qvalues = odds = numpy.zeros(0)

    by_variant = defaultdict(list)
    with open(args.output + ".celltype_tests.tsv", "w") as outf:
        outf.write("#variant_id\tcell_type\talt_umis\tdepth_umis\talt_umis_rest\tdepth_umis_rest\tvaf\tvaf_rest"
                   "\todds_ratio\tpvalue\tqvalue\n")
        for i, (vid, t, a_t, d_t, a_r, d_r) in enumerate(tests):
            outf.write("%s\t%s\t%d\t%d\t%d\t%d\t%.4f\t%.4f\t%.3f\t%s\t%s\n" %
                       (vid, types[t], a_t, d_t, a_r, d_r, a_t / d_t, a_r / d_r, odds[i], pvalues[i], qvalues[i]))
            by_variant[vid].append(i)

    significant_types = {}
    empty = numpy.zeros((2, len(types) + 2), dtype=numpy.int64)
    with open(args.output + ".celltype_sites.tsv", "w") as outf:
        outf.write("#variant_id\tbest_cell_type\talt_umis\tdepth_umis\tvaf\tvaf_rest\todds_ratio\tpvalue\tqvalue"
                   "\tsignificant_cell_types\tpass\tuntyped_alt_umis\tuntyped_depth_umis\tunmapped_alt_umis"
                   "\tunmapped_depth_umis\tmin_comparator_depth\tmax_comparator_vaf\n")
        for vid in variant_ids:
            totals = counts.get(vid, empty)
            alt, depth = totals[:, :len(types)]
            covered = numpy.flatnonzero(depth)
            idx = by_variant.get(vid)
            t = None
            if idx:
                best = min(idx, key=lambda i: (pvalues[i], -odds[i]))
                _, t, a_t, d_t, a_r, d_r = tests[best]
                hits = [tests[i][1] for i in sorted(idx, key=lambda i: pvalues[i]) if qvalues[i] < args.fdr]
                if hits:
                    significant_types[vid] = hits
                fields = [types[t], a_t, d_t, f"{a_t / d_t:.4f}", f"{a_r / d_r:.4f}", f"{odds[best]:.3f}",
                          pvalues[best], qvalues[best], ",".join(types[h] for h in hits) or ".", int(bool(hits))]
            elif len(covered):
                t = covered[0]
                fields = [types[t], alt[t], depth[t], f"{alt[t] / depth[t]:.4f}", ".", ".", ".", ".", ".", 0]
            else:
                fields = [".", 0, 0, ".", ".", ".", ".", ".", ".", 0]
            min_depth = max_vaf = "."
            if t is not None and len(types) > 1:
                other = numpy.arange(len(types)) != t
                min_depth = depth[other].min()
                observed = other & (depth > 0)
                if observed.any():
                    max_vaf = (alt[observed] / depth[observed]).max()
            fields.extend([*totals[:, -1], *totals[:, -2], min_depth, max_vaf])
            outf.write("\t".join(map(str, [vid, *fields])) + "\n")

    del counts, tests, by_variant
    with gzip.open(args.output + ".celltype_evidence.tsv.gz", "wt", compresslevel=1) as evidence, \
            open(args.output + ".celltype_models.tsv", "w") as models:
        evidence.write("#variant_id\tcell_type\tunit\talt_umis\tdepth_umis\tcovered_units\talt_positive_units"
                       "\tlargest_alt_unit_share\tlargest_depth_unit_share\n")
        models.write("#variant_id\tcell_type\tunit\tmodel_status\trho\ttype_vaf\trest_vaf\tvaf_difference"
                     "\tblock_status\toccupied_blocks\testimable_omissions\tmin_omit_difference\tmax_omit_difference\n")
        rows = count_rows(args.barcode_counts, variant_set, barcode_type, unit_map)
        seen = set()
        for vid, unit_counts in iter_unit_counts(rows, repeated):
            seen.add(vid)
            write_evidence(evidence, vid, types, unit_kind, unit_counts)
            write_models(models, vid, types, unit_kind, unit_counts, significant_types.get(vid), blocks)
        for vid in variant_ids:
            if vid not in seen:
                write_evidence(evidence, vid, types, unit_kind, {})
    print(f"Variants: {len(variant_ids)}, pooled type-versus-rest tests: {len(qvalues)}, "
          f"variants passing FDR {args.fdr}: {len(significant_types)}")


if __name__ == "__main__":
    main()
