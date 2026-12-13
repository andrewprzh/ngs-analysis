"""Per-unit support and sensitivity analyses for the pooled cell-type enrichment test."""

from collections import defaultdict
from itertools import groupby
from operator import itemgetter

import numpy


def unit_blocks(coords_path, blocks_path, open_text):
    if blocks_path:
        with open_text(blocks_path) as f:
            return dict(row.rstrip("\n").split("\t")[:2] for row in f if not row.startswith("#") and row.strip())
    if not coords_path:
        return {}
    coords = {}
    with open_text(coords_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            unit, x, y = line.split()[:3]
            coords[unit] = (float(x), float(y))
    if not coords:
        return {}
    xy = numpy.asarray(list(coords.values()))
    if not numpy.isfinite(xy).all():
        raise ValueError("Non-finite unit coordinates")
    mid_x, mid_y = numpy.median(xy, axis=0)
    return {u: 2 * int(x >= mid_x) + int(y >= mid_y) for u, (x, y) in coords.items()}


def iter_unit_counts(rows, repeated):
    """Stream grouped caller output. Older tables can repeat a site in several gene blocks."""
    pending = {}
    for vid, group in groupby(rows, key=itemgetter(0)):
        counts = pending.setdefault(vid, {}) if vid in repeated else {}
        for _, unit, t, alt, depth in group:
            if t < 0:
                continue
            key = (t, unit)
            if key in counts:
                counts[key][0] += alt
                counts[key][1] += depth
            else:
                counts[key] = [alt, depth]
        if vid not in repeated:
            yield vid, counts
    yield from pending.items()


def fit_unit_fractions(alt, depth, target):
    """Fit the beta-binomial mean and variance by moments, with a shared intraclass correlation.

    For unit fraction f and depth d, Var(f) = p(1-p) * (1/d + rho*(1-1/d)).
    Estimate rho from the within-group sample variances, then fit each group's mean
    with inverse-variance weights proportional to d / (1 + (d-1)*rho).
    """
    fractions = alt / depth
    numerator = denominator = 0.0
    for group in (target, ~target):
        f, d = fractions[group], depth[group]
        if len(f) < 2:
            return "insufficient_units", None, None, None
        variance = f.var(ddof=1)
        mean = f.mean()
        # Correct the plug-in p(1-p) for the sampling variance of the group mean.
        bernoulli_variance = mean * (1 - mean) + variance / len(f)
        h = numpy.mean(1.0 / d)
        numerator += (len(f) - 1) * (variance - bernoulli_variance * h)
        denominator += (len(f) - 1) * bernoulli_variance * (1 - h)
    if denominator <= 0:
        # Either all informative depths are one or a group's observed fractions are
        # uniformly 0 or 1. In either case these means do not depend on rho.
        return "dispersion_unidentified", None, fractions[target].mean(), fractions[~target].mean()
    rho = numpy.clip(numerator / denominator, 0.0, 1.0)
    weights = depth / (1.0 + (depth - 1) * rho)
    return "estimated", rho, numpy.average(fractions[target], weights=weights[target]), \
        numpy.average(fractions[~target], weights=weights[~target])


def write_models(out, vid, types, unit_kind, counts, significant, blocks):
    if not significant:
        return
    groups = numpy.array([key[0] for key in counts])
    alt, depth = numpy.array(list(counts.values()), dtype=numpy.int64).T
    block_ids = [blocks.get(unit) for _, unit in counts]
    complete = bool(blocks) and None not in block_ids
    occupied = sorted(set(block_ids)) if complete else []
    block_ids = numpy.asarray(block_ids)
    for t in significant:
        target = groups == t
        status, rho, p, rest = fit_unit_fractions(alt, depth, target)
        differences = []
        if len(occupied) >= 2:
            for block in occupied:
                keep = block_ids != block
                _, _, left, right = fit_unit_fractions(alt[keep], depth[keep], target[keep])
                if left is not None:
                    differences.append(left - right)
        if not blocks:
            stability = "no_blocks"
        elif not complete:
            stability = "missing_blocks"
        elif len(occupied) < 2:
            stability = "one_block"
        elif len(differences) != len(occupied):
            stability = "insufficient_units"
        else:
            stability = "evaluated"
        fields = [vid, types[t], unit_kind, status, rho, p, rest, None if p is None else p - rest,
                  stability, len(occupied) if complete else None, len(differences),
                  min(differences, default=None), max(differences, default=None)]
        out.write("\t".join("." if v is None else str(v) for v in fields) + "\n")


def write_evidence(out, vid, types, unit_kind, counts):
    support = defaultdict(lambda: [0, 0, 0, 0, 0, 0])
    for (t, _), (alt, depth) in counts.items():
        row = support[t]
        row[0] += alt
        row[1] += depth
        row[2] += 1
        row[3] += int(alt > 0)
        row[4] = max(row[4], alt)
        row[5] = max(row[5], depth)
    for t, name in enumerate(types):
        a, d, covered, positive, largest_alt, largest_depth = support[t]
        fields = [vid, name, unit_kind, a, d, covered, positive,
                  largest_alt / a if a else ".", largest_depth / d if d else "."]
        out.write("\t".join(map(str, fields)) + "\n")
