"""Reproducible GL261 controls, exonic SNV panels and cell-level carrier truth."""
import bisect
import random
from types import SimpleNamespace

import numpy as np
import pandas as pd

from simulate_barcoded_mutations import (SNV, Variant, VariantSampler, build_exon_index,
                                          merge_intervals, write_vcf)

PATTERNS = ("global", "tumor_region", "tumor_cells", "tumor_spatial")


def masks(config, cells):
    # All comparisons are on cell centroids, even at the edge of a patch.
    side = config["side"]
    radius = 2 * side * np.sqrt(config["tumor_fraction"] / np.pi)
    x = (cells.x.to_numpy() - side) / radius
    y = (cells.y.to_numpy() - side) / radius
    tumor = cells.region.to_numpy() == "tumor"
    carriers = {"global": np.ones(len(cells), dtype=bool), "tumor_region": tumor,
                "tumor_cells": tumor & (cells.cell_type.to_numpy() == "Tumour")}
    halves = {"upper": y < 0, "lower": y >= 0, "left": x < 0, "right": x >= 0}
    for name, mask in halves.items():
        carriers[name] = tumor & mask
    for v in ("upper", "lower"):
        for h in ("left", "right"):
            carriers[v + "_" + h] = tumor & halves[v] & halves[h]
    for name, dx, dy in (("upper", 0, -.5), ("lower", 0, .5), ("left", -.5, 0), ("right", .5, 0)):
        carriers["patch_" + name] = tumor & ((x - dx)**2 + (y - dy)**2 <= .4**2)
    if not all(mask.any() for mask in carriers.values()):
        raise ValueError("Empty spatial mask. Increase slide size or tumor fraction")
    return carriers


def eligibility(config, genes, profiles, mixture):
    """Minimum expected distinct sequenced templates on both sides of each test.

    Fixed design limits across the 10-40% series keep site selection independent
    of the simulated slide. For spatial tests the smallest patch is 16% of tumor.
    """
    t = config["templates"]
    distinct = -t * np.expm1(-config["reads"] / t)
    cutoff = config["common_min_molecules"] / distinct
    tumor = profiles @ mixture.tumor
    brain = profiles @ mixture.brain
    malignant = profiles.Tumour * mixture.tumor.Tumour
    regional = (.1 * tumor >= cutoff) & (.6 * brain >= cutoff)
    return {
        "global": regional,
        "tumor_region": regional,
        "tumor_cells": regional & (.1 * malignant >= cutoff) & (.1 * (tumor - malignant) >= cutoff),
        "tumor_spatial": regional & (.1 * .16 * tumor >= cutoff),
    }


def catalog(config, genes, profiles, mixture, panel, transcripts, genome, carriers):
    random.seed(config["seed"])
    exons, territory = build_exon_index(transcripts)
    # Use the same minimum site separation as the earlier Visium simulation.
    args = SimpleNamespace(max_indel_len=10, min_site_templates=0)
    counts = dict.fromkeys(transcripts, 1)
    sampler = VariantSampler(args, genome, counts, exons, merge_intervals(territory))
    sites = []

    def add(v, group, pattern, shape, vaf, label="."):
        v.index = len(sites)
        v.variant_id = f"VAR_{v.index}"
        v.group, v.pattern, v.shape, v.vaf, v.label = group, pattern, shape, vaf, label
        v.carrier_fraction = carriers[shape].mean()
        sites.append(v)

    for name, row in panel.iterrows():
        chrom, pos, ref, alt = row.site.split(":")
        v = Variant(chrom, int(pos) - 1, SNV, ref, alt)
        a, b = v.check_span()
        if genome.fetch(chrom, a, b).upper() != ref or not sampler.is_isolated(chrom, a, b):
            raise ValueError(f"Bad control REF or overlapping controls at {row.site}")
        v.transcripts = sampler.covering_transcripts(v)
        tx = genes.loc[genes.gene == name, "transcript"].item()
        if tx not in {tid for tid, _ in v.transcripts}:
            raise ValueError(f"{name} control outside {tx}")
        bisect.insort(sampler.occupied[chrom], (a, b))
        add(v, "GL261_known", "tumor_cells", "tumor_cells", row.vaf, name + "_" + row.change)

    common = eligibility(config, genes, profiles, mixture)
    shapes = list(carriers)[3:]
    n = config["sites_per_group"]
    for group in ("random", "common"):
        for pattern in PATTERNS:
            eligible = genes.n_types >= config["min_types"]
            if group == "common":
                eligible &= (genes.n_types >= config["common_types"]) & common[pattern]
            chosen = {tx: transcripts[tx] for tx in genes.transcript[eligible]}
            if not chosen:
                raise ValueError(f"No {group} genes for {pattern}. Check coverage threshold")
            _, intervals = build_exon_index(chosen)
            # Sample only eligible bases, but annotate and edit all overlapping transcripts.
            subset = VariantSampler(args, genome, counts, exons, merge_intervals(intervals))
            subset.occupied = sampler.occupied
            for vaf in (.5, 1.):
                batch = subset.sample(SNV, n)
                if len(batch) != n:
                    raise ValueError(f"Insufficient eligible positions for {group} {pattern}")
                for i, v in enumerate(batch):
                    shape = shapes[i % len(shapes)] if pattern == "tumor_spatial" else pattern
                    add(v, group, pattern, shape, vaf)
    return sites


class CarrierInfo:
    vcf_header = [
        f'##INFO=<ID={key},Number=1,Type={kind},Description="{description}">'
        for key, kind, description in (
            ("PANEL", "String", "Site selection procedure"),
            ("PATTERN", "String", "Carrier population"),
            ("SHAPE", "String", "Cell mask in variant_patterns"),
            ("CARRIER_VAF", "Float", "ALT probability per covering carrier molecule"),
            ("CONTROL", "String", "Published GL261 protein change"),
            ("CT_MODE", "String", "Cell type restriction"),
            ("CELL_TYPES", "String", "Restricted carrier type"))]

    def __init__(self, config, carriers):
        size = config["cell_width"] * config["cell_height"]
        self.sizes = {k: size * int(mask.sum()) for k, mask in carriers.items()}

    def carrier_count(self, v):
        return self.sizes[v.shape]

    def vcf_info(self, v):
        info = f";PANEL={v.group};PATTERN={v.pattern};SHAPE={v.shape};CARRIER_VAF={v.vaf}"
        if v.label != ".":
            info += ";CONTROL=" + v.label
        if v.pattern == "tumor_cells":
            info += ";CT_MODE=single;CELL_TYPES=Tumour"
        return info


def write_catalog(config, prefix, sites, carriers, transcripts, genome):
    info = CarrierInfo(config, carriers)
    write_vcf(prefix + ".variants.vcf", sites, info, transcripts, genome,
              SimpleNamespace(genome=genome.filename.decode()))
    pd.DataFrame(carriers).astype(int).to_csv(prefix + ".carrier_masks.tsv.gz", index_label="cell_id", sep="\t")
    with open(prefix + ".variant_patterns.tsv", "w") as stream:
        stream.write("variant_id\tpanel\tpattern\tmask\tcarrier_vaf\tcontrol\tcarrier_cells\n")
        for v in sites:
            stream.write(f"{v.variant_id}\t{v.group}\t{v.pattern}\t{v.shape}\t{v.vaf}\t{v.label}\t"
                         f"{carriers[v.shape].sum()}\n")
