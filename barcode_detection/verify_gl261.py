#!/usr/bin/env python3
"""Check GL261 molecular truth against the VCF, spatial masks and optional FASTQ."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

import gl261_variants as variants
from gl261_molecules import load_edits
from gl261_reference import table


def check(ok, message):
    if not ok:
        raise ValueError(message)


def verify_molecules(prefix, config):
    cells = table(prefix + ".cells.tsv.gz")
    profiles = table(prefix + ".profiles.tsv")
    expected = variants.masks(config, cells)
    masks = table(prefix + ".carrier_masks.tsv.gz")
    for name in expected:
        check(np.array_equal(masks[name], expected[name]), "Mask mismatch for " + name)
    n = config["run_templates"]
    size = config["cell_width"] * config["cell_height"]
    check(len(cells) * size == config["side"]**2, "Slide coverage")
    check(cells.templates.sum() == n and cells.reads.sum() == config["run_reads"], "Cell totals")
    check(profiles.control.sum() == 14, "Control count")
    check((profiles.control | (profiles.n_types >= config["min_types"])).all(), "Gene eligibility")
    check((profiles.loc[profiles.control, "Tumour"] >= config["control_floor_per_million"] / 1e6
           - 1e-14).all(), "Missing control expression")

    calls = table(prefix + ".variant_patterns.tsv", index_col=0)
    support = table(prefix + ".variant_read_counts.tsv.gz", index_col=0)
    check(calls.index.is_unique and calls.index.equals(support.index), "Site identifiers")
    counts = calls[calls.panel != "GL261_known"].groupby(["panel", "pattern", "carrier_vaf"]).size()
    check(len(counts) == 16 and (counts == config["sites_per_group"]).all(), "Panel balance")
    controls = calls[calls.panel == "GL261_known"]
    check(len(controls) == 14 and controls.control.nunique() == 14, "Known variant labels")
    vcf = {}
    seen = set()
    with pysam.VariantFile(prefix + ".variants.vcf") as f:
        for record in f:
            i = record.info
            check((record.chrom, record.pos) not in seen, "Duplicate locus")
            seen.add((record.chrom, record.pos))
            check(len(record.ref) == 1 and len(record.alts[0]) == 1, "Non-SNV site")
            check(i["NCARRIERS"] == int(expected[i["SHAPE"]].sum()) * size, "Carrier total")
            vcf[record.id] = (i["ALT_MOL"], i["COV_MOL"], i["CARRIER_VAF"], i["SHAPE"])
    check(set(vcf) == set(calls.index), "VCF site IDs")

    records = np.load(prefix + ".molecules.npy", mmap_mode="r")
    offsets = np.load(prefix + ".offsets.npy")
    check(len(records) == offsets[-1] == n, "Template count")
    check(records["copies"].sum() == config["run_reads"], "Copy total")
    check(np.count_nonzero(records["copies"]) == cells.sequenced_molecules.sum(), "Unique templates")
    truth = {vid: np.zeros(6, dtype=np.int64) for vid in vcf}
    for tx, edits in load_edits(prefix).items():
        block = records[offsets[tx]:offsets[tx + 1]]
        check((block["tx"] == tx).all(), "Transcript group")
        ids = block["bin"] // size
        copies = block["copies"]
        for bit, (vid, _, _, shape) in enumerate(edits):
            alt = (block["alt"][:, bit // 8] >> (bit % 8)).astype(int) & 1
            alt = alt.astype(bool)
            carrier = expected[shape][ids]
            check(shape == vcf[vid][3] and not (alt & ~carrier).any(), f"Off-target ALT in {vid}")
            if vcf[vid][2] == 1:
                check(np.array_equal(alt, carrier), "Missing fixed ALT in " + vid)
            c = copies[alt]
            truth[vid] += np.array([len(c), len(block), c.sum(), copies.sum(),
                                   np.count_nonzero(c), np.count_nonzero(copies)], dtype=np.int64)
    for vid, row in support.iterrows():
        check(list(truth[vid]) == [*vcf[vid][:2], *row.tolist()], "Inconsistent totals for " + vid)
    print(f"Verified {n:,} templates, {len(cells):,} cells and {len(vcf):,} sites")
    joined = calls.join(support)
    print(joined.groupby(["panel", "pattern", "carrier_vaf"]).agg(
        sites=("mask", "size"), no_alt=("alt_molecules", lambda x: (x == 0).sum()),
        at_least_10=("alt_molecules", lambda x: (x >= 10).sum()), median_alt=("alt_molecules", "median")))
    print(joined.loc[controls.index, ["control", "alt_molecules", "covering_molecules", "alt_reads"]])


def verify_fastq(prefix):
    records = np.load(prefix + ".molecules.npy", mmap_mode="r")
    observed = np.zeros(len(records), dtype=np.uint32)
    with pysam.FastxFile(prefix + ".fastq.gz") as fastq:
        for read in fastq:
            idx = int(read.name.split("_", 2)[1])
            check(read.quality is not None and len(read.quality) == len(read.sequence), "Invalid FASTQ")
            observed[idx] += 1
    check(np.array_equal(observed, records["copies"]), "Unexpected copy numbers")
    print(f"Verified {observed.sum():,} reads and {np.count_nonzero(observed):,} distinct molecules")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--fastq", action="store_true", help="Also stream the entire merged FASTQ")
    args = parser.parse_args()
    prefix = str(args.directory / args.directory.name)
    config = json.loads(Path(prefix + ".config.json").read_text())
    verify_molecules(prefix, config)
    if args.fastq:
        verify_fastq(prefix)


if __name__ == "__main__":
    main()
