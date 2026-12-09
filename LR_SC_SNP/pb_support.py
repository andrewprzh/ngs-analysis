"""PacBio support for unflagged V1_ONT full-run passers, using called UMI VAF or primary-read pileup."""

import argparse
import csv

import pysam

import call_variants as cv


def indel_support(bam, fasta, chrom, pos, ref, alt):
    """Count exact ALT and callable (ALT plus intact REF) primary reads at an anchored simple indel."""
    length = abs(len(alt) - len(ref))
    if (not 1 <= length <= cv.KEY_SHIFT - cv.DEL_BASE or min(len(ref), len(alt)) != 1
            or ref[0] != alt[0] or any(b not in cv.BASES for b in ref + alt)
            or fasta.fetch(chrom, pos - 1, pos - 1 + len(ref)).upper() != ref):
        raise ValueError(f"Unsupported indel or mismatched reference at {chrom}:{pos}:{ref}:{alt}")

    def primary_reads():
        return (a for a in bam.fetch(chrom, pos - 1, pos) if cv.eligible_alignment(a))

    # Each spliced alignment is parsed in its original genomic coordinates.
    lo, hi = pos - 1, pos + len(ref)
    for read in primary_reads():
        lo = min(lo, read.reference_start)
        hi = max(hi, read.reference_end)
    window = cv.Reference(fasta, chrom, lo - 1000, hi + 1000)
    if len(alt) > len(ref):
        key = cv.left_align_insertion(window, pos, alt[1:], window.start)
    else:
        start = cv.left_align_deletion(window, pos, length, window.start)
        key = start * cv.KEY_SHIFT + cv.DEL_BASE + length - 1
    cand = cv.Candidates([key], window)
    alt_n = depth = 0
    for read in primary_reads():
        _, states = cv.read_statuses(cv.parse_alignment(read, window, length), cand)
        if states is not None and len(states) and states[0] in (cv.ST_ALT, cv.ST_REF):
            depth += 1
            alt_n += int(states[0] == cv.ST_ALT)
    return alt_n, depth


def snv_support(bam, chrom, pos, alt):
    """Historical V1 SNV pileup, including primary non-skipping reads in depth."""
    alt_n = depth = 0
    for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_base_quality=0, stepper="nofilter",
                          max_depth=1000000):
        for p in col.pileups:
            if cv.eligible_alignment(p.alignment) and not p.is_refskip:
                depth += 1
                if not p.is_del and p.alignment.query_sequence[p.query_position] == alt:
                    alt_n += 1
    return alt_n, depth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True, help="Indexed PacBio BAM")
    parser.add_argument("--reference", required=True, help="Indexed reference FASTA used for calling")
    parser.add_argument("--pb_sites", required=True, help="PacBio caller sites TSV")
    parser.add_argument("--passers", default="passers.tsv")
    parser.add_argument("-o", "--output", default="pb_support.tsv")
    args = parser.parse_args()
    with open(args.pb_sites) as sites:
        pb = {r["variant_id"]: r["vaf"] for r in csv.DictReader(sites, delimiter="\t")}
    with pysam.AlignmentFile(args.bam) as bam, pysam.FastaFile(args.reference) as fasta, \
            open(args.passers) as passers, open(args.output, "w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant_id", "gene", "ont_vaf", "ont_alt_umis", "tests", "pb_called_vaf",
                         "pb_reads_alt", "pb_reads_total", "pb_read_frac"])
        for r in csv.DictReader(passers, delimiter="\t"):
            if r["sample"] != "V1_ONT" or r["unreliable"] != "." or "full." not in r["tests"]:
                continue
            vid = r["variant_id"]
            row = [vid, r["gene"], r["vaf"], r["alt_umis"], r["tests"]]
            if vid in pb:
                writer.writerow(row + [pb[vid], ".", ".", "."])
                continue
            chrom, pos, ref, alt = vid.split(":")
            if len(ref) == len(alt) == 1:
                a, d = snv_support(bam, chrom, int(pos), alt)
            else:
                a, d = indel_support(bam, fasta, chrom, int(pos), ref, alt)
            writer.writerow(row + ["not called", a, d, f"{a / d:.4f}" if d else "NA"])


if __name__ == "__main__":
    main()
