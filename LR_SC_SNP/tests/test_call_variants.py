import copy
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
from scipy.stats import binom


CALLER = Path(__file__).resolve().parents[1] / "call_variants.py"


class CallerTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        (self.work / "ref.fa").write_text(">chr1\n" + "A" * 250 + "\n")
        pysam.faidx(str(self.work / "ref.fa"))
        (self.work / "rates").write_text(
            "ALL\t.\t.\t.\t0.0001\nSNV:A>G\t.\t.\t.\t0.001\n"
            "SNV:C>G\t.\t.\t.\t0.1\nSNV:T>G\t.\t.\t.\t0.2\n"
            "SNV:T>A\t.\t.\t.\t0.004\nSNV:C>A\t.\t.\t.\t0.015\n")
        self.header = pysam.AlignmentHeader.from_references(["chr1"], [250])
        self.info = ["read_id\tchr\tstrand\tgene_id\tgene_assignment_type\texons\tbarcode\tumi"]
        self.groups = []
        self.alignments = []

    def group(self, gene, barcode, reads, strand="+"):
        """One representative (first read) and its members, split across two BAMs."""
        members = []
        for i, (start, cigar, seq) in enumerate(reads):
            read = pysam.AlignedSegment(self.header)
            read.query_name = f"g{len(self.groups)}_{i}"
            read.query_sequence = seq
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigarstring = cigar
            self.alignments.append(read)
            members.append(read.query_name)
            if i == 0:
                self.info.append(f"{read.query_name}\tchr1\t{strand}\t{gene}\tunique\t"
                                 f"{start + 1}-{read.reference_end}\t{barcode}\tU")
        self.groups.append(f"{members[0]}\tchr1\t{len(members)}\t{','.join(members)}")

    def call(self, *options, estimate=False):
        (self.work / "info").write_text("\n".join(self.info) + "\n")
        (self.work / "groups").write_text("\n".join(self.groups) + "\n")
        for i in range(2):
            path = str(self.work / f"{i}.bam")
            with pysam.AlignmentFile(path, "wb", header=self.header) as bam:
                for read in sorted(self.alignments[i::2], key=lambda r: r.reference_start):
                    bam.write(read)
            pysam.index(path)
        cmd = [sys.executable, str(CALLER), "--read_info", "info", "--umi_groups", "groups",
               "--bam", "0.bam", "1.bam", "--reference", "ref.fa", "--max_error_pvalue", "1",
               "-t", "1", "-o", "result", *options]
        cmd += ["--error_sample_fraction", "1"] if estimate else ["--error_rates", "rates"]
        result = subprocess.run(cmd, cwd=self.work, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.work / "result.sites.tsv").open() as f:
            sites = {}
            for r in csv.DictReader(f, delimiter="\t"):
                self.assertNotIn(r["variant_id"], sites)
                sites[r["variant_id"]] = r
        with gzip.open(self.work / "result.barcode_counts.tsv.gz", "rt") as f:
            barcodes = {}
            for r in csv.DictReader(f, delimiter="\t"):
                key = (r["#variant_id"], r["barcode"])
                self.assertNotIn(key, barcodes)
                barcodes[key] = (int(r["alt_umis"]), int(r["depth_umis"]))
        return sites, barcodes

    def test_multiallelic_consensus(self):
        def spanning(base):
            return (10, "21M", "A" * 10 + base + "A" * 10)

        # T falls below discovery support, and one C comes from a 2:1 multi-read consensus.
        for i, base in enumerate("=AACCCCCCCGGTN"):
            self.group("gene", str(i), [spanning(base)])
        self.group("gene", "majority", [spanning(b) for b in "CCT"])
        self.group("gene", "tie", [spanning(b) for b in "CT"])
        self.group("gene", "deletion", [(10, "10M1D10M", "A" * 20)])
        self.group("gene", "intron", [(10, "10M1N10M", "A" * 20)])
        opts = ["--min_alt_umis", "2", "--min_alt_barcodes", "2"]
        sites, bc = self.call(*opts)
        for alt, n in [("G", 2), ("C", 8)]:
            vid = "chr1:21:A:" + alt
            r = sites[vid]
            self.assertEqual([int(r[b + "_umis"]) for b in "ACGT"], [3, 8, 2, 1])
            self.assertEqual((r["alt_umis"], r["depth_umis"], r["no_call_umis"], r["deletion_umis"]),
                             (str(n), "14", "3", "1"))
            self.assertEqual(r["ambiguous_umis"], "2")
            self.assertEqual(bc[vid, "12"], (0, 1))  # T-only barcode
            self.assertEqual(bc[vid, "majority"], (int(alt == "C"), 1))
            self.assertEqual(sum(d for (v, _), (_, d) in bc.items() if v == vid), 14)
            for barcode in ("13", "deletion", "intron", "tie"):
                self.assertNotIn((vid, barcode), bc)
        g = sites["chr1:21:A:G"]
        rate = (3 * 0.001 + 8 * 0.1 + 1 * 0.2) / 12
        self.assertAlmostEqual(float(g["error_rate"]), rate, places=4)
        self.assertAlmostEqual(float(g["error_pvalue"]), binom.sf(1, 14, rate), places=3)
        for cutoff in (["--min_vaf", "0.2"], ["--max_error_pvalue", "0.01"]):
            filtered, _ = self.call(*opts, *cutoff)
            self.assertNotIn("chr1:21:A:G", filtered)
            self.assertIn("chr1:21:A:C", filtered)

    def test_reverse_strand_and_indel(self):
        # Genomic A,G,T translate to T,C,A on the assigned transcript strand.
        for i, base in enumerate("AGTT"):
            self.group("gene", str(i), [(10, "21M", "A" * 10 + base + "A" * 10)], strand="-")
        self.group("gene", "ins", [(10, "10M1I11M", "A" * 10 + "C" + "A" * 11)], strand="-")
        self.group("gene", "unknown", [(10, "21M", "A" * 10 + "N" + "A" * 10)], strand="-")
        opts = ["--min_alt_umis", "1", "--min_alt_barcodes", "1"]
        sites, _ = self.call(*opts)
        t = sites["chr1:21:A:T"]
        self.assertEqual(t["error_class"], "SNV:T>A")
        g = sites["chr1:21:A:G"]
        self.assertEqual(g["error_class"], "SNV:T>C")
        self.assertAlmostEqual(float(t["error_rate"]), (2 * 0.004 + 0.015) / 3, places=5)
        indel = sites["chr1:20:A:AC"]
        self.assertEqual((indel["alt_umis"], indel["depth_umis"], indel["A_umis"]), ("1", "6", "."))
        self.call(*opts, estimate=True)
        with (self.work / "result.error_rates.tsv").open() as f:
            row = next(r for r in csv.DictReader(f, delimiter="\t") if r["#error_class"] == "SNV:T>C")
        self.assertEqual((row["alt"], row["depth"]), ("1", str(6 * 21 - 1)))

    def test_reads_cross_representative_loci(self):
        for i in range(10):
            seq = list("A" * 135)
            if i < 6:
                seq[90 - 10] = "G"
            seq[100 - 10] = "G"
            self.group("left", f"L{i}", [(10, "60M", "A" * 60), (10, "135M", "".join(seq)),
                                         (175, "21M", "A" * 10 + "C" + "A" * 10)])
        for i in range(20):
            seq = list("A" * 85)
            if i < 6:
                seq[90 - 80] = "G"
            self.group("right", f"R{i}", [(80, "85M", "".join(seq))])

        sites, bc = self.call("-t", "2")
        split, left_only, detached = "chr1:91:A:G", "chr1:101:A:G", "chr1:186:A:C"
        self.assertEqual(set(sites), {split, left_only, detached})
        for vid, expected in [(split, ("12", "30", "left,right")),
                              (left_only, ("10", "30", "left")), (detached, ("10", "10", "left"))]:
            r = sites[vid]
            self.assertEqual((r["alt_umis"], r["depth_umis"], r["alt_genes"]), expected)
            self.assertEqual((r["alt_barcodes"], r["covered_barcodes"]), expected[:2])
            self.assertEqual(sum(d for (v, _), (_, d) in bc.items() if v == vid), int(expected[1]))
        for i in range(20):
            self.assertEqual(bc[left_only, f"R{i}"], (0, 1))
            self.assertEqual(bc[split, f"R{i}"], (int(i < 6), 1))
        # 10/30 fails this threshold; 12/30 passes even though neither gene alone has 10 alt UMIs.
        filtered, _ = self.call("--min_vaf", "0.35")
        self.assertEqual(set(filtered), {split, detached})

    def test_only_retained_primary_alignments_join_loci(self):
        self.group("left", "L", [(10, "20M", "A" * 20)])
        self.group("right", "R", [(90, "20M", "A" * 20)])
        for flag in (256, 2048):
            extra = copy.copy(self.alignments[0])
            extra.flag = flag
            extra.reference_start = 90
            self.alignments.append(extra)
        # A group assigned to the left gene whose representative fails the barcode filter.
        self.group("left", ".", [(19, "20M", "A" * 20), (10, "100M", "A" * 100)])
        self.call("--keep_tmp")
        with (self.work / "result.tmp" / "job0.molecules.tsv").open() as f:
            self.assertEqual([(v[1], v[4]) for v in (line.rstrip().split("\t") for line in f)],
                             [("left", "0"), ("right", "1")])


if __name__ == "__main__":
    unittest.main()
