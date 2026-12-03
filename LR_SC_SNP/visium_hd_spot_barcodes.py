#!/usr/bin/env python3
############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Replace Visium HD BC1|BC2 barcode sequences in IsoQuant barcoded reads tables with spot ids of one bin size.

Inputs: IsoQuant barcoded reads TSV(s) with BC1|BC2 sequences in the barcode column, and the spaceranger table
BC1|BC2 -> 2 um, 8 um, 16 um spot (barcode_seq_to_spots.tsv, no header). Only reads whose barcode maps to a spot are
written, into one gzipped table with the input header; IsoQuant then deduplicates UMIs within spots of that size
(2 um: one barcode per spot; 8 um: UMIs of the 16 barcodes of a bin are deduplicated together).

--transpose swaps row and column of the spot ids (s_002um_R_C -> s_002um_C_R). barcode_seq_to_spots.tsv (and
barcode_seq_to_2um.tsv) give the transpose of the spaceranger bin ids used by the Zenodo segmentation and labels:
with --transpose, all 186K checked V1_PB reads get the paper's spot, and marker genes fall in their cell types (Plp1 78%
Oligo vs 19% of typed reads); without it 0.03%, and markers are at background.

--check_allinfo compares the result with an earlier IsoQuant allinfo (column 1 read id, column 4 spot id) on the
reads whose id hashes into 1% (--check_fraction), and exits with an error when fewer than --min_agreement of the
checked reads get the same spot.

Outputs PREFIX.barcoded_reads.tsv.gz and PREFIX.stats.txt.
"""

import argparse
import gzip
import sys
import zlib
from collections import Counter

RESOLUTIONS = {"2um": 1, "8um": 2, "16um": 3}


def open_text(fname):
    return gzip.open(fname, "rt") if fname.endswith(".gz") else open(fname)


def sampled(read_id, fraction):
    return zlib.crc32(read_id.encode()) % 1000000 < fraction * 1000000


def transposed(spot):
    prefix, size, row, col = spot.split("_")
    return "_".join((prefix, size, col, row))


def load_spots(fname, column, transpose):
    spots = {}
    for line in open_text(fname):
        if line.startswith("#"):
            continue
        v = line.rstrip("\n").split("\t")
        spots[v[0]] = transposed(v[column]) if transpose else v[column]
    return spots


def load_check_reads(fname, fraction):
    expected = {}
    for line in open_text(fname):
        v = line.split("\t", 4)
        if sampled(v[0], fraction):
            expected[v[0]] = v[3]
    return expected


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--barcoded_reads", required=True, nargs="+", help="IsoQuant barcoded reads TSV(s), BC1|BC2")
    parser.add_argument("--spots", required=True, help="spaceranger BC1|BC2 to spot table (barcode_seq_to_spots.tsv)")
    parser.add_argument("--resolution", choices=list(RESOLUTIONS), default="2um", help="spot size [%(default)s]")
    parser.add_argument("--transpose", action="store_true",
                        help="swap row and column of the spot ids (needed with barcode_seq_to_spots.tsv)")
    parser.add_argument("--check_allinfo", help="earlier IsoQuant allinfo with spot ids of this size, to compare with")
    parser.add_argument("--check_fraction", type=float, default=0.01, help="share of reads checked [%(default)s]")
    parser.add_argument("--min_agreement", type=float, default=0.99,
                        help="exit with an error below this share of checked reads with the same spot [%(default)s]")
    parser.add_argument("-o", "--output", required=True, help="output prefix")
    args = parser.parse_args()

    spots = load_spots(args.spots, RESOLUTIONS[args.resolution], args.transpose)
    expected = load_check_reads(args.check_allinfo, args.check_fraction) if args.check_allinfo else {}
    stats = Counter()
    header_written = False
    with gzip.open(args.output + ".barcoded_reads.tsv.gz", "wt", compresslevel=3) as outf:
        for fname in args.barcoded_reads:
            for line in open_text(fname):
                if line.startswith("#") or line.startswith("read_id\t"):
                    if not header_written:
                        outf.write(line)
                        header_written = True
                    continue
                v = line.split("\t")
                stats["reads"] += 1
                spot = spots.get(v[1])
                if spot is None:
                    stats["unbarcoded reads" if v[1] == "*" else "reads with unmapped barcodes"] += 1
                else:
                    stats["written reads"] += 1
                    v[1] = spot
                    outf.write("\t".join(v))
                if v[0] in expected:
                    stats["checked reads"] += 1
                    if spot == expected[v[0]]:
                        stats["checked reads with the same spot"] += 1

    with open(args.output + ".stats.txt", "w") as outf:
        for key in ["reads", "unbarcoded reads", "reads with unmapped barcodes", "written reads"]:
            outf.write("%s\t%d\n" % (key, stats[key]))
        if args.check_allinfo:
            agreement = stats["checked reads with the same spot"] / max(1, len(expected))
            outf.write("allinfo reads checked\t%d\n" % len(expected))
            outf.write("of them in the barcoded reads\t%d\n" % stats["checked reads"])
            outf.write("of them with the same spot\t%d\n" % stats["checked reads with the same spot"])
            outf.write("agreement\t%.5f\n" % agreement)
    print(open(args.output + ".stats.txt").read(), end="")
    if args.check_allinfo and agreement < args.min_agreement:
        sys.exit("agreement with %s is %.4f, below %g" % (args.check_allinfo, agreement, args.min_agreement))


if __name__ == "__main__":
    main()
