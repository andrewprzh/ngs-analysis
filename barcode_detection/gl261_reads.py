"""Full-length NanoSim cDNA reads from pre-sampled templates, with deterministic part seeds."""
import gzip
import json
import random
import sys
from pathlib import Path

import numpy as np
import pysam

from gl261_molecules import compressed, load_edits
from simulate_barcoded_mutations import create_template_visiumhd, fast_reverse_complement


class NanoSim:
    """Load just the error, quality and orientation models from the LRGASP fork.

    We know all template and copy identities already. Bypass its transcript
    resampling and end trimming and use its native error_list and mutate_read.
    """
    def __init__(self, source, model):
        sys.path.insert(0, source)
        import simulator
        self.sim = simulator
        with open(model + "_strandness_rate") as f:
            self.strandness = float(f.readline().split()[1])
        with open(model + "_model_profile") as f:
            next(f)
            self.params = {name[:3]: list(map(float, vals)) for name, *vals in map(str.split, f)}
        self.transitions = {}
        with open(model + "_error_markov_model") as f:
            next(f)
            for key, mis, ins, deletion in map(str.split, f):
                a, b = float(mis), float(mis) + float(ins)
                self.transitions[key] = {(0., a): "mis", (a, b): "ins", (b, 1.): "del"}
        with open(model + "_first_match.hist") as f:
            self.first = simulator.read_ecdf(f)
        with open(model + "_match_markov_model") as f:
            self.match = simulator.read_ecdf(f)

    def read(self, sequence, stats):
        sim = self.sim
        if "N" in sequence:
            sequence = sim.case_convert(sequence)
        _, length, errors, counts = sim.error_list(
            len(sequence), self.match, self.first, self.params, self.transitions, True)
        seq, qual = sim.mutate_read(sequence, "", None, errors, counts, "guppy", "cDNA_1D", True, 0)
        if length != len(sequence) or len(seq) != len(qual):
            raise ValueError("Incomplete template or invalid FASTQ")
        stats["reference_bases"] += length
        stats["mis"] += counts["mis"]
        stats["ins"] += counts["ins"]
        stats["del"] += length - counts["mis"] - counts["match"]
        strand = "F"
        if random.random() > self.strandness:
            seq, qual, strand = fast_reverse_complement(seq), qual[::-1], "R"
        return strand, seq, bytes(qual).translate(PHRED)


PHRED = bytes.maketrans(bytes(range(94)), bytes(range(33, 127)))


def umi_string(code):
    return "".join("ACGT"[(code >> shift) & 3] for shift in range(16, -1, -2))


def edit_sequence(sequence, edits, bits):
    if not bits:
        return sequence
    bases = bytearray(sequence, "ascii")
    for bit, (_, pos, alt, _) in enumerate(edits):
        if bits & (1 << bit):
            bases[pos] = ord(alt)
    return bases.decode("ascii")


def init_reads(config, prefix):
    global model, txs, seqs, barcodes, records, order, edits
    model = NanoSim(config["nanosim"], config["model"])
    with pysam.FastxFile(prefix + ".transcripts.fa") as f:
        txs, seqs = zip(*[(r.name, r.sequence) for r in f])
    barcodes = np.load(prefix + ".barcodes.npy", mmap_mode="r")
    records = np.load(prefix + ".molecules.npy", mmap_mode="r")
    order = np.load(prefix + ".order.npy", mmap_mode="r")
    edits = load_edits(prefix)


def render(job):
    part, start, end, seed = job
    random.seed(seed)
    np.random.seed(seed)
    stats = dict(templates=end-start, reads=0, reference_bases=0, mis=0, ins=0, **{"del": 0})
    # Randomly permute templates, then interleave their copies within blocks.
    with compressed(part + ".fastq.gz", 1) as fastq, \
            gzip.open(part + ".templates.fasta.gz", "wt", compresslevel=1) as fasta, \
            gzip.open(part + ".template_variants.tsv.gz", "wt", compresslevel=1) as truth:
        for first in range(start, end, 4096):
            pool = []
            for idx in order[first:min(end, first + 4096)]:
                tx, bin_id, umi, copies, packed = records[idx]
                bc = barcodes[bin_id].decode()
                umi = umi_string(int(umi))
                name = f"READ_{idx}_{txs[tx]}_{bc}_{umi}_+"
                bits = int.from_bytes(packed, "little")
                variants = edits[tx]
                seq = edit_sequence(seqs[tx], variants, bits)
                template = create_template_visiumhd(seq, bc, umi)
                fasta.write(f">{name} copies={copies}\n{template}\n")
                for bit, (vid, pos, _, _) in enumerate(variants):
                    if bits & (1 << bit):
                        truth.write(f"{name}\t{vid}\t{txs[tx]}\t{pos}\tSNV\n")
                pool.extend((name, template, copy) for copy in range(copies))
            random.shuffle(pool)
            for name, template, copy in pool:
                strand, seq, qual = model.read(template, stats)
                header = f"@{name}_0_aligned_{copy}_{strand}_0_{len(template)}_0\n"
                fastq.write(header.encode() + seq.encode() + b"\n+\n" + qual + b"\n")
            stats["reads"] += len(pool)
    if stats["reads"] != int(records["copies"][order[start:end]].sum()):
        raise ValueError("Read count mismatch")
    stats["fastq_bytes"] = Path(part + ".fastq.gz").stat().st_size
    stamp = Path(part + ".json")
    tmp = stamp.with_suffix(".tmp")
    tmp.write_text(json.dumps(stats))
    tmp.replace(stamp)
    return part, stats
