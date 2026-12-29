"""Generate compact template records and sparse truth without a sites-by-bins array."""
from collections import defaultdict
from contextlib import contextmanager
import subprocess

import numpy as np
import pandas as pd

from simulate_barcoded_mutations import fast_reverse_complement, transcript_sequence


@contextmanager
def compressed(path, threads=2):
    with open(path, "wb") as target, subprocess.Popen(
            ["pigz", "-1", "-p", str(threads), "-c"], stdin=subprocess.PIPE, stdout=target) as proc:
        try:
            yield proc.stdin
        finally:
            proc.stdin.close()
        if proc.wait():
            raise RuntimeError(f"Compression failed for {path}")


def transcript_edits(sites, transcripts):
    edits = defaultdict(list)
    for v in sites:
        for tx, exon in v.transcripts:
            t = transcripts[tx]
            pos = v.transcript_pos(t, t.genomic_offset(exon, v.pos))
            alt = v.alt if t.strand == "+" else fast_reverse_complement(v.alt)
            edits[tx].append((v, pos, alt))
    return edits


def copies(rng, templates, reads):
    # Uniform sampling with replacement. Bound the scratch space for read indices.
    counts = np.zeros(templates, dtype=np.uint32)
    for start in range(0, reads, 10000000):
        ids = rng.integers(templates, size=min(reads - start, 10000000))
        counts += np.bincount(ids, minlength=templates).astype(np.uint32)
    return counts


def generate(config, prefix, genes, profiles, cells, carriers, sites, transcripts, genome):
    n = config["templates"]
    size = config["cell_width"] * config["cell_height"]
    rng = np.random.default_rng([config["seed"], 1])
    edits = transcript_edits(sites, transcripts)
    nbytes = max(1, (max(map(len, edits.values()), default=0) + 7) // 8)
    dtype = [("tx", "u4"), ("bin", "u4"), ("umi", "u4"), ("copies", "u4"), ("alt", "u1", (nbytes,))]
    records = np.lib.format.open_memmap(prefix + ".molecules.npy", mode="w+", dtype=dtype, shape=(n,))
    records["copies"] = copies(rng, n, config["reads"])
    records["umi"] = rng.integers(4**9, size=n, dtype="u4")
    print(f"{np.count_nonzero(records['copies'])} sequenced molecules, {records['copies'].sum()} reads")

    # One multinomial over (transcript, type) followed by a uniform cell and bin
    # within each type gives exactly uniform bin density in expectation.
    by_type = [np.flatnonzero(cells.cell_type == t) for t in profiles.columns]
    weights = profiles.to_numpy() * np.array([len(ids) for ids in by_type]) / len(cells)
    per_type = rng.multinomial(n, weights.ravel()).reshape(weights.shape)
    total = per_type.sum(axis=1)
    boundaries = np.r_[0, total.cumsum()]
    read_support = np.zeros((len(sites), 4), dtype=np.int64)
    with open(prefix + ".transcripts.fa", "w") as fasta, open(prefix + ".edits.tsv", "w") as table:
        table.write("tx_index\tvariant_id\ttranscript_pos\talt\tmask\n")
        for i, tx in enumerate(genes.transcript):
            t = transcripts[tx]
            seq = transcript_sequence(genome, t)
            if t.strand == "-":
                seq = fast_reverse_complement(seq)
            fasta.write(f">{tx}\n{seq}\n")
            part = records[boundaries[i]:boundaries[i+1]]
            part["tx"] = i
            ids = np.concatenate([rng.choice(group, count) for group, count in zip(by_type, per_type[i])
                                  if count]) if total[i] else np.empty(0, dtype=int)
            part["bin"] = ids * size + rng.integers(size, size=len(ids))
            for bit, (v, pos, alt) in enumerate(edits[tx]):
                if seq[pos] != (v.ref if t.strand == "+" else fast_reverse_complement(v.ref)):
                    raise ValueError(f"Transcript REF mismatch at {tx}:{pos}")
                table.write(f"{i}\t{v.variant_id}\t{pos}\t{alt}\t{v.shape}\n")
                is_alt = carriers[v.shape][ids]
                if v.vaf != 1:
                    is_alt &= rng.random(len(ids)) < v.vaf
                part["alt"][:, bit // 8] |= is_alt.astype("u1") << (bit % 8)
                v.covering_templates += len(ids)
                v.alt_templates += int(is_alt.sum())
                c = part["copies"]
                a = c[is_alt]
                read_support[v.index] += np.array([a.sum(), c.sum(), np.count_nonzero(a),
                                                   np.count_nonzero(c)], dtype=np.int64)
    records.flush()
    with open(prefix + ".counts.tsv", "w") as out:
        out.write("#transcript_id\tcounts\ttpm\n")
        for tx, count in zip(genes.transcript, total):
            out.write(f"{tx}\t{count}\t{count * 1e6 / n:.8f}\n")
    np.save(prefix + ".offsets.npy", boundaries)
    pd.DataFrame(read_support, columns=["alt_reads", "covering_reads", "alt_molecules", "covering_molecules"],
                 index=[v.variant_id for v in sites]).to_csv(
                     prefix + ".variant_read_counts.tsv.gz", index_label="variant_id", sep="\t")
    cells = cells.copy()
    cell_ids = records["bin"] // size
    cells["templates"] = np.bincount(cell_ids, minlength=len(cells))
    cells["reads"] = np.bincount(cell_ids, records["copies"], minlength=len(cells)).astype(int)
    cells["sequenced_molecules"] = np.bincount(cell_ids[records["copies"] > 0], minlength=len(cells))
    cells.to_csv(prefix + ".cells.tsv.gz", index=False, sep="\t")
    order = rng.permutation(n).astype(np.uint32)
    np.save(prefix + ".order.npy", order)


def load_edits(prefix):
    edits = defaultdict(list)
    with open(prefix + ".edits.tsv") as handle:
        next(handle)
        for line in handle:
            i, vid, pos, alt, mask = line.rstrip().split("\t")
            edits[int(i)].append((vid, int(pos), alt, mask))
    return edits


def summarize(ids, alt):
    """IDs must be sorted. Returns nonempty IDs and their ALT/coverage counts."""
    if not len(ids):
        return ids, ids, ids
    starts = np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1]
    return ids[starts], np.add.reduceat(alt, starts, dtype=np.int64), np.diff(np.r_[starts, len(ids)])


def sparse_truth(config, prefix):
    """Group all transcripts of one site before counting unique bins and cells."""
    records = np.load(prefix + ".molecules.npy", mmap_mode="r")
    offsets = np.load(prefix + ".offsets.npy")
    barcode = np.load(prefix + ".barcodes.npy").tolist()
    masks = pd.read_csv(prefix + ".carrier_masks.tsv.gz", sep="\t").to_dict("list")
    size = config["cell_width"] * config["cell_height"]
    sites = defaultdict(list)
    for tx, edits in load_edits(prefix).items():
        for bit, (vid, _, _, shape) in enumerate(edits):
            sites[vid, shape].append((tx, bit))
    with compressed(prefix + ".variant_barcode_counts.tsv.gz") as bins, \
            compressed(prefix + ".variant_cell_counts.tsv.gz") as cells:
        bins.write(b"#variant_id\tbarcode\tis_carrier\talt_templates\tcovering_templates\n")
        cells.write(b"#variant_id\tcell_id\tis_carrier\talt_templates\tcovering_templates\n")
        for (vid, shape), spans in sites.items():
            arrays, alleles = [], []
            for tx, bit in spans:
                r = records[offsets[tx]:offsets[tx+1]]
                arrays.append(r["bin"])
                alleles.append((r["alt"][:, bit // 8] >> (bit % 8)) & 1)
            ids = np.concatenate(arrays)
            order = ids.argsort()
            ids = ids[order]
            alt = np.concatenate(alleles)[order]
            mask = masks[shape]
            tag = vid.encode()
            b, a, d = summarize(ids, alt)
            bins.writelines(b"%s\t%s\t%d\t%d\t%d\n" % (tag, barcode[i], mask[i // size], x, y)
                            for i, x, y in zip(b.tolist(), a.tolist(), d.tolist()))
            c, a, d = summarize(ids // size, alt)
            cells.writelines(b"%s\t%d\t%d\t%d\t%d\n" % (tag, i, mask[i], x, y)
                             for i, x, y in zip(c.tolist(), a.tolist(), d.tolist()))
