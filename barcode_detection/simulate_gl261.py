#!/usr/bin/env python3
"""Restartable GL261 Visium HD simulator. See GL261.md for the D1 benchmark."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
import fcntl
import gzip
import json
import multiprocessing
from pathlib import Path
import shutil
import time

import numpy as np
import pysam

import gl261_molecules as molecules
import gl261_reads as reads
import gl261_reference as reference
import gl261_variants as variants
from simulate_barcoded_mutations import load_transcripts


def log(*message):
    print(datetime.now().isoformat(timespec="seconds"), *message, flush=True)


def validate(c):
    for key in ("side", "cell_width", "cell_height", "workers", "part_size", "templates",
                "reads", "sites_per_group", "min_types", "common_types"):
        if type(c[key]) is not int or c[key] < 1:
            raise ValueError(f"{key} must be a positive integer")
    if c["min_types"] > c["common_types"] or c["common_min_molecules"] < 0:
        raise ValueError("Invalid common panel thresholds")
    if not (0 < c["control_floor_per_million"] < 1e6 / 14):
        raise ValueError("Invalid expression floor")
    if max(c["templates"], c["reads"], c["side"]**2) >= 2**32:
        raise ValueError("Exceeds the 32-bit molecule index or counter")
    if not shutil.which("pigz"):
        raise ValueError("pigz is required")


def design(c, prefix):
    log("Building D1 profiles and cell layout")
    genes, profiles, cells, panel = reference.prepare(c, prefix)
    region = reference.table(prefix + ".mixtures.tsv", index_col=0)
    root = Path(c["reference"])
    tx = load_transcripts(root / "gencode.vM36.basic.annotation.gtf", set(genes.transcript))
    carriers = variants.masks(c, cells)
    with pysam.FastaFile(str(root / "GRCm39.primary_assembly.genome.fa")) as genome:
        log("Selecting controls and matched synthetic panels")
        sites = variants.catalog(c, genes, profiles, region, panel, tx, genome, carriers)
        # Keep the full design, including panel eligibility, for the smoke test.
        run = dict(c, templates=c["run_templates"], reads=c["run_reads"])
        log(f"Sampling {run['templates']} molecules for {len(sites)} sites")
        molecules.generate(run, prefix, genes, profiles, cells, carriers, sites, tx, genome)
        variants.write_catalog(c, prefix, sites, carriers, tx, genome)
    log("Template sampling complete")
    Path(prefix + ".design.done").touch()


def make_truth(c, prefix):
    molecules.sparse_truth(c, prefix)
    cells = reference.table(prefix + ".cells.tsv.gz")
    n = c["cell_height"] * c["cell_width"]
    bc = np.load(prefix + ".barcodes.npy", mmap_mode="r")
    with molecules.compressed(prefix + ".barcode_types.tsv.gz") as out:
        out.write(b"#barcode\tcell_type\tregion\n")
        for i, t, region in cells[["cell_id", "cell_type", "region"]].itertuples(index=False, name=None):
            suffix = f"\t{t}\t{region}\n".encode()
            out.writelines(x + suffix for x in bc[i*n:(i+1)*n].tolist())
    Path(prefix + ".truth.done").touch()


def jobs(c, directory):
    for i, start in enumerate(range(0, c["run_templates"], c["part_size"])):
        seed = int(np.random.SeedSequence([c["seed"], 2, i]).generate_state(1)[0])
        yield (str(directory / f"part{i:05}"), start, min(start + c["part_size"], c["run_templates"]), seed)


def finished(part):
    paths = [Path(part + ext) for ext in (".json", ".fastq.gz", ".template_variants.tsv.gz", ".templates.fasta.gz")]
    return (all(p.is_file() and p.stat().st_size for p in paths)
            and paths[1].stat().st_size == json.loads(paths[0].read_text())["fastq_bytes"])


def merge(parts, prefix, suffix, header=None):
    target = Path(prefix + suffix)
    tmp = target.with_suffix(".tmp")
    with tmp.open("wb") as out:
        if header:
            out.write(gzip.compress(header))
        for part in parts:
            with open(part + suffix, "rb") as stream:
                shutil.copyfileobj(stream, out, length=4 << 20)
    tmp.replace(target)


def run(c, directory):
    prefix = str(directory / directory.name)
    validate(c)
    manifest = Path(prefix + ".config.json")
    if manifest.exists():
        if json.loads(manifest.read_text()) != c:
            raise ValueError("This output has a different configuration. Use a new directory.")
    else:
        if any(directory.glob(directory.name + ".*")) or (directory / "parts").exists():
            raise ValueError("Refusing to overwrite an existing dataset")
        manifest.write_text(json.dumps(c, indent=2) + "\n")
    done = Path(prefix + ".done")
    if done.exists():
        log("Already complete", prefix)
        return
    if not Path(prefix + ".design.done").exists():
        design(c, prefix)
    work = directory / "parts"
    work.mkdir(exist_ok=True)
    tasks = list(jobs(c, work))
    parts = [job[0] for job in tasks]
    pending = [job for job in tasks if not finished(job[0])]
    if pending:
        log("Loading NanoSim", c["model"])
        reads.init_reads(c, prefix)
        log("Running", len(pending), "of", len(tasks), "parts on", c["workers"], "workers")
        start = time.monotonic()
        # Fork after loading the read-only transcript sequences and model.
        with ProcessPoolExecutor(max_workers=c["workers"] + 1,
                                 mp_context=multiprocessing.get_context("fork")) as pool:
            truth = None
            if not Path(prefix + ".truth.done").exists():
                truth = pool.submit(make_truth, c, prefix)
            futures = [pool.submit(reads.render, job) for job in pending]
            if truth is not None:
                futures.append(truth)
            count = len(tasks) - len(pending)
            for future in as_completed(futures):
                result = future.result()
                if future is truth:
                    log("Sparse truth tables complete")
                else:
                    part, stats = result
                    count += 1
                    log(f"{count}/{len(tasks)}", Path(part).name, stats["reads"], "reads",
                        f"{time.monotonic()-start:.1f} s elapsed")
    if not Path(prefix + ".truth.done").exists():
        make_truth(c, prefix)
    stats = [json.loads(Path(p + ".json").read_text()) for p in parts]
    totals = {k: sum(row[k] for row in stats) for k in stats[0]}
    if (totals["templates"], totals["reads"]) != (c["run_templates"], c["run_reads"]):
        raise ValueError("Incomplete simulation")
    totals["error_rate"] = sum(totals[k] for k in ("mis", "ins", "del")) / totals["reference_bases"]
    log("Merging", totals)
    merge(parts, prefix, ".template_variants.tsv.gz",
          b"#template_id\tvariant_id\ttranscript_id\ttranscript_pos\ttype\n")
    merge(parts, prefix, ".fastq.gz")
    if Path(prefix + ".fastq.gz").stat().st_size != totals["fastq_bytes"]:
        raise ValueError("FASTQ merge size mismatch")
    Path(prefix + ".summary.json").write_text(json.dumps(totals, indent=2) + "\n")
    done.touch()
    for part in parts:
        for ext in (".template_variants.tsv.gz", ".fastq.gz"):
            Path(part + ext).unlink()
    log("Finished", prefix)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", required=True, type=Path)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("gl261.json"))
    parser.add_argument("--pilot", action="store_true", help="25K templates and 50K reads, same site design")
    args = parser.parse_args()
    c = json.loads(args.config.read_text())
    c.update(run_templates=c["templates"], run_reads=c["reads"])
    if args.pilot:
        c.update(run_templates=25000, run_reads=50000, workers=4, part_size=3125)
    directory = args.output.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".gl261.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(c, directory)


if __name__ == "__main__":
    main()
