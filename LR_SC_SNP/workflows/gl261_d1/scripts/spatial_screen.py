"""Checkpoint the production Moran screen and its candidate molecule counts."""
import hashlib
import json
import os
from multiprocessing import get_context
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CALLS = ROOT.parent / "snv_a" / "lr_sc_snp"
CALLER = Path("/abga/work/andreyp/analysis/SNV_spatial/ngs-analysis/LR_SC_SNP")
DEST = ROOT / "spatial" / "perm9999"
SITES = CALLS / "calls.sites.tsv"
COUNTS = CALLS / "calls.barcode_counts.tsv.gz"
MAPPING = ROOT / "inputs/bin8_to_unit.tsv.gz"
COORDS = ROOT / "inputs/bin8_coords.tsv.gz"
WORKERS = 16
K = 10
FDR = 0.05
sys.path.insert(0, str(CALLER))
import spatial_filter as spatial

VALUES = None


def identity():
    files = [SITES, COUNTS, MAPPING, COORDS, CALLER/"spatial_filter.py", CALLER/"celltype_filter.py",
             Path(__file__)]
    # Include modification times and lengths of large read-only inputs. Hash small code inputs.
    return json.dumps([[str(p), p.stat().st_size, p.stat().st_mtime_ns,
                        hashlib.sha256(p.read_bytes()).hexdigest() if p.suffix == ".py" else None]
                       for p in files])


def screen(v):
    return spatial.screen_site((v, *VALUES.eligible[v], K))


def prepare():
    global VALUES
    DEST.mkdir(parents=True, exist_ok=True)
    target = DEST/"screen.npz"
    signature = identity()
    if target.exists():
        with np.load(target, allow_pickle=False) as archive:
            if archive["input_signature"].item() != signature:
                raise RuntimeError("Inputs differ from the saved screen. Use a fresh results directory.")
        print("Reusing completed analytic screen", flush=True)
        return
    print("Reading on-tissue bin coordinates and joint per-bin counts", flush=True)
    mapping = spatial.load_two_columns(str(MAPPING))
    coord = spatial.load_coords(str(COORDS))
    names = sorted(coord)
    spatial.COORDS = np.array([coord[c] for c in names])
    cell_index = {c: i for i,c in enumerate(names)}
    barcodes = [b for b,c in mapping.items() if c in cell_index]
    indices = np.array([cell_index[mapping[b]] for b in barcodes], dtype=np.int64)
    ids = spatial.load_variant_ids(SITES)
    VALUES = spatial.CellValues(np.ones(len(ids), dtype=bool), 50)
    spatial.read_cell_values(COUNTS, pd.Index(barcodes), indices, pd.Index(ids), VALUES)
    eligible = np.array(sorted(VALUES.eligible), dtype=int)
    print(f"{len(ids)} variants; {len(eligible)} eligible; {len(names)} bins; "
          f"{VALUES.unmapped_umis} UMIs outside mapping", flush=True)
    # Columns match the original analytic output, including the full-precision p-values.
    stats = np.full((len(ids), 6), np.nan)
    failed = np.zeros(len(ids), dtype=bool)
    start = time.monotonic()
    with get_context("fork").Pool(WORKERS) as pool:
        for i, (v, mi, z, p, p95, longest, error) in enumerate(
                pool.imap_unordered(screen, eligible.tolist(), chunksize=32), 1):
            stats[v,:5] = [mi,z,p,p95,longest]
            if error is not None:
                failed[v] = True
                print(f"Analytic failure {ids[v]} {error}", flush=True)
            if i % 20000 == 0:
                print(f"Analytic screen {i}/{len(eligible)}, {time.monotonic()-start:.0f} seconds", flush=True)
    raw = stats[eligible,2]
    stats[eligible,5] = spatial.benjamini_hochberg(np.where(np.isfinite(raw), raw, 1.0))
    keep = ~failed[eligible] & ((stats[eligible,5] < FDR) | ~np.isfinite(raw))
    checked = eligible[keep]
    offsets = np.r_[0,np.cumsum([len(VALUES.eligible[v][0]) for v in checked],dtype=np.int64)]
    fields = [np.concatenate([VALUES.eligible[v][j] for v in checked]) if len(checked)
              else np.empty(0,dtype=np.int64) for j in range(3)]
    with target.with_suffix(".tmp").open("wb") as stream:
        np.savez(stream, input_signature=signature, ids=np.asarray(ids), coords=spatial.COORDS, eligible=eligible,
                 checked=checked, covered=VALUES.covered, alt_cells=VALUES.alt_cells, failed=failed, stats=stats,
                 offset=offsets, cells=fields[0], alt=fields[1], depth=fields[2])
    os.replace(target.with_suffix(".tmp"),target)
    print(f"Saved screen and callable counts for {len(checked)} of {len(eligible)} eligible alleles",flush=True)


if __name__ == "__main__":
    prepare()
