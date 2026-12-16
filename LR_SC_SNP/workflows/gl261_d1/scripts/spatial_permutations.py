"""Resumable depth-conditioned Moran test on the complete spatial-screen family."""
import hashlib
import json
import math
import os
from multiprocessing import get_context
from pathlib import Path
import sqlite3
import time

from numba import njit
import numpy as np

from spatial_screen import DEST, FDR, K, WORKERS, identity, spatial

BUDGET = 9999
SEED = 0
ARCHIVE = {}
STOP_COUNT = None


@njit(cache=True)
def score_map(values, occupied, n_occupied, neighbors, indegree):
    n, k = neighbors.shape
    if n_occupied <= n // 4:
        # On an out-regular directed graph, centering the numerator cancels the
        # outgoing-degree term against the mean-squared term.
        total = 0.0
        squared = 0.0
        incoming = 0.0
        cross = 0.0
        for i in range(n_occupied):
            node = occupied[i]
            value = values[node]
            total += value
            squared += value * value
            incoming += value * indegree[node]
            for j in neighbors[node]:
                cross += value * values[j]
        mean = total / n
        numerator = cross - mean * incoming
        denominator = squared - total * mean
    else:
        # Direct centering is stable even for nearly constant or constant maps.
        centered = values - values[0]
        centered -= centered.mean()
        numerator = 0.0
        denominator = 0.0
        for i in range(n):
            value = centered[i]
            neighbor_sum = 0.0
            for j in neighbors[i]:
                neighbor_sum += centered[j]
            numerator += value * neighbor_sum
            denominator += value * value
    return numerator / (k * denominator) if denominator > 0 else 0.0


@njit(cache=True)
def draw_maps(depth, minor, neighbors, indegree, observed, budget, stop_count, rng):
    n = len(depth)
    # Each slot represents one callable UMI. A uniformly sampled prefix without
    # replacement gives exactly the multivariate-hypergeometric bin counts.
    slots = np.repeat(np.arange(n, dtype=np.int32), depth)
    occupied = np.empty(n, dtype=np.int32)
    counts = np.zeros(n, dtype=np.int64)
    values = np.zeros(n)
    extreme = 0
    for draw in range(1, budget + 1):
        used = 0
        for j in range(minor):
            position = rng.integers(j, len(slots))
            node = slots[position]
            slots[position], slots[j] = slots[j], node
            if counts[node] == 0:
                occupied[used] = node
                used += 1
            counts[node] += 1
        for i in range(used):
            node = occupied[i]
            values[node] = counts[node] / depth[node]
        if score_map(values, occupied, used, neighbors, indegree) >= observed - 1e-12:
            extreme += 1
        if extreme >= stop_count:
            return draw, extreme
        for i in range(used):
            node = occupied[i]
            counts[node] = 0
            values[node] = 0.0
        # Uniform sampling from any current slot order has the same conditional
        # law, so the shuffled order can be reused on the next independent draw.
    return budget, extreme


def futility_count(budget, fdr, candidates, eligible):
    # Maximal possible BH rejection rank is the number entering permutations.
    # ceil(...) is conservative even at an exactly attainable boundary.
    return math.ceil((budget + 1) * fdr * candidates / max(eligible, 1))


def check(index):
    a = ARCHIVE
    v = int(a["checked"][index])
    s = slice(a["offset"][index], a["offset"][index+1])
    cells, alt, depth = (a[x][s] for x in ("cells", "alt", "depth"))
    graph, _ = spatial.spatial_graph(cells, K)
    neighbors = graph.indices.reshape(len(depth), K)
    indegree = np.bincount(graph.indices, minlength=len(depth))
    observed = spatial.moran_scores((alt/depth)[:, None], graph)[0]
    if not np.isclose(observed, a["stats"][v,0], atol=1e-12, rtol=1e-12):
        raise ValueError(f"Screen/recount Moran mismatch at {v}: {observed}")
    total = int(alt.sum())
    # I(x) = I(1-x). Simulate whichever allele has fewer molecules.
    minor = min(total, int(depth.sum()) - total)
    draws, extreme = draw_maps(depth, minor, neighbors, indegree, observed, BUDGET, STOP_COUNT,
                               np.random.default_rng(SEED + v))
    return v, draws, extreme


def write_output(a, db):
    n = len(a["ids"])
    eligible = a["eligible"]
    status = np.full(n, "ineligible", dtype=object)
    status[eligible] = "screened_out"
    status[a["failed"]] = "failed"
    depth = np.zeros(n,dtype=np.int64)
    tails = np.zeros(n,dtype=np.int64)
    perm = np.full(n,np.nan)
    for v, draws, extreme in db.execute("SELECT site, draws, extreme FROM results"):
        depth[v], tails[v] = draws, extreme
        if draws == BUDGET:
            status[v] = "tested"
            perm[v] = (1 + extreme) / (BUDGET + 1)
        else:
            status[v] = "stopped_futility"
            if extreme < STOP_COUNT:
                raise RuntimeError(f"Invalid stopped checkpoint at {v}")
    if not np.all(depth[a["checked"]] > 0):
        raise RuntimeError("Missing candidate permutations")
    p_bh = np.where(np.isfinite(perm[eligible]),perm[eligible],1.0)
    q = np.full(n,np.nan)
    q[eligible] = spatial.benjamini_hochberg(p_bh)
    passing = (status == "tested") & (q < FDR)
    # Even granting every stopped site its most favorable possible final p-value
    # must leave all BH decisions unchanged under this budget.
    optimistic = p_bh.copy()
    stopped = (status[eligible] == "stopped_futility")
    optimistic[stopped] = (1 + tails[eligible[stopped]]) / (BUDGET + 1)
    np.testing.assert_array_equal(spatial.benjamini_hochberg(optimistic) < FDR, passing[eligible])
    path = DEST/"bin8.spatial_sites.tsv"
    temp = path.with_suffix(".tmp")
    with temp.open("w") as out:
        print("#variant_id","covered_cells","cells_alt_fraction_gt_0.5","moransI","z_score","pvalue",
              "qvalue","perm_pvalue","final_qvalue","pass","status","edge_length_p95","edge_length_max",
              "permutations_done","extreme_draws","perm_lower_bound","p_used_for_BH",sep="\t",file=out)
        for v, vid in enumerate(a["ids"]):
            mi,z,p,p95,longest,aq = a["stats"][v]
            lower = (1 + tails[v])/(BUDGET+1) if depth[v] else np.nan
            bh = (perm[v] if np.isfinite(perm[v]) else 1.) if status[v]!="ineligible" else np.nan
            print(vid,a["covered"][v],a["alt_cells"][v],spatial.fmt(mi,"%.4f"),spatial.fmt(z,"%.3f"),
                  spatial.fmt(p,"%.17g"),spatial.fmt(aq,"%.17g"),spatial.fmt(perm[v],"%.17g"),
                  spatial.fmt(q[v],"%.17g"),int(passing[v]),status[v],spatial.fmt(p95,"%.6g"),
                  spatial.fmt(longest,"%.6g"),depth[v],tails[v],spatial.fmt(lower,"%.17g"),
                  spatial.fmt(bh,"%.17g"), sep="\t",file=out)
    os.replace(temp,path)
    print(f"Finished {len(eligible)} eligible, {len(a['checked'])} screened in, {stopped.sum()} "
          f"stopped early, {passing.sum()} pass q < {FDR}, {depth.sum():,} draws",flush=True)


def run():
    global ARCHIVE, STOP_COUNT
    with np.load(DEST/"screen.npz",allow_pickle=False) as archive:
        ARCHIVE = {key:archive[key] for key in archive.files}
    a = ARCHIVE
    if a["input_signature"].item() != identity():
        raise RuntimeError("Input signature changed after spatial screening")
    spatial.COORDS = a["coords"]
    m, candidates = len(a["eligible"]), len(a["checked"])
    STOP_COUNT = futility_count(BUDGET, FDR, candidates, m)
    signature = json.dumps([a["input_signature"].item(),BUDGET,SEED,FDR,K,
                            hashlib.sha256(Path(__file__).read_bytes()).hexdigest()])
    with sqlite3.connect(DEST/"permutations.sqlite") as db:
        db.execute("CREATE TABLE IF NOT EXISTS metadata (id INTEGER PRIMARY KEY, signature TEXT)")
        db.execute("CREATE TABLE IF NOT EXISTS results (site INTEGER PRIMARY KEY, draws INTEGER, extreme INTEGER)")
        db.execute("INSERT OR IGNORE INTO metadata VALUES (1,?)",(signature,))
        if db.execute("SELECT signature FROM metadata WHERE id=1").fetchone()[0] != signature:
            raise RuntimeError("Checkpoint settings differ from this run")
        db.commit()
        seen = {v for v, in db.execute("SELECT site FROM results")}
        todo = [i for i,v in enumerate(a["checked"]) if int(v) not in seen]
        # Large loci start early to reduce the tail of the parallel run.
        todo.sort(key=lambda i:a["offset"][i+1]-a["offset"][i],reverse=True)
        print(f"Resuming {len(seen)}/{candidates}; cap {BUDGET}, stop at {STOP_COUNT} exceedances; "
              f"{WORKERS} workers",flush=True)
        # Prime the compiled kernel once before forking workers.
        draw_maps(np.array([1,1]),1,np.array([[1],[0]],np.int32),np.array([1,1]),-1.,1,1,np.random.default_rng(1))
        start=time.monotonic()
        if todo:
            with get_context("fork").Pool(WORKERS) as pool:
                for i, record in enumerate(pool.imap_unordered(check,todo),1):
                    db.execute("INSERT INTO results VALUES (?,?,?)",record)
                    if i % 16 == 0 or i == len(todo):
                        db.commit()
                    if i % 100 == 0 or i == len(todo):
                        print(f"Completed {len(seen)+i}/{candidates}, {time.monotonic()-start:.1f} seconds",flush=True)
        write_output(a, db)


if __name__ == "__main__":
    run()
