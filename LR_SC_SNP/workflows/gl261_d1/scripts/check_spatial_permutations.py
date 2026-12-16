"""Cross-check the revised sampler against enumeration, upstream scores and two real loci."""
from itertools import combinations
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from spatial_permutations import draw_maps, score_map
from spatial_screen import COORDS, ROOT, K, spatial


def kernel(alt,depth,graph,draws,stop,seed):
    neighbors=graph.indices.reshape(len(depth),-1)
    indegree=np.bincount(graph.indices,minlength=len(depth))
    obs=spatial.moran_scores((alt/depth)[:,None],graph)[0]
    minor=min(alt.sum(),depth.sum()-alt.sum())
    return draw_maps(depth,minor,neighbors,indegree,obs,draws,stop,np.random.default_rng(seed))


def verify_small():
    rng=np.random.default_rng(20261216)
    n=12
    neighbors=np.array([rng.choice(np.delete(np.arange(n),i),3,replace=False) for i in range(n)],dtype=np.int32)
    graph=csr_matrix((np.ones(n*3),neighbors.ravel(),np.arange(0,n*3+1,3)),shape=(n,n))
    indegree=np.bincount(neighbors.ravel(),minlength=n)
    depth=np.array([2,1,1,2,1,2,1,1,1,1,2,1])
    for count in range(n+1):
        chosen=rng.choice(n,count,replace=False)
        y=np.zeros(n)
        y[chosen]=1/depth[chosen]
        assert abs(score_map(y,chosen,count,neighbors,indegree)-spatial.moran_scores(y[:,None],graph)[0])<1e-12
    for alt in (np.array([2,1]+[0]*10),np.array([0,1,1,1]+[0]*8)):
        observed=spatial.moran_scores((alt/depth)[:,None],graph)[0]
        slots=np.repeat(np.arange(n),depth)
        assigned=np.array([np.bincount(slots[list(s)],minlength=n) for s in combinations(range(len(slots)),int(alt.sum()))])
        exact=np.mean(spatial.moran_scores((assigned/depth).T,graph)>=observed-1e-12)
        budget=30000
        full,hits=kernel(alt,depth,graph,budget,budget+1,871)
        assert full==budget and abs(hits/budget-exact)<5*np.sqrt(exact*(1-exact)/budget)+.001
        assert kernel(depth-alt,depth,graph,budget,budget+1,871)==(full,hits)
        stopped,tails=kernel(alt,depth,graph,budget,25,871)
        assert tails==25 and stopped<budget and hits>=tails
        print(f"Exact upper tail {exact:.6f}; simulated {hits/budget:.6f}; early stop {stopped} draws")

    # On a ring with equal depths, the maximal Moran score occurs when the
    # five alternate bins form one contiguous run. Check a tail near the BH cutoff.
    n = 17
    depth = np.ones(n,dtype=np.int64)
    alt = (np.arange(n)<5).astype(np.int64)
    neighbors = np.asarray([[(i-1)%n,(i+1)%n] for i in range(n)],dtype=np.int32)
    graph = csr_matrix((np.ones(n*2),neighbors.ravel(),np.arange(0,n*2+1,2)),shape=(n,n))
    from math import comb
    exact = n/comb(n,5)
    _,hits = kernel(alt,depth,graph,100000,100001,221)
    assert abs(hits/100000-exact)<5*np.sqrt(exact*(1-exact)/100000)
    print(f"Exact clustered-ring upper tail {exact:.6f}; simulated {hits/100000:.6f}")


def verify_targets():
    cells=pd.read_csv(COORDS,sep="\t").set_index("#unit").sort_index()
    spatial.COORDS=cells[["x","y"]].to_numpy()
    source=pd.read_csv(ROOT/"target_cells/production_target_bins.tsv.gz",sep="\t",header=0,
                       names=["variant","bin","alt","depth"])
    source=source[source.bin.isin(cells.index)&(source.depth>0)].sort_values("bin")
    published=pd.read_csv(ROOT/"target_cells/target.spatial_sites.tsv",sep="\t").set_index("#variant_id")
    for vid,t in source.groupby("variant"):
        alt,depth=(t[col].to_numpy().astype("int64") for col in ("alt","depth"))
        graph,_=spatial.spatial_graph(cells.index.get_indexer(t.bin),K)
        observed=spatial.moran_scores((alt/depth)[:,None],graph)[0]
        assert abs(observed-published.loc[vid,"moransI"])<.000051
        start=perf_counter()
        _,hits=kernel(alt,depth,graph,9999,25,71)
        fast=perf_counter()-start
        start=perf_counter()
        upstream=spatial.depth_permutation_pvalue(alt,depth,graph,9999,np.random.default_rng(71))
        old=perf_counter()-start
        assert hits==0 and upstream==.0001
        print(f"{vid}: {len(depth)} bins, Moran I {observed:.7f}; both p=0.0001; "
              f"revised kernel {fast:.3f}s, original {old:.3f}s")


if __name__=="__main__":
    verify_small()
    verify_targets()
