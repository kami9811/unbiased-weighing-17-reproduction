"""Independent six-clique check for the fourteen weight-three cases."""
from pathlib import Path
import sys
import numpy as np
from ternary import catalogue_codes, dual, words

def has_clique(pool, size, graph):
    if size==1:
        return bool(pool)
    while pool.bit_count()>=size:
        bit=pool & -pool
        pool ^= bit
        if has_clique(pool & graph[bit.bit_length()-1],size-1,graph):
            return True
    return False

def audit(path):
    checked=0
    for g in catalogue_codes(path):
        ds=words(dual(g));weights=np.count_nonzero(ds,axis=1)
        if weights.min()!=3:
            continue
        a=ds[weights==3][0]
        rows=words(g);rows=rows[np.count_nonzero(rows,axis=1)==9]
        products=rows@a
        rows=rows[abs(products)==3]*np.sign(products[abs(products)==3])[:,None]
        dots=rows@rows.T
        triples=[]
        # Three orthogonal rows meeting a exhaust its squared norm.
        for u in range(len(rows)):
            for v in np.flatnonzero(dots[u,:u]==0):
                for w in np.flatnonzero((dots[u,:v]==0)&(dots[v,:v]==0)):
                    triples.append((u,v,w))
        parts=np.array(triples,dtype=np.int32)
        adj=[]
        for p in parts:
            allowed=np.isin(dots[p],[-3,0,3]).all(axis=0)
            v=allowed[parts].all(axis=1)
            adj.append(int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little'))
        # Equal open neighborhoods are necessarily nonadjacent.
        reps=list({m:u for u,m in enumerate(adj)}.values())
        graph=[sum(1<<j for j,v in enumerate(reps) if (adj[u]>>v)&1) for u in reps]
        assert not has_clique((1<<len(graph))-1,6,graph)
        checked+=1
    assert checked==14
    print('Independent triple generation and six-clique exclusion passed for all 14 codes.')

if __name__=='__main__':audit(Path(sys.argv[1]))
