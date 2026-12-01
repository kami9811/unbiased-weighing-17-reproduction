"""Complete four compatible triples above one fixed weight-three direction."""
from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from short_triples import triples

def cliques(sets, pool, size):
    if size == 0:
        yield ()
        return
    while pool.bit_count() >= size:
        bit = pool & -pool
        pool ^= bit
        u = bit.bit_length()-1
        for rest in cliques(sets, pool & sets[u], size-1):
            yield (u,)+rest

def mask(v):
    return int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')

def solve(data):
    cand, root = data['rows'], data['root']
    oriented, parts = triples(cand,root)
    links = oriented @ oriented.T == 3
    adj = [mask(links[g].all(axis=0)[parts].all(axis=1)) for g in parts]
    base = cand[cand @ root == 0]
    own = [(base @ oriented[g].T == 0).all(axis=1) for g in parts]
    cross = [np.isin(base @ oriented[g].T,(-3,0,3)).all(axis=1) for g in parts]
    counts = [0,0,0,0]
    answers = []
    for quad in cliques(adj,(1<<len(adj))-1,4):
        counts[0] += 1
        groups = [base[own[t] & np.logical_and.reduce([cross[u] for u in quad if u!=t])] for t in quad]
        if min(map(len,groups)) < 14: continue
        counts[1] += 1
        options=[]
        for t, rows in zip(quad,groups):
            ok=rows @ rows.T == 0
            orth=[mask(row) for row in ok]
            mats=[np.vstack([oriented[parts[t]],rows[list(indices)]]) for indices in cliques(orth,(1<<len(rows))-1,14)]
            if not mats: break
            options.append(mats)
        if len(options)!=4: continue
        counts[2]+=1
        def extend(mats,i):
            if i==4:
                counts[3]+=1
                fam=np.vstack([data['W'],*mats])
                answers.append(' '.join(''.join(str(int(x)%3) for x in row) for row in fam))
                return
            for a in options[i]:
                if all(np.isin(a@b.T,(-3,0,3)).all() for b in mats):
                    extend(mats+[a],i+1)
        extend([],0)
    return counts,answers

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('branches',type=Path);p.add_argument('output',type=Path)
    args=p.parse_args()
    with args.output.open('w') as out:
        for f in sorted(args.branches.glob('*.npz')):
            with np.load(f) as z: counts,answers=solve(z)
            print(f.stem,*counts,flush=True)
            for s in answers: print(s,file=out)
