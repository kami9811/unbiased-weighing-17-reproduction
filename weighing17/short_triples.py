"""Certify an upper bound from a weight-three dual direction in each rooted code."""
import argparse
from pathlib import Path
from itertools import combinations
import numpy as np
from ternary import catalogue_codes, dual, words

def triples(candidates, a):
    products = candidates @ a
    rows = candidates[abs(products)==3] * np.sign(products[abs(products)==3])[:,None]
    index = {row.tobytes():i for i,row in enumerate(rows)}
    parts = []
    for i,row in enumerate(rows):
        for j in np.flatnonzero(rows[:i] @ row == 0):
            target = 3*a-row-rows[j]
            k = index.get(target.tobytes())
            if k is not None and k < j:
                parts.append((k,j,i))
    return rows,np.array(parts,dtype=int).reshape((-1,3))


def maximum_clique(adj):
    best = []
    def visit(pool, chosen):
        nonlocal best
        if len(chosen)>len(best):
            best=chosen[:]
        order, bound = [],[]
        remaining=pool
        color=0
        while remaining:
            color+=1
            free=remaining
            while free:
                bit=free & -free
                u=bit.bit_length()-1
                remaining^=bit
                free &= ~(bit | adj[u])
                order.append(u)
                bound.append(color)
        for u,k in zip(reversed(order),reversed(bound)):
            if len(chosen)+k <= len(best):
                break
            visit(pool & adj[u], chosen+[u])
            pool ^= 1<<u
    visit((1<<len(adj))-1,[])
    assert all((adj[i]>>j)&1 for i,j in combinations(best,2))
    return len(best)


def triple_bound(candidates, direction):
    rows,parts=triples(candidates,direction)
    allowed=rows@rows.T==3
    adj=[]
    for group in parts:
        ok=allowed[group].all(axis=0)[parts].all(axis=1)
        adj.append(int.from_bytes(np.packbits(ok,bitorder='little').tobytes(),'little'))
    return len(rows),len(parts),maximum_clique(adj)


def main(path):
    print('code dual_minimum candidate_rows triples triple_clique_bound')
    for i,g in enumerate(catalogue_codes(path),1):
        d=words(dual(g)); weights=np.count_nonzero(d,axis=1)
        t=min(weights)
        if t != 3:
            print(i,t,'- -',0 if t==1 else 'rootless')
            continue
        a=d[weights==3][0]
        c=words(g);c=c[np.count_nonzero(c,axis=1)==9]
        print(i,t,*triple_bound(c,a))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('codes',type=Path)
    main(p.parse_args().codes)
