"""Independently enumerate isotropic subspaces of W-perp/W by pivot patterns."""
import argparse
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
import numpy as np
from ternary import matrices, rref, dual, words
from short_triples import triple_bound


@lru_cache(maxsize=4)
def standard_spaces(s):
    """One reduced row echelon basis for every s-subspace of F3^(2s+1)."""
    dim=2*s+1
    arrangements=[]
    for piv in combinations(range(dim),s):
        cells=[(i,j) for i,p in enumerate(piv) for j in range(p+1,dim) if j not in piv]
        size=3**len(cells)
        arr=np.zeros((size,s,dim),dtype=np.int8)
        arr[:,list(range(s)),list(piv)]=1
        index=np.arange(size,dtype=np.int32)
        for i,j in cells:
            arr[:,i,j]=index%3
            index//=3
        arrangements.append(arr)
    return arrangements


def check(index,w,dirpath):
    lines=(dirpath/f'{index:04d}.txt').read_text().splitlines()
    expected={tuple(line.split()[19:27]) for line in lines}
    assert len(expected)==len(lines)
    base,piv=rref(w)
    k=dual(base)
    quotient=rref((k-k[:,piv]@base)%3)[0]
    h=(quotient@quotient.T)%3
    s=8-len(base)
    count=0
    got=set()
    rooted_bounds=[]
    for patterns in standard_spaces(s):
        gram=((patterns@h)%3)@patterns.transpose(0,2,1)
        iso=(gram%3==0).all(axis=(1,2))
        for m in patterns[iso]:
            count+=1
            g=rref(np.vstack([base,m@quotient%3]))[0]
            lines=words(g)
            weights=np.count_nonzero(lines,axis=1)
            roots=lines[weights==3]
            if len(roots):
                # Only lines that could belong to a mate of this fixed W are needed.
                weight_nine=lines[weights==9]
                candidates=weight_nine[np.isin(weight_nine @ w.T,(-3,0,3)).all(axis=1)]
                _,_,bound=triple_bound(candidates,roots[0])
                assert bound < 5,(index,bound)
                rooted_bounds.append(1+bound)
                continue
            got.add(tuple(''.join(str(int(x)) for x in row) for row in g))
    assert count==prod(3**j+1 for j in range(1,s+1)),(index,s,count)
    assert got==expected,(index,len(got),len(expected))
    return count,len(got),rooted_bounds


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('matrices')
    p.add_argument('branch_directory',type=Path)
    args=p.parse_args()
    counts=[check(i,w,args.branch_directory) for i,w in enumerate(matrices(args.matrices),1)]
    total=sum(count for count,_,_ in counts)
    rootless=sum(count for _,count,_ in counts)
    rooted=[bound for _,_,bounds in counts for bound in bounds]
    assert total==rootless+len(rooted)
    print('Anchors 2360; maximal extensions',total,'; rootless',rootless,'; rooted',len(rooted))
    print('Rooted upper bounds (including anchor):', {x:rooted.count(x) for x in sorted(set(rooted))})
