"""Independent direct checks for every 8-clique extracted by clique18.cpp."""
from pathlib import Path
from itertools import combinations
from ternary_ops import dot,rref
from rebase18 import pos,check_catalogue
maps=[
    list(range(1,19)),
    [4,-3,-2,1,6,5,-7,-8,-12,-11,-10,-9,16,-14,-15,13,17,-18],
    [2,1,-4,-3,-5,-6,-7,-8,-9,-10,-11,-12,16,15,14,13,-17,-18],
    [4,-3,-2,1,-5,-6,-8,-7,-11,-12,-9,-10,16,-14,-15,13,17,-18],
]

def eight():
    frames=[tuple(map(int,row.split())) for row in Path('check18.frames').read_text().splitlines()]
    d={}
    for line in Path('check18.in').read_text().splitlines():
        _,i,*v=map(int,line.split())
        d[i]=tuple(v)
    result=[]
    for line in Path('check18.eights').read_text().splitlines():
        family=tuple(tuple(d[x] for x in frames[int(t)])for t in line.split())
        result.append(family)
    assert len(result)==4
    return result

def canon(F):
    return tuple(sorted(tuple(sorted(pos(x)for x in M))for M in F))

def witness():
    return tuple(tuple(tuple((int(t)+1)%3-1 for t in row) for row in block.splitlines())for block in Path('../lower18-8.txt').read_text().strip().split('\n\n'))

def check(F):
    assert len(F)==8
    for W in F:
        assert len(W)==18 and all(len(x)==18 and set(x)<={0,-1,1}for x in W)
        assert all(dot(x,y)==9*(i==j)for i,x in enumerate(W)for j,y in enumerate(W))
    for W,V in combinations(F,2):
        assert all(dot(x,y)in (0,3,-3) for x in W for y in V)
    return rref([x for W in F for x in W])

if __name__=='__main__':
    assert __debug__
    G=check_catalogue()[144]
    R=eight()
    assert len(set(map(canon,R)))==4
    for i,F in enumerate(R):
        H=check(F)
        assert H==rref(G) and all(rref(W)==H for W in F)
        P=maps[i]
        assert sorted(map(abs,P))==list(range(1,19))
        image=[[tuple((1 if t>0 else -1)*x[abs(t)-1]for t in P)for x in W]for W in R[0]]
        assert canon(image)==canon(F)
        print(i,'Gram and all cross products OK, single ranks all 8, same span as 144, signed permutation verified')
    if Path('../lower18-8.txt').exists():
        F=witness()
        check(F)
        print('lower18-8.txt matched index',list(map(canon,R)).index(canon(F)))
