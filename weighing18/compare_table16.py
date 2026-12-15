"""Read 72 row strings from Araya et al., Table 16 (0,1,2; 2 denotes -1).
Supply the numerical entries only, in published matrix and row order.
No third-party matrix data are included here.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def parse(rows,n):
    assert len(rows)==18*n
    assert all(len(s)==18 and set(s)<=set("012") for s in rows)
    a=[tuple((0,1,-1)[int(c)] for c in s) for s in rows]
    for i,x in enumerate(a):
        for j,y in enumerate(a[:i+1]):
            z=dot(x,y)
            if i//18==j//18: assert z==9*(i==j)
            else: assert abs(z) in (0,3)
    return [a[i:i+18] for i in range(0,18*n,18)]
def basis(rows):
    b={}
    for v in rows:
        x=[a%3 for a in v]
        for p,y in sorted(b.items()): x=[(t-x[p]*u)%3 for t,u in zip(x,y)]
        if any(x):
            p=next(i for i,v in enumerate(x) if v)
            b[p]=tuple((x[p]*u)%3 for u in x)
    return tuple(b.values())
def weight_enum(rows):
    A=basis(rows)
    span={(0,)*18}
    for a in A:
        span={tuple((x+c*y)%3 for x,y in zip(t,a)) for t in span for c in range(3)}
    assert len(span)==3**len(A)
    return len(A),sorted(Counter(18-x.count(0) for x in span).items())
def short(rows):
    a=basis(rows)
    for w in range(1,6):
        for I in combinations(range(18),w):
            for signs in product([1,-1],repeat=w-1):
                if all((x[I[0]]+sum(x[j]*t for j,t in zip(I[1:],signs)))%3==0 for x in a):
                    return w,list(zip((i+1 for i in I),(1,)+signs))
    return '>5'
if __name__=="__main__":
    assert __debug__
    known=parse(sys.stdin.read().split(),4)
    here=Path(__file__).resolve().parent
    found=parse((here/'lower18-8.txt').read_text().split(),8)
    for name,F in [('Table 16',known),('Our 8',found)]:
        print(name,'all Gram and cross-product tests passed')
        print('single ranks',[len(basis(M)) for M in F])
        print('rank and weight distribution',weight_enum(sum(F,[])))
        print('short dual direction',short(sum(F,[])))
    print('subsets of four',Counter(weight_enum(sum(x,[]))[0] for x in combinations(found,4)))
    def transitions(F):
        identity=[tuple(3*(i==j) for i in range(18)) for j in range(18)]
        ranks=[]
        for X,Y in combinations([identity]+F,2):
            assert all(dot(x,y)%3==0 for x in X for y in Y)
            Z=[tuple(dot(x,y)//3 for y in Y) for x in X]
            ranks.append(len(basis(Z)))
        return sorted(Counter(ranks).items())
    a=transitions(known)
    b=transitions(found)
    print('all basis pairs, Table 16, rank : count',a)
    print('all basis pairs, this witness, rank : count',b)
    assert any(t<8 for t,_ in a) and b==[(8,36)]
