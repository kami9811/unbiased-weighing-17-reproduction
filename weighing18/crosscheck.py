"""Alternative enumeration of ternary words and quartets. No routine from prepare.py is imported."""
from pathlib import Path
from itertools import combinations,product
from collections import Counter
import sys,re
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def plus(a,b,z):
    return tuple((p+q*z+1)%3-1 for p,q in zip(a,b))
def direct(g):
    rows=[(0,)*18]
    for v in g:
        rows=[plus(x,v,k) for x in rows for k in (1,0,-1)]
    assert len(set(rows))==6561
    return [x for x in rows if x.count(0)==9 and next(a for a in x if a)==1]
def syndromes(g):
    e=[tuple(v[j] for v in g) for j in range(18)]
    for size in range(1,5):
        for J in combinations(range(18),size):
            for tail in product([1,-1],repeat=size-1):
                coeff=(1,)+tail
                if all(sum(coeff[h]*e[j][i] for h,j in enumerate(J))%3==0 for i in range(8)):
                    yield tuple(coeff[J.index(h)] if h in J else 0 for h in range(18))
def generate(rows,a):
    lead=[tuple((dot(x,a)//3)*b for b in x) for x in rows if dot(x,a)]
    neighbors=[set(j for j,y in enumerate(lead) if j<i and not dot(x,y)) for i,x in enumerate(lead)]
    Q=[]
    for i in range(len(lead)):
        for j in neighbors[i]:
            both=neighbors[i]&neighbors[j]
            for k in both:
                for l in both&neighbors[k]:
                    t=[lead[u] for u in (i,j,k,l)]
                    assert all(sum(v)==3*z for v,z in zip(zip(*t),a))
                    Q.append(t)
    return Q
def main():
    raw=Path(sys.argv[1]).read_text()
    lines=re.findall(r'\[ GF\(3\) \| (.*?)\]',raw)
    assert len(lines)==1280
    freq=Counter()
    for j in range(160):
        g=[tuple(map(int,r.split(','))) for r in lines[8*j:8*j+8]]
        it=syndromes(g)
        a=next(it,None)
        d=18-a.count(0) if a else 5
        freq[d]+=1
        if d!=4: continue
        L=direct(g)
        R=[x for x in L if dot(x,a)==0]
        Q=generate(L,a)
        print(j+1,len(Q),len(R))
        for t in Q:print(*(x for v in t for x in v))
        for r in R:print(*r)
        if j+1==134:
            T=generate(L,next(it))
            print(len(T))
            for t in T:print(*(x for v in t for x in v))
    assert freq=={1:23,2:57,3:51,4:27,5:2}
if __name__=='__main__':main()
