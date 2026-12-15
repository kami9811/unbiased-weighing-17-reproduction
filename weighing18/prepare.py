"""Generate the exhaustive inputs for the two C++ checks. Python >=3.9."""
from collections import Counter,defaultdict
from itertools import product,combinations
from pathlib import Path
from hashlib import sha256
import sys,re
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def support(a):
    return tuple(i for i,x in enumerate(a) if x)
def catalogue(path):
    data=Path(path).read_bytes()
    assert sha256(data).hexdigest()=='db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412'
    groups=data.decode('ascii').split('LinearCode<')[1:]
    assert len(groups)==160
    for i,b in enumerate(groups,1):
        g=[tuple(map(int,line.split(','))) for line in re.findall(r'\[ GF\(3\) \| ([^\]]+)\]',b)]
        assert len(g)==8 and all(len(v)==18 and set(v)<={0,1,2} for v in g)
        assert all(dot(r,t)%3==0 for r in g for t in g)
        # rank test, no reliance on systematic form
        M=g[:]
        for j in range(18):
            p=next((r for r in M if r[j]),None)
            if p is None:continue
            M.remove(p)
            M=[tuple((x-y*r[j]*p[j])%3 for x,y in zip(r,p)) for r in M]
        assert not M
        yield i,g
def short_lines(g):
    gt=list(zip(*g))
    for k in range(1,5):
        for jj in combinations(range(18),k):
            cols=[gt[j] for j in jj]
            for rest in product((1,-1),repeat=k-1):
                s=(1,)+rest
                if all(dot(s,c)%3==0 for c in zip(*cols)):
                    a=[0]*18
                    for j,u in zip(jj,s):a[j]=u
                    assert all(dot(a,r)%3==0 for r in g)
                    yield tuple(a)
def projective(g):
    cols=list(zip(*g))
    lines=defaultdict(list)
    for u in product(range(3),repeat=8):
        if next((x for x in u if x),0)!=1:continue
        v=tuple((dot(u,c)+1)%3-1 for c in cols)
        lines[18-v.count(0)].append(v)
    assert sum(map(len,lines.values()))==3280
    return lines
def four(i,L,a,f,second=False):
    slots=[[] for _ in range(4)]
    residual=[]
    for v in L:
        u=dot(v,a)
        if u==0:
            residual.append(v)
            continue
        assert abs(u)==3
        x=tuple(r*(u//3) for r in v)
        misses=[k for k,j in enumerate(support(a)) if not x[j]]
        assert len(misses)==1
        slots[misses[0]].append(x)
    lookup=defaultdict(list)
    for x,y in product(slots[0],slots[1]):
        if dot(x,y)==0:
            lookup[tuple(u+v for u,v in zip(x,y))].append((x,y))
    Q=[]
    for z,w in product(slots[2],slots[3]):
        if dot(z,w): continue
        key=tuple(3*t-u-v for t,u,v in zip(a,z,w))
        for x,y in lookup.get(key,[]):
            if all(dot(r,t)==0 for r in (x,y) for t in (z,w)):
                Q.append((x,y,z,w))
    if second:print(len(Q),file=f)
    else:print(i,len(Q),len(residual),file=f)
    for q in Q:print(*(x for r in q for x in r),file=f)
    if not second:
        for r in residual:print(*r,file=f)
def signature(i,lines,f):
    # Projective norm-six vectors, grouped by non-orthogonality.
    assert set(lines).issubset({6,9,12,15,18})
    R=lines[6]
    assert len(R)==24
    parts=set(tuple(j for j,y in enumerate(R) if dot(z,y)) for z in R)
    assert len(parts)==8 and all(len(c)==3 for c in parts)
    assert len(set().union(*map(set,parts)))==24
    def sig(v):
        return tuple(h for h,c in enumerate(sorted(parts)) if any(dot(v,R[j]) for j in c))
    axes=Counter(sig([3*(j==k) for j in range(18)]) for k in range(18))
    groups=defaultdict(list)
    for v in lines[9]:
        groups[sig(v)].append(v)
    assert len(groups[()])==2
    del groups[()]
    assert all(len(key)==4 for key in set(axes)|set(groups))
    assert sum(map(len,groups.values()))==648
    print(i,'axis multiplicities',sorted(axes.values()),'row group sizes',sorted(map(len,groups.values())),flush=True)
    if i==160:
        a,b=axes
        assert sorted(axes.values())==[9,9] and not set(a)&set(b)
        assert len(groups)==8 and not any(not set(x)&set(y) for x,y in combinations(groups,2))
        return
    assert i==144 and len(groups)==10
    assert sorted(axes.values())==[1,1]+[2]*8
    a,b=[s for s in axes if axes[s]==1]
    assert not set(a)&set(b)
    assert set(axes)==set(groups)
    assert sum(not set(x)&set(y) for x,y in combinations(groups,2))==1
    for h,s in enumerate(sorted(groups,key=lambda s:-axes[s])):
        assert len(groups[s])==(63 if h<8 else 72)
        for v in groups[s]:print(h,18+lines[9].index(v),*v,file=f)
def main():
    assert __debug__
    freq=Counter()
    with open('quartets.txt','w') as f,open('groups.txt','w') as out:
        for i,g in catalogue(sys.argv[1]):
            it=short_lines(g)
            a=next(it,None)
            t=len(support(a)) if a else 5
            freq[t]+=1
            if t==3:
                assert len(projective(g)[3])>0
            if t<4:continue
            rows=projective(g)
            if t==4:
                assert len(rows[6])!=24
                four(i,rows[9],a,f)
                if i==134:four(i,rows[9],next(it),f,True)
            else:signature(i,rows,out)
    assert freq=={1:23,2:57,3:51,4:27,5:2}
    print('minimum dual weight (5 means >=5):',sorted(freq.items()),flush=True)
if __name__=='__main__':main()
