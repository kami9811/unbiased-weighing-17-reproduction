"""Independent generation of type-144/160 signatures from ../18.magma."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product,combinations
from hashlib import sha256
import re
from ternary_ops import dot,span,rref

def check_catalogue():
    raw=Path('../18.magma').read_bytes()
    assert sha256(raw).hexdigest()=='db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412'
    triples=[tuple(map(int,re.findall('[012]',s.partition('|')[2]))) for s in raw.decode().splitlines() if '[ GF(3)' in s]
    assert len(triples)==8*160 and all(len(v)==18 for v in triples)
    H=Counter()
    found={}
    for no in range(1,161):
        G=triples[8*no-8:8*no]
        assert len(rref(G))==8 and all(dot(v,w)%3==0 for v in G for w in G)
        # A small set of columns is dependent iff a short dual word is supported there.
        cols=list(zip(*G))
        w=next((m for m in range(1,5) if any(len(rref(sub))<m for sub in combinations(cols,m))),5)
        H[w]+=1
        if w==5:found[no]=G
    assert sorted(found)==[144,160]
    print('minimum dual distance, last cell >=5',sorted(H.items()),'survivors',list(found))
    return found

def pos(v):
    return v if next(t for t in v if t)>0 else tuple(-t for t in v)
def projective(G):
    words=set(pos(v)for v in span(G) if any(v))
    assert len(words)==3280
    return sorted(v for v in words if v.count(0)==12),sorted(v for v in words if v.count(0)==9)
def signatures(no,G):
    R,B=projective(G)
    assert len(R)==24 and len(B)==650
    todo=set(R);parts=[]
    while todo:
        comp=[todo.pop()]
        for v in comp:
            add=[w for w in todo if dot(v,w)]
            comp.extend(add);todo.difference_update(add)
        parts.append(sorted(comp))
    parts.sort()
    assert len(parts)==8 and all(len(p)==3 for p in parts)
    def mask(v):
        return sum(1<<j for j,p in enumerate(parts) if any(dot(v,w)for w in p))
    axes=Counter(mask([int(i==j)*3 for i in range(18)])for j in range(18))
    groups=defaultdict(list)
    for v in B:groups[mask(v)].append(v)
    assert len(groups.pop(0))==2
    assert all(bin(t).count('1')==4 for t in set(axes)|set(groups))
    pairs=[(i,j)for i,j in combinations(groups,2)if i+j==255]
    print(no,'axes',sorted(axes.items()),'groups',sorted((k,len(v))for k,v in groups.items()),'complementary pairs',pairs)
    if no==160:
        assert sorted(axes.values())==[9,9] and sum(axes)==255
        assert len(groups)==8 and not pairs
        return
    assert len(pairs)==1 and sorted(axes.values())==[1,1]+[2]*8
    assert set(axes)==set(groups)
    assert set(pairs[0])=={i for i,k in axes.items()if k==1}
    # For comparison to old all144.txt only, recover its projective numbering.
    idx={}
    for a in product([0,1,2],repeat=8):
        if next((u for u in a if u),0)!=1:continue
        w=tuple((dot(a,c)+1)%3-1 for c in zip(*G))
        if w.count(0)==9:
            idx[pos(w)]=18+len(idx)
    assert set(idx)==set(B)
    order=sorted(axes,key=lambda x:(-axes[x],x))
    with Path('check18.in').open('w') as out:
        for j,group in enumerate(order):
            assert len(groups[group])==(63 if j<8 else 72)
            for x in groups[group]:print(j,idx[x],*x,file=out)
if __name__=='__main__':
    assert __debug__
    for no,G in check_catalogue().items():signatures(no,G)
