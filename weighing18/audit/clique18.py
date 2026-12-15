"""Compute the compatibility graph from independent row generation and count every clique."""
from ternary_ops import dot
from pathlib import Path
from collections import Counter
import sys

def graph():
    f=[tuple(map(int,r.split())) for r in Path('check18.frames').read_text().splitlines()]
    rows={}
    for line in Path('check18.in').read_text().splitlines():
        g,i,*x=map(int,line.split())
        rows[i]=x
    ok={x:{y for y in rows if abs(dot(rows[x],rows[y])) in (0,3)}for x in rows}
    N=len(f)
    present={x:0 for x in rows}
    for i,frame in enumerate(f):
        for r in frame:present[r]|=1<<i
    bad={}
    for x in rows:
        mask=0
        for y in set(rows)-ok[x]:mask|=present[y]
        bad[x]=mask
    G=[]
    degrees=[]
    n=(1<<N)-1
    for i,frame in enumerate(f):
        z=0
        for x in frame:z|=bad[x]
        assert (z>>i)&1
        g=n^z
        degrees.append(bin(g).count('1'))
        G.append(g&((1<<i)-1))
    print(len(f),'frames, edges',sum(degrees)//2,'min/max degree',min(degrees),max(degrees),file=sys.stderr,flush=True)
    return G

if __name__=='__main__':
    assert __debug__
    G=graph()
    assert len(G)==36880
    for neighbors in G:
        sys.stdout.buffer.write(neighbors.to_bytes(8*((len(G)+63)//64),'little'))
