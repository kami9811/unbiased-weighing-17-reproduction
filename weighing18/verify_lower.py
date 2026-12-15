from pathlib import Path
from itertools import combinations
import sys
def check(path):
 matrices=[[[[0,1,-1][int(t)] for t in row] for row in block.splitlines()] for block in Path(path).read_text().strip().split('\n\n')]
 n=len(matrices[0])
 assert __debug__ and n==18 and len(matrices)==8
 def dot(v,w):return sum(x*y for x,y in zip(v,w))
 for M in matrices:
    assert len(M)==n
    for i,row in enumerate(M):
       assert len(row)==n
       for j,v in enumerate(M):assert dot(row,v)==9*(i==j)
 for A,B in combinations(matrices,2):
    G=[[dot(a,b) for a in A] for b in B]
    for i,r in enumerate(G):
       assert set(r)<={0,3,-3}
       for j,v in enumerate(G): assert dot(r,v)==81*(i==j)
 print('Order',n,'matrices',len(matrices),'cross-Grams',len(list(combinations(matrices,2))),'PASS')
if __name__=='__main__':
 for f in sys.argv[1:]:check(f)
