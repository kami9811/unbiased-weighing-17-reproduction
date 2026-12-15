"""An order-nine orthogonal group giving eight W(18,9). Uses only integers."""
from pathlib import Path
from itertools import product
n=18
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def T(A):return list(zip(*A))
eye=[tuple(3*int(i==j) for j in range(n)) for i in range(n)]
def mul(A,B):
    C=T(B)
    assert all(dot(x,y)%3==0 for x in A for y in C)
    return [tuple(dot(x,y)//3 for y in C) for x in A]
def signed(s):return tuple((0,1,-1)[int(x)] for x in s)
def encode(M):return '\n'.join(''.join(str(y%3) for y in r) for r in M)
def reproduce():
    lines=Path(__file__).with_name('generators.txt').read_text().split()
    assert len(lines)==36 and all(len(s)==n for s in lines)
    X,Y=[[signed(s) for s in lines[k:k+18]] for k in [0,18]]
    for A in [X,Y]:
        assert mul(A,T(A))==eye and mul(A,A)==T(A)
    assert mul(X,Y)==mul(Y,X)
    matrices=[mul(a,b) for a,b in product([eye,X,T(X)],[eye,Y,T(Y)])]
    assert matrices[0]==eye
    assert all(abs(x)<=1 for M in matrices[1:] for r in M for x in r)
    assert len({tuple(M) for M in matrices})==9
    return matrices[1:]
if __name__=='__main__':
    assert __debug__
    out='\n\n'.join(encode(M) for M in reproduce())+'\n'
    assert out==Path(__file__).with_name('lower18-8.txt').read_text()
    print('Commuting orthogonal generators, group order 9, all 8 matrices recovered.')
