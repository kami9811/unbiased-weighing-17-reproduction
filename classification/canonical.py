"""Canonicalize all five matrix families, with and without a distinguished basis."""
import argparse
from pathlib import Path
import subprocess
import numpy as np

def graph(matrix,marked):
    if marked:
        n=209
        g=np.zeros((n,n),dtype=bool)
        for i in range(102):
            g[2*i,2*i+1]=1
        for i,row in enumerate(matrix.reshape(85,17)):
            a=34+2*i
            g[a:a+2,204+i//17]=1
            for j in np.flatnonzero(row):
                s=int(row[j]<0)
                g[2*j+s,a]=g[2*j+1-s,a+1]=1
    else:
        n=210
        g=np.zeros((n,n),dtype=bool)
        rows=np.vstack([3*np.eye(17,dtype=int),matrix.reshape(85,17)])
        gram=rows@rows.T
        for i in range(102):
            g[2*i,2*i+1]=1
            g[2*i:2*i+2,204+i//17]=1
            for j in np.flatnonzero(abs(gram[:i,i])==3):
                s=int(gram[j,i]<0)
                g[2*j+s,2*i]=g[2*j+1-s,2*i+1]=1
    idx=np.tril_indices(n,-1)
    bits=(g|g.T)[idx]
    bits=np.pad(bits,(0,(-len(bits))%6)).reshape(-1,6)
    return bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])+(63+bits@np.array([32,16,8,4,2,1],dtype='B')).tobytes()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('labelg');p.add_argument('families',nargs='+',type=Path)
    args=p.parse_args()
    records=[s for path in args.families for s in path.read_text().splitlines()]
    matrices=[]
    for line in records:
        w=(np.frombuffer(''.join(line.split()).encode(),dtype='B')-48).astype(np.int16).reshape(5,17,17)
        assert np.isin(w,(0,1,2)).all()
        w[w==2]=-1
        for i,x in enumerate(w):
            assert np.array_equal(x@x.T,9*np.eye(17))
            for y in w[:i]: assert np.isin(x@y.T,(-3,0,3)).all()
        matrices.append(w)
    for marked,colors in [(True,'a^34b^170c^5'),(False,'a^204b^6')]:
        # Stream complete keys for equality, with nauty's fixed color partition.
        src=b''.join(graph(w,marked)+b'\n' for w in matrices)
        keys=subprocess.run([args.labelg,'-qt','-f'+colors],input=src,stdout=subprocess.PIPE,check=True).stdout.splitlines()
        assert len(keys)==len(matrices)
        print('marked' if marked else 'unmarked',len(keys),len(set(keys)),flush=True)

if __name__=='__main__':main()
