"""Rebuild the rooted branches, complete the triples, export the rootless families, and label both graphs."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

here=Path(__file__).resolve().parent
stock=here.parent/'weighing17'
sys.path.insert(0,str(stock))
from ternary import matrices, rref, dual, words
from audit_extensions import standard_spaces
from short_triples import triples, maximum_clique
from rooted import mask, cliques

def branches(w):
    base,piv=rref(w)
    k=dual(base)
    quotient=rref((k-k[:,piv]@base)%3)[0]
    h=quotient@quotient.T%3
    for patterns in standard_spaces(8-len(base)):
        iso=(((patterns@h%3)@patterns.transpose(0,2,1))%3==0).all(axis=(1,2))
        for m in patterns[iso]:
            g=rref(np.vstack([base,m@quotient%3]))[0]
            yield words(g)

def run(args):
    compiler=os.environ.get('CXX','c++')
    with TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        for prog in ['complete','export']:
            subprocess.run([compiler,'-std=c++20','-O3',str(here/(prog+'.cpp')),'-o',str(tmp/prog)],check=True)
        index=tmp/'branches'
        if args.branches: index=args.branches
        else: subprocess.run([sys.executable,'-B',stock/'ternary.py',args.matrices,index],check=True)
        selected={}
        for line in (stock/'census.txt').read_text().splitlines()[1:]:
            i,j,_,_,_,_,_,f,_,_=map(int,line.split())
            if f:selected[i,j]=f
        rootless=tmp/'rootless.txt'
        with rootless.open('wb') as out:
            for (i,j),expected in selected.items():
                line=(index/f'{i:04d}.txt').read_text().splitlines()[j-1]
                assert list(map(int,line.split()[:2]))==[i,j]
                result=subprocess.run([tmp/'export'],input=(line+'\n').encode(),stdout=subprocess.PIPE,check=True)
                assert len(result.stdout.splitlines())==expected
                out.write(result.stdout)
        n=nr=nq=ng=nf=0
        rooted=tmp/'rooted.txt'
        with rooted.open('wb') as out:
            for w in matrices(args.matrices):
                for lines in branches(w):
                    n+=1
                    weight=np.count_nonzero(lines,axis=1)
                    roots=lines[weight==3]
                    if not len(roots):continue
                    nr+=1
                    a=roots[0]
                    v=lines[weight==9]
                    v=v[np.isin(v@w.T,(-3,0,3)).all(axis=1)]
                    o,t=triples(v,a);ok=o@o.T==3
                    adj=[mask(ok[s].all(axis=0)[t].all(axis=1)) for s in t]
                    assert maximum_clique(adj)<=4
                    quads=list(cliques(adj,(1<<len(adj))-1,4))
                    if not quads:continue
                    ng+=1;nq+=len(quads)
                    base=v[v@a==0]
                    inp=tmp/'in.txt'
                    with inp.open('w') as f:
                        print(len(base),len(o),len(t),len(quads),file=f)
                        for x in [w,base,o,t,np.array(quads)]:np.savetxt(f,x,fmt='%d')
                    with inp.open('rb') as f:
                        proc=subprocess.run([tmp/'complete'],stdin=f,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
                    tested,found=map(int,proc.stderr.split())
                    assert tested==len(quads) and found==len(proc.stdout.splitlines())
                    nf+=found;out.write(proc.stdout)
        print('extensions, rooted, residual branches, quadruples, completions:',n,nr,ng,nq,nf,flush=True)
        assert (n,nr,ng,nq,nf)==(6875,1763,41,5056,0)
        proc=subprocess.run([sys.executable,'-B',here/'canonical.py',args.labelg,rootless,rooted],stdout=subprocess.PIPE,check=True,text=True)
        print(proc.stdout,end='')
        assert proc.stdout.splitlines()==['marked 498 71','unmarked 498 17']

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('matrices',type=Path);p.add_argument('labelg')
    p.add_argument('--branches',type=Path,help='use an existing ternary.py branch directory')
    run(p.parse_args())
