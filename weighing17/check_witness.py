"""Verify the published lower bound directly and identify its branch in the upper-bound census."""
import argparse
from itertools import combinations
from pathlib import Path
import numpy as np
from ternary import matrices, rref

def ternary_row(x):
    assert len(x)==17 and set(x)<=set('012')
    return [0 if c=='0' else (1 if c=='1' else -1) for c in x]


def verify_witness(matrix_file, branches):
    data=Path(__file__).with_name('table15.txt').read_text().split()
    ws=np.array([ternary_row(w) for w in data],dtype=np.int16).reshape(5,17,17)
    assert np.all(ws@ws.transpose(0,2,1)==9*np.eye(17))
    for a,b in combinations(ws,2):
        gram=a@b.T
        assert np.isin(gram,(-3,0,3)).all()
        assert np.all((gram//3)@(gram//3).T==9*np.eye(17))
    seeds=matrices(matrix_file)
    index=np.flatnonzero((seeds==ws[0]).all(axis=(1,2)))+1
    assert list(index)==[33]
    g=rref(ws.reshape(-1,17))[0]
    assert len(g)==8
    match=[]
    for s in (Path(branches)/'0033.txt').read_text().splitlines():
        fields=s.split()
        basis=np.array([ternary_row(x) for x in fields[19:27]])
        if np.array_equal(rref(basis)[0],g):
            match.append(int(fields[1]))
    assert match==[1]
    print('Table 15: five matrices of weight 9; all ten pair products pass. Catalogue matrix 33, rootless extension 1.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('matrices');p.add_argument('branches')
    args=p.parse_args();verify_witness(args.matrices,args.branches)
