"""Prepare exact common-code extensions of a fixed W(17,9)."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import hashlib
import re
import numpy as np


def matrices(path):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == '329e1122931339edf05b1becc9e4633c31c939f62319ee1f3424444813a842a5'
    entries = re.findall(rb'-?\d+', data.split(b'|',1)[1])
    w = np.array(entries, dtype=np.int8).reshape(2360,17,17)
    assert np.all(w @ w.transpose(0,2,1) == 9*np.eye(17))
    return w


def catalogue_codes(path):
    raw = Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == 'c50768bfe68cc5203b81443668da70c19b158925cacd88b8b0eb77a126507445'
    data = raw.decode('ascii')
    rows = re.findall(r'\[ GF\(3\) \| ([^\]]+)\]', data)
    g = np.array([re.findall(r'\d+', row) for row in rows], np.int8).reshape(23,8,17)
    assert all(len(rref(basis)[0]) == 8 and not (basis @ basis.T % 3).any() for basis in g)
    return g


def rref(matrix):
    rows = matrix.copy() % 3
    pivots = []
    for j in range(rows.shape[1]):
        p = len(pivots)
        nz = np.flatnonzero(rows[p:,j])
        if not len(nz):
            continue
        rows[[p,p+nz[0]]] = rows[[p+nz[0],p]]
        rows[p] = rows[p]*rows[p,j] % 3
        coeff = rows[:,j].copy()
        coeff[p] = 0
        rows = (rows-coeff[:,None]*rows[p]) % 3
        pivots.append(j)
    return rows[:len(pivots)], pivots


def dual(basis):
    rows, pivots = rref(basis)
    free = [j for j in range(17) if j not in pivots]
    k = np.zeros((len(free),17), dtype=np.int8)
    k[:,free] = np.eye(len(free),dtype=np.int8)
    k[:,pivots] = -rows[:,free].T % 3
    return k


@lru_cache(maxsize=None)
def projective_coefficients(dim):
    lines = [c for c in product(range(3),repeat=dim) if next((x for x in c if x),0)==1]
    return np.array(lines,dtype=np.int8)


def words(basis):
    v = projective_coefficients(len(basis)) @ basis % 3
    return np.where(v==2,-1,v).astype(np.int8)


def rootless_extensions(w):
    g,p = rref(w)
    seen = set()
    def walk(g, p):
        key = g.tobytes()
        if key in seen:
            return
        seen.add(key)
        lines = words(g)
        if (np.count_nonzero(lines,axis=1)==3).any():
            return
        if len(g)==8:
            yield g
            return
        k = dual(g)
        complement = rref((k-k[:,p] @ g)%3)[0]
        assert len(complement)==17-2*len(g)
        for u in words(complement):
            if (u@u)%3 == 0:
                yield from walk(*rref(np.vstack([g,u])))
    yield from walk(g,p)


def encode(rows):
    return ' '.join(''.join(str(int(x)%3) for x in r) for r in rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('matrix_file')
    parser.add_argument('out',type=Path)
    parser.add_argument('--start',type=int,default=1)
    parser.add_argument('--end',type=int,default=2360)
    args=parser.parse_args()
    seeds=matrices(args.matrix_file)
    args.out.mkdir(exist_ok=True,parents=True)
    for index in range(args.start,args.end+1):
        w=seeds[index-1]
        rows=[]
        for g in rootless_extensions(w):
            d=words(dual(g))
            short=d[np.count_nonzero(d,axis=1)==4]
            assert len(short)==5
            rows.append(' '.join([str(index),str(len(rows)+1),encode(w),encode(g),encode(short)]))
        (args.out/f'{index:04d}.txt').write_text(''.join(line+'\n' for line in rows))
