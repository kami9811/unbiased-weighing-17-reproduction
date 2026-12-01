"""Audit catalogue extension and rooted four-triple coverage independently."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
import re

import numpy as np

N = 17
CATALOGUE_SHA = '329e1122931339edf05b1becc9e4633c31c939f62319ee1f3424444813a842a5'


def gf3_reduce(data):
    matrix = np.asarray(data,dtype=np.int16).copy() % 3
    pivots = []
    for column in range(matrix.shape[1]):
        index = len(pivots)
        pivot = next((i for i in range(index,len(matrix)) if matrix[i,column]),None)
        if pivot is None:
            continue
        matrix[[index,pivot]]=matrix[[pivot,index]]
        matrix[index]=matrix[index]*matrix[index,column]%3
        for row in range(index+1,len(matrix)):
            coefficient=matrix[row,column]
            if coefficient:
                matrix[row]=(matrix[row]-coefficient*matrix[index])%3
        pivots.append(column)
    for row in range(len(pivots)-1,-1,-1):
        column=pivots[row]
        top=matrix[:row,column].copy()
        matrix[:row]=(matrix[:row]-top[:,None]*matrix[row])%3
    return matrix[:len(pivots)],tuple(pivots)


def paired_quotient(base,pivots):
    free=[j for j in range(N) if j not in pivots]
    kernel=np.zeros((len(free),N),dtype=np.int16)
    for i,j in enumerate(free):
        kernel[i,j]=1
        kernel[i,list(pivots)]=-base[:,j]%3
    # Subtract known code rows to retain the complement with zero pivot coordinates.
    quotient=gf3_reduce((kernel-kernel[:,pivots]@base)%3)[0]
    assert len(quotient)==N-2*len(base)
    assert np.all(quotient @ base.T % 3 == 0)
    return quotient


@cache
def pivot_batches(dim):
    width=2*dim+1
    batches=[]
    for pivots in combinations(range(width),dim):
        positions=[(i,j) for i,pivot in enumerate(pivots)
                   for j in range(pivot+1,width) if j not in pivots]
        count=3**len(positions)
        assert count<=3**12
        candidates=np.zeros((count,dim,width),dtype=np.int16)
        candidates[:,range(dim),list(pivots)]=1
        indices=np.arange(count,dtype=np.int32)
        for place,(row,col) in enumerate(positions):
            candidates[:,row,col]=(indices//3**place)%3
        batches.append(candidates)
    return batches


def complete_extensions(anchor):
    base,pivots=gf3_reduce(anchor)
    dimension=8-len(base)
    quotient=paired_quotient(base,pivots)
    form=quotient@quotient.T%3
    extensions=[]
    for candidates in pivot_batches(dimension):
        gram=(candidates@form)@candidates.transpose(0,2,1)%3
        for rows in candidates[(gram==0).all(axis=(1,2))]:
            code=gf3_reduce(np.vstack((base, rows@quotient)))[0]
            assert len(code)==8 and np.all(code@code.T%3==0)
            extensions.append(code)
    assert len(extensions)==prod(3**j+1 for j in range(1,dimension+1))
    assert len({code.tobytes() for code in extensions})==len(extensions)
    return extensions


COEFF=np.array([c for c in product(range(3),repeat=8) if next((x for x in c if x),0)==1],dtype=np.int16)


def expand(code):
    words=COEFF@code%3
    words[words==2]=-1
    return words


def as_lines(paths):
    rows=np.asarray(paths,dtype=np.int16).copy()
    first=np.argmax(rows!=0,axis=1)
    return rows*rows[np.arange(len(rows)),first,None]


def rows_equal(left,right):
    return {tuple(row) for row in left}=={tuple(row) for row in right} and len(left)==len(right)


def compatible_root_triples(candidates, root):
    support=root!=0
    inner=candidates@root
    oriented=candidates[abs(inner)==3]*np.sign(inner[abs(inner)==3,None])
    assert np.all(oriented[:,support]==root[support])
    residual=oriented[:,~support]
    # In a triple, residuals have six nonzeros, sum to zero, and pairwise dot -3.
    keys={tuple(row):i for i,row in enumerate(residual)}
    dot=residual@residual.T
    pairs=np.argwhere(np.triu(dot==-3,k=1))
    triples=[]
    for i,j in pairs:
        target=tuple(-residual[i]-residual[j])
        k=keys.get(target,-1)
        if k>j:
            triples.append((int(i),int(j),k))
    if not triples:
        return []
    planes=np.asarray(triples)
    # The removed root coordinates supply +3 to all pair products.
    masks=(dot==0)
    return [int.from_bytes(np.packbits(masks[group].all(axis=0)[planes].all(axis=1),bitorder='little').tobytes(),'little')
            for group in planes]


def clique_orders(adj):
    seen=[0]*5
    def visit(bits,levels):
        seen[levels]+=1
        if levels==4:
            return
        while bits:
            low=bits&-bits
            bits^=low
            visit(bits&adj[low.bit_length()-1],levels+1)
    visit((1<<len(adj))-1,0)
    return seen


def encode(rows):
    return ' '.join(''.join(str(int(x)%3) for x in row) for row in rows)


def audit(args):
    raw=args.matrix.read_bytes()
    assert sha256(raw).hexdigest()==CATALOGUE_SHA
    matrices=np.asarray(re.findall(rb'-?\d+',raw.split(b'|',1)[1]),dtype=np.int16).reshape(2360,N,N)
    assert np.all(matrices@matrices.transpose(0,2,1)==9*np.eye(N,dtype=np.int16))
    assets={}
    compare_assets=args.rooted!=Path('-')
    for path in sorted(args.rooted.glob('*.npz')) if compare_assets else []:
        z=np.load(path)
        anchor=int(path.stem.split('-')[0])
        code=gf3_reduce(z['gen'])[0]
        identity=(anchor,code.tobytes())
        assert identity not in assets
        assets[identity]=(path,z)
    assert len(assets)==(41 if compare_assets else 0)
    found=set()
    kind=Counter()
    observed=[]
    rebuilt={}
    ordinal_differences=0
    root_differences=0
    for anchor,w in enumerate(matrices,1):
        extensions=complete_extensions(w)
        expected_rootless=set()
        seen_rootless_ids=set()
        for rawline in (args.rootless/f'{anchor:04d}.txt').read_text().splitlines():
            entries=rawline.split()
            assert int(entries[0])==anchor and len(entries)==32
            ordinal=int(entries[1])
            assert ordinal not in seen_rootless_ids
            seen_rootless_ids.add(ordinal)
            observed_w=np.array([list(map(int,z)) for z in entries[2:19]],dtype=np.int16)
            assert np.array_equal(observed_w,w%3)
            gen=np.array([list(map(int,z)) for z in entries[19:27]],dtype=np.int16)
            dual_lines=np.array([list(map(int,z)) for z in entries[27:32]],dtype=np.int16)
            dual_lines[dual_lines==2]=-1
            assert np.all(np.count_nonzero(dual_lines,axis=1)==4)
            assert np.all(dual_lines@gen.T%3==0) and len({tuple(z) for z in as_lines(dual_lines)})==5
            expected_rootless.add(gf3_reduce(gen)[0].tobytes())
        assert len(expected_rootless)==len(seen_rootless_ids)
        actual_rootless=set()
        for ordinal,code in enumerate(extensions,1):
            directions=expand(code)
            weight=np.count_nonzero(directions,axis=1)
            roots=directions[weight==3]
            if len(roots)==0:
                actual_rootless.add(code.tobytes())
                kind['rootless']+=1
                continue
            lines=directions[weight==9]
            dot=lines@w.T
            candidates=lines[((dot==0)|(abs(dot)==3)).all(axis=1)]
            identity=(anchor,code.tobytes())
            match=assets.get(identity)
            root=roots[0]
            if match:
                path,z=match
                assert np.array_equal(z['W'],w)
                assert abs(z['root']).sum()==3 and np.any(np.all(roots==as_lines([z['root']])[0],axis=1))
                ordinal_differences+=ordinal!=int(path.stem.split('-')[1])
                root_differences+=not np.array_equal(root,z['root'])
                assert rows_equal(as_lines(z['rows']),candidates)
                root=z['root'].astype(np.int16)
            cliques=clique_orders(compatible_root_triples(candidates,root))
            degree=max(i for i,n in enumerate(cliques) if n)
            kind[f'rooted{degree+1}']+=1
            if cliques[4]:
                if compare_assets:
                    assert match is not None, (anchor,cliques)
                label=path.stem if match else f'{anchor:04d}-{ordinal:04d}'
                found.add(identity)
                observed.append((label,len(roots),len(candidates),*cliques[1:]))
                rebuilt[label]=f'{label} {len(candidates)} {encode(w)} {encode([root])} {encode(candidates)}\n'
            else:
                assert match is None
        assert actual_rootless==expected_rootless,(anchor,len(actual_rootless),len(expected_rootless))
        if anchor%100==0:
            print(f'{anchor}/2360 anchors: {dict(kind)}',flush=True)
    if compare_assets:
        assert found==set(assets)
    assert kind=={'rootless':5112,'rooted2':45,'rooted3':159,'rooted4':1518,'rooted5':41}
    args.out.write_text(''.join(' '.join(map(str,r))+'\n' for r in sorted(observed)))
    if args.export_native is not None:
        args.export_native.write_text(''.join(rebuilt[label] for label in sorted(rebuilt)))
    print('VERIFIED',dict(kind),flush=True)
    if compare_assets:
        print('Rooted source ordinal differences',ordinal_differences,'root choices differing from first projective word',root_differences,flush=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('matrix',type=Path)
    p.add_argument('rootless',type=Path)
    p.add_argument('rooted',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--export-native',type=Path)
    audit(p.parse_args())
