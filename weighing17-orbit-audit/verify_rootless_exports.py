"""Check exported five-families exactly and compare their anchored multisets."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import gzip
from itertools import combinations
from pathlib import Path
import re

import numpy as np

from audit_coverage import CATALOGUE_SHA, as_lines, gf3_reduce


def parse_words(words):
    assert all(len(word)==17 and set(word)<={'0','1','2'} for word in words)
    rows=np.array([list(map(int,word)) for word in words],dtype=np.int16)
    rows[rows==2]=-1
    return rows


def open_text(path):
    return gzip.open(path,'rt') if path.suffix=='.gz' else path.open()


def census(path,header):
    with open_text(path) as table:
        lines=table.read().splitlines()[int(header):]
    result={}
    for line in lines:
        row=tuple(map(int,line.split()))
        assert len(row)==10 and row[:2] not in result
        result[row[:2]]=row[2:]
    assert len(result)==5112
    return result


def family_key(matrices):
    frames=[tuple(sorted(map(tuple,as_lines(frame)))) for frame in matrices]
    return tuple(sorted(frames))


def verify_family(words,anchor,code):
    assert len(words)==85
    rows=parse_words(words)
    frames=rows.reshape(5,17,17)
    assert np.array_equal(frames[0],anchor)
    assert np.all(frames@frames.transpose(0,2,1)==9*np.eye(17,dtype=np.int16))
    for i,j in combinations(range(5),2):
        cross=abs(frames[i]@frames[j].T)
        assert np.all((cross==0)|(cross==3))
    rank=len(gf3_reduce(rows)[0])
    assert np.array_equal(gf3_reduce(np.vstack([code,rows]))[0],gf3_reduce(code)[0])
    return family_key(frames),rank


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('catalogue',type=Path)
    parser.add_argument('branches',type=Path)
    parser.add_argument('census',type=Path)
    parser.add_argument('positive_inputs',type=Path)
    parser.add_argument('exported_families',type=Path)
    parser.add_argument('--native-census',type=Path)
    parser.add_argument('--native-families',type=Path)
    args=parser.parse_args()
    raw=args.catalogue.read_bytes()
    assert sha256(raw).hexdigest()==CATALOGUE_SHA
    anchors=np.asarray(re.findall(rb'-?\d+',raw.split(b'|',1)[1]),dtype=np.int16).reshape(2360,17,17)
    reference=census(args.census,True)
    inputs={}
    for a in range(1,2361):
        for line in (args.branches/f'{a:04d}.txt').read_text().splitlines():
            words=line.split()
            identifier=tuple(map(int,words[:2]))
            assert identifier[0]==a and identifier not in inputs and len(words)==32
            inputs[identifier]=words
    assert inputs.keys()==reference.keys()
    estimated_positive={key for key,row in reference.items() if row[5]>0}
    assert len(estimated_positive)==190 and sum(row[5] for row in reference.values())==498
    seen_positive=set()
    exports=Counter()
    ranks=Counter()
    with open_text(args.exported_families) as families, open_text(args.positive_inputs) as source:
        for line in source:
            words=line.split()
            identity=tuple(map(int,words[:2]))
            assert identity in estimated_positive and identity not in seen_positive and inputs[identity]==words
            seen_positive.add(identity)
            anchor,code=parse_words(words[2:19]),parse_words(words[19:27])
            assert np.array_equal(anchor,anchors[identity[0]-1])
            for _ in range(reference[identity][5]):
                signature,rank=verify_family(next(families).split(),anchor,code)
                exports[(identity,signature)]+=1
                ranks[rank]+=1
        assert not families.read().strip()
    assert seen_positive==estimated_positive
    assert sum(exports.values())==498
    assert ranks == {8: 498}, ranks
    coordinate_fixed = {signature for _, signature in exports}
    assert len(exports) == 498, len(exports)
    assert len(coordinate_fixed) == 498, len(coordinate_fixed)
    print('Exact validation: 498 displayed families in all 190 census-positive branches.')
    print('Combined ternary row space ranks:',dict(ranks))
    print('Distinct branch-aware families:',len(exports),'coordinate-fixed families:',len(coordinate_fixed))
    if args.native_census is None:
        assert args.native_families is None
        return
    assert args.native_families is not None
    replay=census(args.native_census,False)
    # The quartet accounting can differ because the algorithms choose different short directions.
    assert replay.keys()==reference.keys()
    for identity,current in replay.items():
        recorded=reference[identity]
        assert current[:1]+current[2:]==recorded[:1]+recorded[2:],(identity,current,recorded)
    native=Counter()
    with open_text(args.native_families) as families:
        for line in families:
            a,b,*words=line.split()
            identity=int(a),int(b)
            branch=inputs[identity]
            anchor,code=parse_words(branch[2:19]),parse_words(branch[19:27])
            signature,_=verify_family(words,anchor,code)
            native[(identity,signature)]+=1
    assert native==exports
    print('Independent replay: all 5,112 branch censuses and all 498 anchored family occurrences agree exactly.')


if __name__=='__main__':
    main()
