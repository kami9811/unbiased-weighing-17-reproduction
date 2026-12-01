"""Verify rooted branch IDs, triple counts, and the pair exclusions."""

from argparse import ArgumentParser
from pathlib import Path


def read_table(path):
    result={}
    for line in path.read_text().splitlines():
        key,*fields=line.split()
        assert key not in result
        result[key]=tuple(map(int,fields))
    assert len(result)==41
    return result


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('coverage',type=Path)
    parser.add_argument('rooted_native',type=Path)
    parser.add_argument('rooted_families',type=Path)
    parser.add_argument('--require-pairs',action='store_true')
    args=parser.parse_args()
    coverage=read_table(args.coverage)
    native=read_table(args.rooted_native)
    assert coverage.keys()==native.keys()
    totals=[0]*6
    for identity,counts in native.items():
        assert len(counts)==(6 if args.require_pairs else 5)
        triples,quads,enough,individual,joint=counts[:5]
        assert triples==coverage[identity][2] and quads==coverage[identity][5]
        assert 0==joint<=individual<=enough<=quads
        if args.require_pairs:
            assert counts[5]==individual
        for i,c in enumerate(counts):
            totals[i]+=c
    assert totals[:5]==[1920,5056,5056,464,0]
    assert not args.rooted_families.read_text().strip()
    print('All 41 rooted branches: 5,056 quads, 464 individually completable, zero full families.')
    if args.require_pairs:
        assert totals[5]==464
        print('Every individually completable quad has an incompatible pair of full mate completions.')


if __name__=='__main__':
    main()
