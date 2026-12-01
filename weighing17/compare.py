"""Check the two complete traversals and emit a single sorted, human-readable census."""
import argparse
from collections import Counter
from pathlib import Path

def records(path, columns):
    rows = [list(map(int,line.split())) for line in path.read_text().splitlines()]
    assert all(len(r)==columns for r in rows)
    data = {(r[0],r[1]):r[2:] for r in rows}
    assert len(data)==len(rows)
    return data

def compare(first, second, branches, output):
    primary=records(first,7)
    audit=records(second,8)
    inputs=set()
    for i in range(1,2361):
        for line in (branches/f'{i:04d}.txt').read_text().splitlines():
            pair=tuple(map(int,line.split(maxsplit=2)[:2]))
            assert pair[0]==i and pair not in inputs
            inputs.add(pair)
    assert set(primary)==set(audit)==inputs and len(inputs)==5112
    header='anchor extension rows quartets mates edges triangles four_cliques five_cliques family_max'
    lines=[header]
    statistics=Counter();total=[0]*5
    for key in sorted(inputs):
        n,q,m,e,f=primary[key]
        n2,*cliques=audit[key]
        assert (n,m,e)==(n2,cliques[0],cliques[1]),key
        assert cliques[-1]==0,key
        assert f==1+max([0]+[i for i,v in enumerate(cliques,1) if v]),key
        total=[x+y for x,y in zip(total,cliques)]
        statistics[f]+=1
        lines.append(' '.join(map(str,(*key,n,q,*cliques,f))))
    assert max(statistics)==5 and primary[(33,1)][-1]==5
    output.write_text('\n'.join(lines)+'\n')
    print('Anchors with rootless extensions:',len({i for i,j in inputs}))
    print('Rootless branches:',len(inputs))
    print('Branch maxima (include anchor):',dict(sorted(statistics.items())))
    print('Across anchored branches, clique counts at sizes 1 through 5:',total)
    print('Maximum size in all rootless branches:',max(statistics))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name in ('primary','audit','branches','output'):p.add_argument(name,type=Path)
    args=p.parse_args();compare(args.primary,args.audit,args.branches,args.output)
