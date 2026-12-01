"""Replay one C++ checker on disjoint batches; assemble a sorted per-branch census."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

def run(executable, source, output, audit, workers):
    files = [source/f'{i:04d}.txt' for i in range(1,2361)]
    lines=[line for file in files for line in file.read_text().splitlines()]
    expected=[tuple(map(int,line.split(maxsplit=2)[:2])) for line in lines]
    assert len(set(expected))==len(expected)
    executable=executable.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        def batch(i):
            args=[str(executable)]
            if not audit:
                args.append(str(Path(tmp)/f'witness-{i}.txt'))
            chunk=lines[i::workers]
            proc=subprocess.run(args,input='\n'.join(chunk)+'\n',text=True,
                                stdout=subprocess.PIPE,check=True)
            return [list(map(int,row.split())) for row in proc.stdout.splitlines()]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            records=sorted(row for part in pool.map(batch,range(workers)) for row in part)
        assert [tuple(r[:2]) for r in records]==sorted(expected)
        if not audit:
            witness=''.join(p.read_text() for p in sorted(Path(tmp).glob('witness-*.txt')))
            if witness:
                output.with_suffix('.witness').write_text(witness)
    output.write_text(''.join(' '.join(map(str,r))+'\n' for r in records))
    print(f'Finished {len(records)} branches; wrote {output}',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('executable',type=Path);p.add_argument('source',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--audit',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args();assert a.workers>=1
    run(a.executable,a.source,a.output,a.audit,a.workers)
