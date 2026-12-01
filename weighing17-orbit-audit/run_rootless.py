"""Replay the complete single-direction rootless enumeration in small batches."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('executor',type=Path)
    parser.add_argument('branches',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    lines=[line for index in range(1,2361)
           for line in (args.branches/f'{index:04d}.txt').read_text().splitlines()]
    assert len(lines)==5112
    with tempfile.TemporaryDirectory() as work:
        def run(index):
            out=Path(work)/f'families-{index}.txt'
            try:
                child=subprocess.run([args.executor.resolve(),out],input='\n'.join(lines[index::args.workers])+'\n',
                                     check=True,text=True,capture_output=True)
            except subprocess.CalledProcessError as error:
                raise RuntimeError(error.stderr) from error
            print(f'Worker {index} finished {len(child.stdout.splitlines())} branches',flush=True)
            return [list(map(int,line.split())) for line in child.stdout.splitlines()],out.read_text()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            results=list(pool.map(run,range(args.workers)))
        census=sorted(row for rows,_ in results for row in rows)
        assert len(census)==len(lines)
        (args.out/'rootless-native.log').write_text(''.join(' '.join(map(str,row))+'\n' for row in census))
        (args.out/'rootless-native-families.txt').write_text(''.join(families for _,families in results))


if __name__=='__main__':
    main()
