"""Run the independent eight-frame exclusion and compare the entire report."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def main():
    assert __debug__
    here = Path(__file__).resolve().parent
    raw = subprocess.check_output([sys.executable, '-B', str(here / 'input.py'), sys.argv[1]])
    with tempfile.TemporaryDirectory() as temp:
        binary = Path(temp) / 'check'
        subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-Wall',
                        '-Wextra', str(here / 'eight.cpp'), '-o', str(binary)], check=True)
        data = subprocess.check_output([str(binary)], input=raw, cwd=here)
    print(data.decode('ascii'), end='')
    if data != (here / 'expected.txt').read_bytes():
        raise ValueError('unexpected finite counts')
    print('All 27 cases agree and exclude eight frames.')

if __name__ == '__main__':
    main()
