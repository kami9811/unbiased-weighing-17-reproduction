"""Export verified branch arrays for the independent native enumeration."""
from pathlib import Path
from sys import argv
import numpy as np

def encode(array):
    return ' '.join(''.join(str(int(x)%3) for x in row) for row in array)

with Path(argv[2]).open('w') as dest:
    for path in sorted(Path(argv[1]).glob('*.npz')):
        with np.load(path) as z:
            print(path.stem,len(z['rows']),encode(z['W']),encode([z['root']]),encode(z['rows']),file=dest)
