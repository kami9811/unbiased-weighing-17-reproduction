"""Validate the external catalogue and emit the 27 relevant generator matrices."""
from hashlib import sha256
from pathlib import Path
from itertools import combinations, product
import re
import sys

def minimum_type(matrix):
    # A short dual line is a signed dependence among up to four columns.
    columns = list(zip(*matrix))
    for size in range(1, 5):
        for selected in combinations(columns, size):
            for tail in product((1, -1), repeat=size-1):
                signs = (1, *tail)
                if all(sum(a*b for a, b in zip(signs, row)) % 3 == 0
                       for row in zip(*selected)):
                    return size
    return 5

def main(path):
    assert __debug__
    raw = Path(path).read_bytes()
    assert sha256(raw).hexdigest() == 'db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412'
    lines = [tuple(map(int, re.findall(r'\d+', line.split('|')[1])))
             for line in raw.decode('ascii').splitlines() if '[ GF(3) |' in line]
    assert len(lines) == 160*8 and all(len(row)==18 for row in lines)
    counts = [0]*6
    for i in range(160):
        matrix = lines[8*i:8*i+8]
        dist = minimum_type(matrix)
        counts[dist] += 1
        if dist == 4:
            print(i+1, *(a for row in matrix for a in row))
    assert counts == [0,23,57,51,27,2]

if __name__ == '__main__':
    main(sys.argv[1])
