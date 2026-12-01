"""Partition five-frame witnesses by exact colored Gram comparison.

Nauty proposes the ordering. Each merger is verified using the full
oriented Gram and basis partition, and needs no isomorphism oracle.
"""
import argparse
from collections import Counter
import gzip
from pathlib import Path
import subprocess

import numpy as np


def parse(line):
    rows = line.split()
    if len(rows) != 85 or any(len(r) != 17 or set(r) - set("012") for r in rows):
        raise ValueError("expected 85 signed ternary rows")
    a = np.frombuffer("".join(rows).encode("ascii"), np.uint8).astype(np.int16) - 48
    return np.where(a == 2, -1, a).reshape(5, 17, 17)


def certificate_key(family, labels, marked):
    if sorted(labels) != list(range(204)):
        raise ValueError("nonbijective labeling")
    order = np.asarray(labels)
    rows = np.vstack((3 * np.eye(17, dtype=np.int16), family.reshape(85, 17)))
    gram = rows @ rows.T
    blocks = np.arange(102) // 17
    in_block = blocks[:, None] == blocks
    assert np.array_equal(gram[in_block], (9 * np.eye(102, dtype=int))[in_block])
    assert np.isin(gram[~in_block], (-3, 0, 3)).all()
    line, sign = order // 2, 1 - 2 * (order % 2)
    gram = gram[line[:, None], line] * sign[:, None] * sign
    # The canonical ordering must preserve the partition into bases, and
    # the distinguished standard basis in the marked convention.
    groups = {0: 0} if marked else {}
    partition = bytes(groups.setdefault(int(b), len(groups)) for b in blocks[line])
    return partition + gram.astype(np.int8).tobytes()


def read_lines(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="ascii") as f:
            return f.read().splitlines()
    return path.read_text("ascii").splitlines()


def census(lines, program, mode):
    text = "\n".join(lines) + "\n"
    raw = subprocess.check_output([program, mode], input=text, text=True).splitlines()
    if len(raw) != len(lines):
        raise ValueError("missing output")
    groups = {}
    classes = []
    for row, lab in zip(lines, raw):
        key = certificate_key(parse(row), list(map(int, lab.split())), mode == "marked")
        classes.append(groups.setdefault(key, len(groups)))
    return classes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("canon", type=Path)
    ap.add_argument("families", nargs="+", type=Path)
    ap.add_argument("--save", type=Path)
    args = ap.parse_args()
    lines = [row for f in args.families for row in read_lines(f)]
    marked, unmarked = (census(lines, args.canon.resolve(), m) for m in ("marked", "unmarked"))
    membership = dict(zip(marked, unmarked))
    assert all(membership[m] == u for m, u in zip(marked, unmarked))
    for name, ids in (("marked", marked), ("unmarked", unmarked)):
        print(name, "types", len(set(ids)), "multiplicity histogram", sorted(Counter(Counter(ids).values()).items()))
    print("inputs", len(lines))
    if args.save:
        args.save.write_text("\n".join(f"{m} {u}" for m,u in zip(marked, unmarked)) + "\n")


if __name__ == "__main__":
    main()
