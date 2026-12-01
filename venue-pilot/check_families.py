"""Check explicit optimal families and count distinct support-intersection invariants."""

import gzip
from itertools import combinations
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
IDENTITY = np.eye(17, dtype=np.int64)


def read_family(text):
    rows = text.split()
    if len(rows) != 85 or any(len(row) != 17 or set(row) - set("012") for row in rows):
        raise ValueError("Expected five matrices encoded by 85 ternary rows")
    entries = np.array([[int(c) for c in row] for row in rows], dtype=np.int64)
    return np.where(entries == 2, -1, entries).reshape(5, 17, 17)


def row_signature(matrix):
    support = np.abs(matrix)
    intersections = support @ support.T
    return tuple(sorted(tuple(sorted(row.tolist())) for row in intersections))


def signatures(matrices):
    if not np.all(matrices @ matrices.transpose(0, 2, 1) == 9 * IDENTITY):
        raise ValueError("Invalid weighing matrix")
    bases = [3 * IDENTITY, *matrices]
    profiles = [[] for _ in bases]
    for i, j in combinations(range(6), 2):
        cross = bases[i] @ bases[j].T
        if not np.isin(cross, (-3, 0, 3)).all():
            raise ValueError("Invalid cross product")
        transition = cross // 3
        left, right = row_signature(transition), row_signature(transition.T)
        profiles[i].append((left, right))
        profiles[j].append((right, left))
    profiles = [tuple(sorted(profile)) for profile in profiles]
    # Byte packing is injective here: all nested dimensions are fixed, and
    # each intersection is an integer in [0, 17].
    vertices = [np.array(profile, dtype=np.uint8).tobytes() for profile in profiles]
    return (vertices[0], tuple(sorted(vertices[1:]))), tuple(sorted(vertices))


def support_pairs_of_size_two(matrices):
    pairs = np.triu_indices(17, 1)
    return sum(np.count_nonzero((np.abs(w) @ np.abs(w).T)[pairs] == 2) for w in matrices)


def main():
    with gzip.open(HERE / "five-family-witnesses.txt.gz", "rt", encoding="ascii") as f:
        families = [read_family(line) for line in f]
    signatures_by_family = [signatures(family) for family in families]
    marked = {value[0] for value in signatures_by_family}
    unmarked = {value[1] for value in signatures_by_family}
    if (len(families), len(marked), len(unmarked)) != (71, 71, 17):
        raise ValueError("Unexpected invariant counts")
    published = read_family((HERE.parent / "weighing17" / "table15.txt").read_text())
    signatures(published)
    other = read_family((HERE / "example-inequivalent-to-table15.txt").read_text())
    signatures(other)
    simple = support_pairs_of_size_two(published), support_pairs_of_size_two(other)
    if simple != (24, 30):
        raise ValueError("Unexpected support counts")
    print("Verified 71 families, 71 marked and 17 unmarked signatures.")
    print("Row-support intersection of size two: published 24, alternate 30.")


if __name__ == "__main__":
    main()
