"""Check both exact orbit counts from a complete list, without a graph-isomorphism dependency."""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import numpy as np
from verify_orbits import parse, read_lines, certificate_key


def basis_profiles(family):
    bases = [3 * np.eye(17, dtype=np.int16), *family]
    edges = [[] for _ in bases]
    for i, j in combinations(range(6), 2):
        transition = np.abs(bases[i] @ bases[j].T) // 3
        pair = []
        for support in (transition, transition.T):
            overlaps = support @ support.T
            pair.append(b"".join(sorted(bytes(sorted(row.tolist())) for row in overlaps)))
        edges[i].append(tuple(pair))
        edges[j].append(tuple(reversed(pair)))
    return [tuple(sorted(group)) for group in edges]


def coordinate_key(family):
    """Forget row order, row signs and frame order in the given coordinates."""
    frames = []
    for matrix in family:
        pivots = np.argmax(matrix != 0, axis=1)
        normalized = matrix * matrix[np.arange(len(matrix)), pivots, None]
        frames.append(tuple(sorted(map(tuple, normalized.tolist()))))
    return tuple(sorted(frames))


def main():
    d = Path(__file__).resolve().parent
    families = read_lines(d/'families.txt.gz')
    labels = [read_lines(d/(kind+'.labels.gz')) for kind in ('marked','unmarked')]
    assert len(families)==len(labels[0])==len(labels[1])==498
    partitions = [{}, {}]
    marks_by_class = defaultdict(set)
    published = parse(" ".join((d.parent / "weighing17" / "table15.txt").read_text().split()))
    published_rows = coordinate_key(published)
    published_matches = set()
    for i, line in enumerate(families):
        family = parse(line)
        profiles = basis_profiles(family)
        invariants = [(profiles[0],tuple(sorted(profiles[1:]))),tuple(sorted(profiles))]
        marked, unmarked = invariants
        marks_by_class[unmarked].add(marked)
        if coordinate_key(family) == published_rows:
            published_matches.add(unmarked)
        for mode in range(2):
            key = certificate_key(family, list(map(int,labels[mode][i].split())), mode==0)
            previous = partitions[mode].setdefault(invariants[mode],key)
            if previous != key:
                raise ValueError("Witness fails to identify equal-invariant families")
    assert tuple(map(len,partitions)) == (71,17)
    split_sizes = Counter(len(marks) for marks in marks_by_class.values())
    assert split_sizes == {3: 1, 4: 14, 6: 2}
    assert len(published_matches) == 1
    assert len(marks_by_class[published_matches.pop()]) == 6
    print("Marked classes per unmarked class (size, frequency):", sorted(split_sizes.items()))
    print("The published Table 15 family belongs to a class with six inequivalent markings.")
    print("Verified 498 input families, 71 marked classes, 17 unmarked classes.")
    print("Full oriented integer Gram and basis partition checked for every merger.")


if __name__=='__main__':
    main()
