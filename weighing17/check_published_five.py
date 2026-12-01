"""Check local extensions of the five matrices in Table 15 of arXiv:2501.15444.

Usage: python3 check_published_five.py
Signs are quotiented per candidate row, and row order per completion.
"""
from itertools import combinations, product
from pathlib import Path


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def candidate_rows(rows):
    # Every compatible row belongs to the simultaneous ternary nullspace.
    mat = [[x % 3 for x in row] for row in rows]
    pivots = []
    for j in range(17):
        p = len(pivots)
        t = next((i for i in range(p, len(mat)) if mat[i][j]), None)
        if t is None:
            continue
        mat[p], mat[t] = mat[t], mat[p]
        scale = mat[p][j]  # In F3, every nonzero element is its own inverse.
        mat[p] = [x*scale % 3 for x in mat[p]]
        for i, row in enumerate(mat):
            if i != p and row[j]:
                mat[i] = [(x - row[j]*y) % 3 for x, y in zip(row, mat[p])]
        pivots.append(j)
    free = [j for j in range(17) if j not in pivots]
    candidates = []
    for digits in product(range(3), repeat=len(free)):
        v = [0]*17
        for j, d in zip(free, digits):
            v[j] = d
        for i, j in enumerate(pivots):
            v[j] = -dot(mat[i], v) % 3
        if v.count(0) != 8 or next(x for x in v if x) != 1:
            continue
        v = tuple(-1 if x == 2 else x for x in v)
        if all(abs(dot(v, row)) in (0, 3) for row in rows):
            candidates.append(v)
    return candidates


def orthogonal_sets(candidates, target):
    neighbors = [{j for j, v in enumerate(candidates) if dot(u, v) == 0}
                 for u in candidates]
    def search(pool, chosen):
        if len(chosen) == target:
            yield tuple(candidates[i] for i in chosen)
            return
        # Each color class is independent: a clique uses at most one member.
        order, bounds = [], []
        k = 0
        while pool:
            group, rest = set(), []
            k += 1
            for u in pool:
                if group.isdisjoint(neighbors[u]):
                    group.add(u)
                    order.append(u)
                    bounds.append(k)
                else:
                    rest.append(u)
            pool = rest
        for i in range(len(order)-1, -1, -1):
            if len(chosen) + bounds[i] < target:
                break
            u = order[i]
            available = [v for v in order[:i] if v in neighbors[u]]
            yield from search(available, chosen + [u])
    yield from search(list(range(len(candidates))), [])


def canonical_rows(matrix):
    return {tuple(x * next(y for y in row if y) for x in row) for row in matrix}


if __name__ == "__main__":
    text = Path(__file__).with_name("table15.txt").read_text().strip()
    matrices = [[tuple((0, 1, -1)[int(c)] for c in line) for line in group.splitlines()]
                for group in text.split("\n\n")]
    assert len(matrices) == 5
    for m in matrices:
        assert len(m) == 17 and all(len(row) == 17 and dot(row, row) == 9 for row in m)
        assert all(dot(u, v) == 0 for u, v in combinations(m, 2))
    for m, n in combinations(matrices, 2):
        assert all(abs(dot(u, v)) in (0, 3) for u in m for v in n)
    rows = candidate_rows([r for m in matrices for r in m])
    assert next(orthogonal_sets(rows, 10), None) is not None
    assert next(orthogonal_sets(rows, 11), None) is None
    print(f"All five fixed: {len(rows)} sign-normalized rows; maximum orthogonal set 10.")
    for omit, removed in enumerate(matrices):
        rows = candidate_rows([r for i, m in enumerate(matrices) if i != omit for r in m])
        completions = list(orthogonal_sets(rows, 17))
        assert len(completions) == 1 and canonical_rows(completions[0]) == canonical_rows(removed)
        print(f"Omit #{omit+1}: {len(rows)} rows; sole completion equals removed matrix.")
