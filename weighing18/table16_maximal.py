"""Read 72 rows from Araya et al., arXiv:2501.15444 Table 16, in print order."""
import sys

def dot(x, y):
    return sum(a*b for a, b in zip(x, y))

data = sys.stdin.read().split()
assert __debug__ and all(set(s) <= set("012") for s in data)
rows = [[(int(c)+1)%3-1 for c in s] for s in data]
assert len(rows) == 72 and all(len(x) == 18 for x in rows)
for i, x in enumerate(rows):
    assert dot(x, x) == 9
    for j, y in enumerate(rows[:i]):
        assert abs(dot(x, y)) in ((0,) if i//18 == j//18 else (0, 3))

# Build the span by adjoining independent rows, without row reduction.
span = {(0,)*18}
for x in rows:
    if tuple(a%3 for a in x) not in span:
        span = {tuple((a+t*b)%3 for a,b in zip(y,x))
                for y in span for t in range(3)}
assert len(span) == 3**8
pool = []
for v in sorted(span):
    if v.count(0) == 9 and next(a for a in v if a) == 1:
        x = [a if a != 2 else -1 for a in v]
        if all(abs(dot(x,y)) in (0,3) for y in rows):
            pool.append(x)

adj = [sum(1<<j for j,y in enumerate(pool) if dot(x,y)==0) for x in pool]

def maximum(P):
    best = 0
    while bin(P).count("1") > best:
        v = P & -P
        P ^= v
        best = max(best, 1 + maximum(P & adj[v.bit_length()-1]))
    return best

result = (len(span), len(pool), sum(bin(a).count("1") for a in adj)//2,
          maximum((1<<len(pool))-1))
print(*result)
assert result == (6561, 150, 6056, 14)
