"""Section 3.1: dimensions of the reflection-symmetric sectors at m = 4, q >= 4.

Spin basis: all set partitions of the m sites (at most q blocks).
FK basis:   non-crossing partitions only.
"""
from itertools import combinations


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]
        yield [[first]] + p


def canon(p):
    return tuple(sorted(tuple(sorted(b)) for b in p))


def crossing(p):
    blk = {x: i for i, bl in enumerate(p) for x in bl}
    return any(blk[a] == blk[c] != blk[b] == blk[d]
               for a, b, c, d in combinations(sorted(blk), 4))


def reflect(p, m):
    return canon([[m + 1 - x for x in bl] for bl in p])


m, q = 4, 4
parts = {canon(p) for p in set_partitions(list(range(1, m + 1))) if len(p) <= q}
for name, keep in [("spin basis", lambda p: True), ("FK basis", lambda p: not crossing(p))]:
    P = [p for p in parts if keep(p)]
    sym = sum(1 for p in P if reflect(p, m) == p)
    print(f"{name:10s}: {len(P)} partitions, {sym} reflection-symmetric, "
          f"symmetric sector dimension {(len(P) + sym) // 2}")
