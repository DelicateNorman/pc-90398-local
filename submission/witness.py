"""Orbit and Taylor checks for all nine nonzero signature classes.
All matrices use doubled off-diagonal coordinates. Examples below have
integer entries in those coordinates; divide reference and directions by 16.
"""

from collections import Counter
from itertools import product, permutations, combinations
from fractions import Fraction as F
from math import prod

if not __debug__:
    raise RuntimeError("enable assertions")
perms = list(permutations(range(3)))
group = []
for idx in perms:
    det = (-1) ** sum(idx[i] > idx[j] for i, j in combinations(range(3), 2))
    for signs in product((1, -1), repeat=3):
        if det * prod(signs) == 1:
            group.append((idx, signs))
assert len(group) == 24


def act(P, g):
    idx, s = g
    return tuple(P[i] for i in idx) + tuple(
        P[3 + i] * s[j - 1] * s[j - 2] for j, i in enumerate(idx)
    )


def dot(P, a):
    return sum(a[i] * a[i] * P[i] + a[i - 1] * a[i - 2] * P[3 + i] for i in range(3))


def size(P):
    return sum(x * x for x in P[:3]) + F(sum(x * x for x in P[3:]), 2)


def type_of(P):
    return P[3:].count(0), max(
        Counter((P[i], P[3 + i] ** 2) for i in range(3)).values()
    )


def powers(P, A, B):
    # For each scan, group unnormalized slopes by equal baseline center.
    # At order k the group multiplies one and the same Lorentzian derivative.
    stabilizer = [g for g in group if act(P, g) == P]
    if any(act(A, g) == B for g in stabilizer):
        return None
    for k in range(1, 6):
        for axis in [(1, 1, 1), (1, 3, 6)]:
            sums = Counter()
            for g in group:
                t = dot(act(P, g), axis)
                sums[t] += dot(act(A, g), axis) ** k - dot(act(B, g), axis) ** k
            if any(sums.values()):
                return k
    raise ArithmeticError


Z = (0, 0, 0)
U = Z + Z
distinct = (1, 2, -3)
equal = (1, 1, -2)
split = (1, -1, 0) + Z
flip = Z + (1, 0, 0)
cases = [
    ((0, 1), distinct + (1, 2, 3), 1, distinct + Z, U),
    ((0, 2), equal + (1, -1, 2), 2, split, U),
    ((0, 3), Z + (1, -1, 1), 3, equal + Z, (-1, -1, 2) + Z),
    ((1, 1), distinct + (1, 2, 0), 1, distinct + Z, U),
    ((1, 2), equal + (1, -1, 0), 2, split, U),
    ((2, 1), distinct + (0, 0, 1), 2, flip, U),
    ((2, 2), equal + (0, 0, 1), 3, (1, -1, 0, 2, 0, 0), (1, -1, 0, 0, 2, 0)),
    ((3, 1), distinct + Z, 3, Z + (1, 1, 1), Z + (1, 1, -1)),
    ((3, 2), equal + Z, 4, Z + (5, 0, 0), Z + (3, 4, 0)),
]
for label, P, k, A, B in cases:
    assert size(P) < 256 and type_of(P) == label
    assert all(sum(x[:3]) == 0 for x in (P, A, B))
    assert powers(P, A, B) == k
    T = P if k == 1 else split if label[1] > 1 else flip
    assert powers(P, T, U) == min(k, 2)
    print("zeros, multiplicity", label, "pair", k, "fixed", min(k, 2))
assert powers(U, flip, U) == 2
P = equal + Z
assert powers(P, Z + (5, 0, 0), Z + (0, 5, 0)) is None
assert powers(P, Z + (5, 0, 0), Z + (3, 3, 0)) == 2
assert powers(P, Z + (5, 0, 0), Z + (3, 4, 1)) == 2
print("origin fixed test, equivalent directions and unequal length controls passed")

# Check cubic and double-cluster identities via exact arithmetic.
count = 0
for x, y, a, b, f in product(range(-2, 3), repeat=5):
    p = (x, y, -x - y)
    q = (a, b, f)
    c = F(sum(t * t for t in q), 3)
    z = [t * t - c for t in q]
    V = F(sum(i * j for i, j in zip(p, z)), 3)
    A = F(sum(i * i for i in p), 6)
    C = F(sum(i * i for i in z), 6)
    L = sum(i * i * j for i, j in zip(p, z)) / 3
    D = sum(i * j * j for i, j in zip(p, z)) / 3
    K = prod(q) ** 2 - c**3 + 3 * c * C
    assert prod(z) == K and (x - y) ** 2 == 12 * A - 3 * p[2] ** 2
    assert (x - y) * (a + b) * (a - b) == 6 * V - 3 * p[2] * z[2]
    if f:
        for r in [-1, 1]:
            assert (a + r * b) ** 2 == 3 * c - f * f + r * F(2 * prod(q), f)
    re, im = F(1), F(0)
    for u, v in zip(p, z):
        re, im = re * u - im * v, re * v + im * u
    assert (re, im) == (prod(p) - 3 * D, 3 * L - K)
    assert sum(u * u - v * v for u, v in zip(p, z)) == 6 * (A - C)
    assert sum(2 * u * v for u, v in zip(p, z)) == 6 * V
    count += 1
print(count, "rational coordinate checks")
