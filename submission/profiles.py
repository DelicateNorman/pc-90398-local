"""Direct line-profile test of the worst nonzero example: no orbit invariants."""

from fractions import Fraction as F
from itertools import product, permutations

if not __debug__:
    raise RuntimeError("Enable assertions")


def signature(axis, a, b):
    # Diagonal (1,1,-2)/8. q=(a h,b h,0). Keep all 48 signs and
    # permutations: the other half repeats the proper group via -I.
    scale = sum(i * i for i in axis)
    rows = []
    for x, y, z in permutations(axis):
        for i, j, k in product((-1, 1), repeat=3):
            rows.append(
                (
                    F(x * x + y * y - 2 * z * z, 8 * scale),
                    F(a * y * z * j * k + b * z * x * k * i, scale),
                )
            )
    assert len(rows) == 48
    return rows


def jet(rows, x):
    total = [F(0)] * 6
    for u, v in rows:
        y = x - u
        # Reciprocal of 1+(y-h v)^2, expanded by convolution.
        p = F(0)
        q = 1 / (1 + y * y)
        for n in range(6):
            total[n] += q
            p, q = q, (2 * y * v * q - v * v * p) / (1 + y * y)
    return [a / 48 for a in total]


def direct(rows, x, h):
    return sum(1 / (1 + (x - u - h * v) ** 2) for u, v in rows) / 48


for axis in [(1, 1, 1), (1, 3, 6)]:
    A = signature(axis, 5, 0)
    B = signature(axis, 3, 4)
    C = signature(axis, 3, 3)
    x = F(2, 7)
    JA = jet(A, x)
    JB = jet(B, x)
    assert JA[:4] == JB[:4] and JA[4] != JB[4] and JA[5] == JB[5]
    assert JA[2] != jet(C, x)[2]
    print(axis, "coefficient", float(JA[4] - JB[4]))
    old = F(1)
    for p in [3, 5, 7]:
        h = F(1, 10**p)
        ratio = (direct(A, x, h) - direct(B, x, h)) / h**4
        err = abs(1 - ratio / (JA[4] - JB[4]))
        assert err < old and err < 100 * h * h
        old = err
        print("h", h, "ratio", float(ratio), "relative error", float(err))
