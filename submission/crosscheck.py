"""Read just the moment table from the fixed source. Independent tests over Q."""

from fractions import Fraction as Q
from itertools import permutations, product, combinations
from pathlib import Path
import ast
import sys
import hashlib
from math import comb
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")
src = Path(sys.argv[1])
assert (
    hashlib.sha256(src.read_bytes()).hexdigest()
    == "a07fbab71ad964475949f6acb8fe11bcad2ef31ea8e217a01866958390d54455"
)
tree = ast.parse(src.read_text())
symbols = s.symbols("A c C U V L D W")


def make(node):
    if isinstance(node, ast.Name):
        return dict(zip("AcCUVLDW", symbols))[node.id]
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return s.Integer(node.value)
    if isinstance(node, ast.BinOp):
        a, b = make(node.left), make(node.right)
        return {
            ast.Add: lambda: a + b,
            ast.Mult: lambda: a * b,
            ast.Sub: lambda: a - b,
            ast.Pow: lambda: a**b,
        }[type(node.op)]()
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -make(node.operand)
    raise ValueError


raw = next(
    n.value
    for n in tree.body
    if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "M"
)
table = {key.value: s.Poly(make(v), *symbols) for key, v in zip(raw.keys, raw.values)}
for n, P in table.items():
    assert all(
        sum(i * j for i, j in zip(a, (2, 2, 4, 3, 3, 4, 5, 3))) == n for a in P.monoms()
    )


def val(n, args):
    total = 0
    for powers, k in terms[n]:
        w = k
        for i, e in powers:
            w *= args[i] ** e
        total += w
    return total


terms = {
    n: [([(i, e) for i, e in enumerate(a) if e], int(k)) for a, k in P.terms()]
    for n, P in table.items()
}
axes = set()
for idx in permutations(range(3)):
    parity = (-1) ** sum(idx[j] > idx[k] for j, k in combinations(range(3), 2))
    for sign in product((-1, 1), repeat=3):
        if sign[0] * sign[1] * sign[2] == parity:
            axes.add(tuple(sign[i] * (1, 3, 6)[idx[i]] for i in range(3)))
assert len(axes) == 24
for count, cuts in enumerate(combinations(range(14), 5), 1):
    x, y, a, b, f = [3 * (i - j - 1) for i, j in zip(cuts, (-1, *cuts))]
    p = [x, y, -x - y]
    q = [a, b, f]
    c = sum(t * t for t in q) // 3
    z = [t * t - c for t in q]
    A = sum(t * t for t in p) // 6
    C = sum(t * t for t in z) // 6
    U = x * y * (-x - y)
    V, L, D = [
        sum(i**e * j**r for i, j in zip(p, z)) // 3 for e, r in [(1, 1), (2, 1), (1, 2)]
    ]
    W = a * b * f
    h = [
        sum(u * u * t for u, t in zip(v, p))
        + sum(v[i - 1] * v[i - 2] * q[i] for i in range(3))
        for v in axes
    ]
    for n in range(2, 10):
        assert sum(t**n for t in h) == val(n, [A, c, C, U, V, L, D, W])
assert count == comb(14, 5)
print(count, "unisolvent evaluation points, 8 center power sums")


def determinant(M):
    # 3 by 3
    a, b, c = M
    return sum(a[i] * (b[i - 2] * c[i - 1] - c[i - 2] * b[i - 1]) for i in range(3))


def at(A, c):
    k = Q(21087, 25327)
    d = (-788029 * A + 335820 * c) / Q(11307)

    def diff(n, C=0, U=0, V=0, W=0, t=1):
        def F(s):
            return val(n, (A, c, C, U + s * k, V + s, A * d + C * k, (s - V) * d, W))

        return (F(t) - F(-t)) / Q(2 * t)

    C = -diff(7) / (diff(7, 1) - diff(7))
    L = A * d + k * C

    def row(n):
        return [diff(n, C, **{ch: 1}) for ch in ("U", "V", "W")]

    r0, r1 = row(6), row(8)
    mat = [r0, r1, [d, -2 * A - k * d, 0]]

    def b(t):
        T = t * t
        return [
            d * T - C * L - A * (-(c**3) + 3 * c * C),
            L * L - k * d * T - A * (4 * A * C - T),
            diff(9, C, t=t),
        ]

    a, h = b(1), b(2)
    return [
        (C - d * d, determinant(mat)),
        (d, r0[0] * r1[2] - r1[0] * r0[2]),
        (a[0] * h[1] - h[0] * a[1], a[0] * h[2] - h[0] * a[2]),
    ]


def rem(x, prime):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, prime) % prime


ev = [at(1, i) for i in range(7)]
X = s.symbols("x")
for j, (m, n) in enumerate([(2, 2), (1, 1), (5, 4)]):
    rows = []
    for k, h in [(0, m), (1, n)]:
        poly = s.Poly(
            s.interpolate([(i, ev[i][j][k]) for i in range(h + 1)], X),
            X,
            domain=s.QQ,
        )
        assert all(poly.eval(i) == ev[i][j][k] for i in range(7))
        coeff = [poly.nth(i) for i in range(h + 1)]
        assert coeff[-1] == at(0, 1)[j][k]
        for off in range(m + n - h):
            rows.append([0] * off + coeff + [0] * (m + n - h - 1 - off))
    res = s.Matrix(rows).det()
    print(
        "degrees",
        m,
        n,
        "rational determinant nonzero",
        bool(res),
        "mod 1009,1013,10007:",
        *[rem(res, p) for p in (1009, 1013, 10007)],
    )
    assert res and rem(res, 10007)
    if j == 1:
        print("second determinant", res)
