"""Exact checks of the examples in the chapter. Standard library only, rational arithmetic, except where Q(sqrt 3) is stated.

1. The 4-cycle with tanh J = 1/3: the correlation matrix by enumeration of spins, and its inverse.
2. The triangle and duality: Phi of the dual Ising model against the dual resistor network, both computed without the closed formulas.
3. The critical regular triangle over Q(sqrt 3): correlations 1/3, conductances 3/10.
4. The determinant for the 4-cycle in the random-cluster model, on a grid that proves the polynomial identity.
"""
from fractions import Fraction as Q
from itertools import product


def inverse(m):
    n = len(m)
    a = [list(r) + [Q(i == j) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        f = a[c][c]
        a[c] = [x / f for x in a[c]]
        for r in range(n):
            if r != c:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [r[n:] for r in a]


def ising(vertices, terminals, edges):
    """Correlations of the first `terminals` spins; edges are (u, v, b) with b = exp(2J)."""
    total, m = 0, [[0] * terminals for _ in range(terminals)]
    for s in product((1, -1), repeat=vertices):
        w = Q(1)
        for u, v, b in edges:
            if s[u] == s[v]:
                w = w * b
        total += w
        for i in range(terminals):
            for j in range(terminals):
                m[i][j] += w * s[i] * s[j]
    return [[x / total for x in r] for r in m]


def conductances(m):
    k = inverse(m)
    return [[Q(0) if i == j else -k[i][j] for j in range(len(k))] for i in range(len(k))]


def star_response(c):
    """Conductances between the three ends of a star with conductances c."""
    return [[Q(0) if i == j else c[i] * c[j] / sum(c) for j in range(3)] for i in range(3)]


m = ising(4, 4, [(i, (i + 1) % 4, Q(2)) for i in range(4)])
assert [41 * x for x in m[0]] == [41, 15, 9, 15]
assert [320 * x for x in inverse(m)[0]] == [410, -123, 0, -123]
print('1. 4-cycle: 41 M has the first row', *[41 * x for x in m[0]], '; 320 M^-1 has', *[320 * x for x in inverse(m)[0]])

for b in ([2, 2, 2], [2, 3, 5]):
    b = [Q(x) for x in b]
    ends = [(1, 2), (2, 0), (0, 1)]                      # edge i of the triangle joins the two terminals other than i
    a = conductances(ising(3, 3, [(u, v, x) for (u, v), x in zip(ends, b)]))
    dual_network = star_response([1 / a[u][v] for u, v in ends])
    dual_ising = conductances(ising(4, 3, [(i, 3, (x + 1) / (x - 1)) for i, x in enumerate(b)]))
    factors = {dual_ising[i][j] / dual_network[i][j] for i in range(3) for j in range(3) if i != j}
    assert len(factors) == 1
    print('2. triangle, exp(2J) =', *b, ': the two duals differ by the factor', *factors)


class S:
    """x + y sqrt(3)"""
    def __init__(self, x, y=0): self.x, self.y = Q(x), Q(y)
    def __add__(s, o): o = o if isinstance(o, S) else S(o); return S(s.x + o.x, s.y + o.y)
    __radd__ = __add__
    def __mul__(s, o): o = o if isinstance(o, S) else S(o); return S(s.x * o.x + 3 * s.y * o.y, s.x * o.y + s.y * o.x)
    __rmul__ = __mul__
    def __truediv__(s, o): n = o.x ** 2 - 3 * o.y ** 2; return s * S(o.x / n, -o.y / n)


c = ising(3, 3, [(0, 1, S(0, 1)), (1, 2, S(0, 1)), (2, 0, S(0, 1))])      # exp(2J) = cot(pi/6) = sqrt 3
assert all(x.y == 0 for r in c for x in r)
c = [[x.x for x in r] for r in c]
a = conductances(c)
print('3. critical regular triangle: correlation', c[0][1], ', conductance', a[0][1], ', sum of products', 3 * a[0][1] ** 2)
assert (c[0][1], a[0][1]) == (Q(1, 3), Q(3, 10))


def connection(q, t):
    """Weighted sums over the 16 edge sets of the 4-cycle, without the factor 1/Z."""
    total, m = 0, [[0] * 4 for _ in range(4)]
    for w in product((0, 1), repeat=4):
        r = list(range(4))
        for i in range(4):
            if w[i]:
                x, y = r[i], r[(i + 1) % 4]
                r = [y if z == x else z for z in r]
        weight = q ** len(set(r)) * t ** sum(w)
        total += weight
        for i in range(4):
            for j in range(4):
                m[i][j] += weight * (r[i] == r[j])
    return total, m


def det3(r):
    (a, b, c), (d, e, f), (g, h, i) = r
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


# Both sides are polynomials of degree at most 12 in q and in t, so 13 values of each variable prove the identity.
for q in range(1, 14):
    for t in range(1, 14):
        z, m = connection(q, t)
        assert det3([[m[i][j] for j in (0, 3, 2)] for i in (0, 1, 2)]) == q ** 6 * t ** 4 * (q - 2) * (q + 2 * t) ** 2
print('4. random-cluster model on the 4-cycle: Z^3 det C[1,2,3;1,4,3] = q^6 t^4 (q-2) (q+2t)^2')
