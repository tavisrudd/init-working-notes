"""Exact checks for the chapter on the balance flow X' = off(X^2). Fractions only, fixed seed.

1. simplex: the derivative of C = sum_{i<j} x_ij^2/(d_i d_j) is positive for the two networks of rem:simplex, n = 30 and n = 19.
   The remark rests on this evaluation. Nothing else in the chapter rests on a computation.
2. Rate of a circular minor as a sum of relay gains, for random symmetric X, orders 2 and 3 (lem:rate).
3. Present chords at positive times: Taylor coefficients of every missing difference to order 5, for random split products
   with 5 to 8 points, against the clusters of crossing chords (thm:blobs).
4. Resistances of random split products with 4 to 7 points: split weights >= 0, positive exactly on the filled clusters,
   and equal to difference/(tree sum) after relays (prop:relay-order-two, thm:resistance).
5. Star formula for the powers 2 to 8 and 4 to 7 points (eq:star-rate).
6. The split product on six points with a negative circular minor of order three (end of the section on minors), and the
   conserved quantities for four points: the sums and differences of opposite entries, on random X.
Command: python3 -B check_flow.py
"""
import itertools
import random
from fractions import Fraction as F

random.seed(20261224)


def rnd():
    return F(random.randint(1, 12), random.randint(1, 12))


def mul(A, B):
    r = range(len(A))
    return [[sum(A[i][k] * B[k][j] for k in r) for j in r] for i in r]


def off(A):
    r = range(len(A))
    return [[A[i][j] if i != j else F(0) for j in r] for i in r]


def det(A):
    A, d = [row[:] for row in A], F(1)
    for c in range(len(A)):
        p = next((r for r in range(c, len(A)) if A[r][c]), None)
        if p is None:
            return F(0)
        if p != c:
            A[c], A[p], d = A[p], A[c], -d
        d *= A[c][c]
        for r in range(c + 1, len(A)):
            f = A[r][c] / A[c][c]
            A[r] = [u - f * v for u, v in zip(A[r], A[c])]
    return d


def cosine_rate(sizes, weights):
    c = [p for p, s in enumerate(sizes) for _ in range(s)]
    r = range(len(c))
    X = [[F(weights[c[i]][c[j]]) if i != j else F(0) for j in r] for i in r]
    Y = off(mul(X, X))
    d, e = [sum(row) for row in X], [sum(row) for row in Y]
    return sum((2 * X[i][j] * Y[i][j] - X[i][j] ** 2 * (e[i] / d[i] + e[j] / d[j])) / (d[i] * d[j])
               for i in r for j in range(i))


for a, b, w, u, e, f in ((9, 20, F(50), F(6), F(3, 2), F(1, 10)),
                         (10, 8, F(1), F(19, 4), F(1, 10000), F(1083, 800000))):
    rate = cosine_rate((1, a, b), ((0, e, f), (e, w, 0), (f, 0, u)))
    assert rate > 0
    print(f'1. n={1 + a + b}: rate of C = {rate} = {float(rate):.4g} > 0')


def relay(X, m):
    """The matrix after the point m has become an interior vertex, on the other points."""
    d, rest = sum(X[m]), [i for i in range(len(X)) if i != m]
    return [[X[i][j] + X[i][m] * X[m][j] / d if i != j else F(0) for j in rest] for i in rest]


for _ in range(60):
    n = random.randint(5, 8)
    X = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            X[i][j] = X[j][i] = rnd()
    Y, k = off(mul(X, X)), random.randint(2, (n - 1) // 2)
    chosen = sorted(random.sample(range(n), 2 * k))
    P, Q = chosen[:k], chosen[k:][::-1]
    rate = sum(det([[(Y if c == e else X)[p][q] for e, q in enumerate(Q)] for p in P]) for c in range(k))
    gain = F(0)
    for m in set(range(n)) - set(chosen):
        Z, at = relay(X, m), lambda i: i - (i > m)
        gain += sum(X[m]) * (det([[Z[at(p)][at(q)] for q in Q] for p in P]) - det([[X[p][q] for q in Q] for p in P]))
    assert rate == gain
print('2. rate of a circular minor = sum of relay gains: 60 random matrices')


def chords(n):
    return [(a, b) for a in range(n) for b in range(a + 2, n) if b - a <= n - 2]


def crosses(s, t):
    (a, b), (c, d) = s, t
    return a < c < b < d or c < a < d < b


def filled(present, n):
    left, out = set(present), set()
    while left:
        stack, ends = [left.pop()], set()
        while stack:
            s = stack.pop()
            ends |= set(s)
            near = {t for t in left if crosses(s, t)}
            left -= near
            stack += near
        out |= {p for p in chords(n) if set(p) <= ends}
    return out


def split_product(n, present):
    c, w = [rnd() for _ in range(n)], {s: F(random.randint(1, 9), 10) for s in present}
    X = [[F(0)] * n for _ in range(n)]
    for i, j in itertools.permutations(range(n), 2):
        X[i][j] = c[i] * c[j]
        for (a, b), v in w.items():
            if (a < i <= b) != (a < j <= b):
                X[i][j] *= v
    return X


def corners(s, n):
    a, b = s
    return a, a + 1, b, (b + 1) % n


late = 0
for _ in range(80):
    n = random.randint(5, 8)
    present = {s for s in chords(n) if random.random() < random.choice([.15, .3])}
    series, r = [split_product(n, present)], range(n)
    for q in range(5):
        series.append([[sum(series[u][i][m] * series[q - u][m][j] for u in range(q + 1) for m in r) / (q + 1)
                        if i != j else F(0) for j in r] for i in r])
    after = filled(present, n)
    for s in chords(n):
        i, l, k, j = corners(s, n)
        coefficients = [sum(series[u][i][j] * series[q - u][l][k] - series[u][i][k] * series[q - u][l][j]
                            for u in range(q + 1)) for q in range(6)]
        first = next((q for q, x in enumerate(coefficients) if x), None)
        assert (first is not None) == (s in after) and (first == 0) == (s in present)
        assert first is None or coefficients[first] > 0
        late += first is not None and first > 1
assert late
print('3. present chords = filled clusters: 80 random split products; chords that appear after first order exist')


def difference(X, i, l, k, j):
    return X[i][j] * X[l][k] - X[i][k] * X[l][j]


for _ in range(80):
    n = random.randint(4, 7)
    present = {s for s in chords(n) if random.random() < .3}
    X, after = split_product(n, present), filled(present, n)
    for s in chords(n):
        keep, Z = list(range(n)), X
        four = corners(s, n)
        for m in set(range(n)) - set(four):
            Z = relay(Z, keep.index(m))
            keep.remove(m)
        i, l, k, j = (keep.index(p) for p in four)
        lap = [[sum(Z[p]) if p == q else -Z[p][q] for q in range(4)] for p in range(4)]
        minor = lambda drop: det([[lap[p][q] for q in range(4) if q not in drop] for p in range(4) if p not in drop])
        trees = minor((0,))
        R = lambda p, q: minor((p, q)) / trees
        rho = (R(i, k) + R(l, j) - R(i, j) - R(l, k)) / 2
        assert rho == difference(Z, i, l, k, j) / trees >= difference(X, *four) / trees >= 0
        assert (rho > 0) == (s in after)
print('4. split weights of resistances: 80 random split products')


def product(p, q, size):
    out = [F(0)] * size
    for a, x in enumerate(p[:size]):
        for b, y in enumerate(q[:size - a]):
            out[a + b] += x * y
    return out


for _ in range(40):
    n = random.randint(4, 7)
    c = [rnd() for _ in range(n)]
    a = [x * x for x in c]
    X = [[c[i] * c[j] if i != j else F(0) for j in range(n)] for i in range(n)]
    four = sorted(random.sample(range(n), 4))
    i, l, k, j = four
    e = [F(1)]
    for x in a:
        e = product(e + [F(0)], [F(1), x], len(e) + 1)
    e += [F(0)] * 8
    C = [F(1)] + [F(0)] * 7
    for t in range(1, 8):
        C[t] = sum((r - 1) * e[r] * C[t - r] for r in range(2, t + 1))
    for m in set(range(n)) - set(four):
        C = product(C, [F(1), a[m]], 8)
    Y = X
    for power in range(2, 9):
        Y = mul(Y, X)
        got = Y[i][j] * X[l][k] + X[i][j] * Y[l][k] - Y[i][k] * X[l][j] - X[i][k] * Y[l][j]
        assert got == (0 if power == 2 else c[i] * c[l] * c[k] * c[j] * (a[l] - a[i]) * (a[k] - a[j]) * C[power - 3])
        assert power == 2 or (C[power - 3] > 0) == ((n, power) != (4, 4))
print('5. star formula: 40 random stars, powers 2 to 8')

A, B = {1, 2, 3}, {3, 4, 5}
value = det([[F(1, 2) ** (((p in A) != (q in A)) + ((p in B) != (q in B))) for q in (1, 6, 5)] for p in (2, 3, 4)])
assert value == F(-9, 64)
for _ in range(40):
    X = [[F(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(i):
            X[i][j] = X[j][i] = rnd()
    Y = off(mul(X, X))
    for sign in (1, -1):
        triple = lambda Z: (Z[0][1] + sign * Z[2][3], Z[0][2] + sign * Z[1][3], Z[1][2] + sign * Z[0][3])
        (p, q, r), rate = triple(X), triple(Y)
        assert rate == (q * r, r * p, p * q)
print(f'6. minor on six points = {value}; four points: 40 random matrices')
