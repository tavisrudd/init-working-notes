"""Exact checks for the integrals of X' = off(X^2). Standard library only, fixed seed, about a second.

1  bracket: the canonical bracket of (q,p) with a singular Laplacian K goes to the cubic bracket on X, n = 4,5,6
2  first integrals: every field W_k annihilates E_n (n = 4,6), F_i (n = 5,7) and the pentad, with and without symmetry, and V_k has weight d
3  n = 5: F_i = -12 P^2 and |det[V,W]| = 2 |P|^3
4  rank of the fields and of the bracket on symmetric matrices, n = 3..9; the cycle, and the cycle with one more edge
5  n = 6: the relation between the twelve fields
6  n = 4: brackets of sums and differences of opposite entries, and the fields of the quadratic integrals
7  no symmetry, n = 5: the differentials of F_1,...,F_5 are independent
8  the eigenvalue e(q) in the variational equation, n = 6 (rational cosines), and its exponents for n = 5..40
9  n = 6: the alternating sum Q of the six pentads, the relation between the fields and the field of Q;
   the value -23 of the discriminant at the matrix in the remark on factor models, and its equality for all k

Parts 1, 4, 5, 6 and 8 use rational numbers. Parts 2, 3, 7 and 9 use integers modulo the prime 2^61-1 at random points: a nonzero
value or rank there proves the same over the rationals, and a zero is a test of an identity that the text proves.
At the matrix with discriminant -23 the entries are at most 2, so the pentads and their derivatives are far below the modulus and exact.
Replay: python3 -B check_integrals.py
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations
import random

random.seed(5)
P = 2**61 - 1


def pairs(n, sym=True):
    return [(i, j) for i in range(n) for j in range(n) if (i < j if sym else i != j)]


def rnd(n, sym=True, bound=9):
    X = [[0] * n for _ in range(n)]
    for i, j in pairs(n, sym):
        X[i][j] = random.choice([-1, 1]) * random.randint(1, bound)
        if sym:
            X[j][i] = X[i][j]
    return X


def V(X, k, pr):
    return [((i == k) + (j == k)) * X[i][j] for i, j in pr]


def W(X, k, pr):
    return [X[i][k] * X[k][j] for i, j in pr]


def rank(M, mod=None):
    M = [[x % mod if mod else Fr(x) for x in r] for r in M]
    r = 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = pow(M[r][c], -1, mod) if mod else 1 / M[r][c]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                f = M[i][c] * inv
                M[i] = [(x - f * y) % mod if mod else x - f * y for x, y in zip(M[i], M[r])]
        r += 1
        if r == len(M):
            break
    return r


def det(M, mod):
    M = [[x % mod for x in r] for r in M]
    d = 1
    for c in range(len(M)):
        p = next((i for i in range(c, len(M)) if M[i][c]), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p], d = M[p], M[c], -d
        d = d * M[c][c] % mod
        inv = pow(M[c][c], -1, mod)
        for i in range(c + 1, len(M)):
            f = M[i][c] * inv
            M[i] = [(x - f * y) % mod for x, y in zip(M[i], M[c])]
    return d % mod


def bracket(X):
    """Matrix of {x_a, x_b} = (1/2) sum_k (V_k(x_a) W_k(x_b) - W_k(x_a) V_k(x_b))."""
    n = len(X)
    pr = pairs(n)
    v, w = [V(X, k, pr) for k in range(n)], [W(X, k, pr) for k in range(n)]
    return [[Fr(sum(v[k][a] * w[k][b] - w[k][a] * v[k][b] for k in range(n)), 2) for b in range(len(pr))] for a in range(len(pr))]


def printed(X, a, b):
    """The bracket as displayed in the text."""
    common = set(a) & set(b)
    if len(common) == 2:
        return 0
    if len(common) == 1:
        i = common.pop()
        j, l = sum(a) - i, sum(b) - i
        return Fr(X[j][l] * (X[i][j]**2 - X[i][l]**2), 2)
    (i, j), (k, l) = a, b
    return Fr(X[i][j] * (X[k][i] * X[i][l] + X[k][j] * X[j][l]) - X[k][l] * (X[i][k] * X[k][j] + X[i][l] * X[l][j]), 2)


# 1
for n in (4, 5, 6):
    C, pr = rnd(n), pairs(n)
    v = [Fr(random.randint(1, 7), random.randint(1, 5)) for _ in range(n)]
    K = [[-C[i][j] if i != j else sum(C[i]) for j in range(n)] for i in range(n)]
    X = [[C[i][j] / (v[i] * v[j]) for j in range(n)] for i in range(n)]
    dq = [[K[i][m] * K[m][j] / (v[i] * v[j]) for i, j in pr] for m in range(n)]
    dp = [[-x / (2 * v[m]**2) for x in V(X, m, pr)] for m in range(n)]
    N = range(len(pr))
    canonical = [[sum(dq[m][a] * dp[m][b] - dp[m][a] * dq[m][b] for m in range(n)) for b in N] for a in N]
    assert canonical == bracket(X) == [[printed(X, a, b) for b in pr] for a in pr]
print('1 canonical bracket goes to the cubic bracket, n = 4, 5, 6')


# 2, 3, 7: dual numbers a + b eps modulo P are pairs; a determinant is expanded over subsets of columns
def dmul(x, y):
    return x[0] * y[0] % P, (x[0] * y[1] + x[1] * y[0]) % P


def dadd(x, y, s=1):
    return (x[0] + s * y[0]) % P, (x[1] + s * y[1]) % P


def minors(X):
    n, out = len(X), {}
    for U in range(1 << n):
        I = [i for i in range(n) if U >> i & 1]
        table = {0: (1, 0)}
        for i in I:
            new = {}
            for m, value in table.items():
                for c, j in enumerate(I):
                    if not m >> c & 1:
                        s = -1 if bin(m >> c).count('1') & 1 else 1
                        new[m | 1 << c] = dadd(new.get(m | 1 << c, (0, 0)), dmul(value, X[i][j]), s)
            table = new
        out[U] = table[(1 << len(I)) - 1]
    return out


def even(X):
    m, full, total = minors(X), (1 << len(X)) - 1, (0, 0)
    for U in m:
        total = dadd(total, dmul(m[U], m[full ^ U]), (-1)**bin(U).count('1'))
    return total


def odd(i):
    def f(X):
        m, e = minors(X), 1 << i
        full = (1 << len(X)) - 1 - e
        a = b = c = (0, 0)
        for U in range(1 << len(X)):
            if not U & e:
                s = (-1)**bin(U).count('1')
                T = full ^ U
                a = dadd(a, dmul(m[U], m[T]), s)
                b = dadd(b, dmul(m[U], m[T | e]), s)
                c = dadd(c, dmul(m[U | e], m[T | e]), s)
        return dadd(dmul(b, b), dmul(a, c), -1)
    return f


def pentad(X):
    total = (0, 0)
    for s in permutations(range(1, 5)):
        if s[0] < s[3]:
            c = (0,) + s
            term = ((-1)**sum(c[i] > c[j] for i, j in pairs(5)) % P, 0)
            for i in range(5):
                term = dmul(term, X[c[i]][c[(i + 1) % 5]])
            total = dadd(total, term)
    return total


def along(f, X, direction, pr, sym):
    Y = [[(x % P, 0) for x in r] for r in X]
    for (i, j), d in zip(pr, direction):
        Y[i][j] = (X[i][j] % P, d % P)
        if sym:
            Y[j][i] = Y[i][j]
    return f(Y)


for name, f, n, d in (('E', even, 4, 2), ('E', even, 6, 2), ('F', odd(0), 5, 4), ('F', odd(3), 7, 4), ('pentad', pentad, 5, 2)):
    for sym in (True, False) if name != 'pentad' else (True,):
        X, pr = rnd(n, sym, 10**6), pairs(n, sym)
        for k in range(n):
            value, change = along(f, X, W(X, k, pr), pr, sym)
            assert value and change == 0
            value, change = along(f, X, V(X, k, pr), pr, sym)
            assert change == d * value % P
print('2 W_k f = 0 and V_k f = d f for E_4, E_6, F_1 (n = 5), F_4 (n = 7) and the pentad; none is zero')

for _ in range(4):
    X, pr = rnd(5, bound=10**6), pairs(5)
    Y = [[(x % P, 0) for x in r] for r in X]
    p = pentad(Y)[0]
    assert all(odd(i)(Y)[0] == -12 * p * p % P for i in range(5))
    assert det([V(X, k, pr) for k in range(5)] + [W(X, k, pr) for k in range(5)], P) in (2 * p**3 % P, -2 * p**3 % P)
print('3 F_i = -12 P^2 and |det[V,W]| = 2 |P|^3 at 4 points')

# 4
table = []
for n in range(3, 10):
    X, pr = rnd(n), pairs(n)
    table.append((n, rank([V(X, k, pr) for k in range(n)] + [W(X, k, pr) for k in range(n)]), rank(bracket(X))))
print('4 (n, rank of the fields, rank of the bracket):', *table)
assert [r for _, _, r in table] == [2, 4, 10, 10, 14, 16, 18]
for n in (5, 7, 8, 9, 10, 11, 12):
    X = [[int((i - j) % n in (1, n - 1)) for j in range(n)] for i in range(n)]
    if n % 2 == 0:
        X[0][4] = X[4][0] = 1
    pr = pairs(n)
    assert rank([V(X, k, pr) for k in range(n)] + [W(X, k, pr) for k in range(n)]) == 2 * n
X = [[0, 2, 0, 1], [2, 0, 1, 0], [0, 1, 0, 1], [1, 0, 1, 0]]
assert rank(bracket(X)) == 4
print('4 the points named in the text have full rank')

# 5
L = [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [1, 2, 3], [1, 4, 9]]
pr = pairs(6)
assert rank([[(i == r) * L[j][c] + (j == r) * L[i][c] for i, j in pr] for r in range(6) for c in range(3)]) == 15
L = rnd(6)
L = [r[:3] for r in L]
rows = [[L[k][a] * L[k][b] for k in range(6)] for a, b in ((0, 1), (0, 2), (1, 2))]
rows += [[L[k][0]**2 - L[k][a]**2 for k in range(6)] for a in (1, 2)]
xi = [(-1)**k * det([[r[c] for c in range(6) if c != k] for r in rows], P) for k in range(6)]
c = sum(xi[k] * L[k][0]**2 for k in range(6))
Y = [[sum(a * b for a, b in zip(r, s)) for s in L] for r in L]
X = [[0 if i == j else Y[i][j] for j in range(6)] for i in range(6)]
assert any(x % P for x in xi)
for i, j in pr:
    assert (sum(xi[k] * X[i][k] * X[k][j] for k in range(6)) - (c - Y[i][i] * xi[i] - Y[j][j] * xi[j]) * X[i][j]) % P == 0
print('5 n = 6: image of dimension 15, relation between the fields')

# 6
pr = pairs(4)
position = {e: i for i, e in enumerate(pr)}
plus, minus = [[0] * 6 for _ in range(3)], [[0] * 6 for _ in range(3)]
for a, (e, f) in enumerate((((0, 1), (2, 3)), ((0, 2), (1, 3)), ((1, 2), (0, 3)))):
    plus[a][position[e]] = plus[a][position[f]] = minus[a][position[e]] = 1
    minus[a][position[f]] = -1
dot = lambda x, y: sum(a * b for a, b in zip(x, y))
for _ in range(5):
    X = rnd(4)
    x, B = [X[i][j] for i, j in pr], bracket(X)
    pb = lambda f, g: dot(f, [dot(r, g) for r in B])
    sigma, delta = [dot(f, x) for f in plus], [dot(f, x) for f in minus]
    u, w = [a * a for a in sigma], [a * a for a in delta]
    s = [Fr(a + b, 2) for a, b in zip(u, w)]
    flow = [dot([X[i][k] for k in range(4)], X[j]) for i, j in pr]
    for a, b, c in permutations(range(3)):
        assert dot(plus[a], flow) == sigma[b] * sigma[c] and dot(minus[a], flow) == delta[b] * delta[c]
        assert pb(plus[a], plus[b]) == sigma[c] * (s[a] - s[b]) / 2 and pb(minus[a], minus[b]) == delta[c] * (s[a] - s[b]) / 2
        assert pb(plus[a], minus[a]) == Fr(delta[b] * delta[c] * sigma[a] - sigma[b] * sigma[c] * delta[a], 2)
        assert pb(plus[a], minus[b]) == Fr(delta[a] * delta[c] * sigma[a] - sigma[b] * sigma[c] * delta[b], 2)
    al, be = [random.randint(-9, 9) for _ in range(2)], [random.randint(-9, 9) for _ in range(2)]
    al, be = al + [-sum(al)], be + [-sum(be)]
    gradient = [sum(2 * al[a] * sigma[a] * plus[a][i] + 2 * be[a] * delta[a] * minus[a][i] for a in range(3)) for i in range(6)]
    for a, b, c in permutations(range(3)):
        assert pb(plus[a], gradient) == -(dot(al, s) + dot(be, w)) * sigma[b] * sigma[c]
        assert pb(minus[a], gradient) == -(dot(al, u) + dot(be, s)) * delta[b] * delta[c]
print('6 n = 4: two tops, their brackets, the fields of the quadratic integrals')

# 7
X, pr = rnd(5, False, 10**6), pairs(5, False)
unit = [[int(a == b) for b in range(20)] for a in range(20)]
rows = [[along(odd(i), X, e, pr, False)[1] for e in unit] for i in range(5)]
assert rank(rows, P) == 5
print('7 no symmetry, n = 5: the differentials of F_1,...,F_5 have rank 5')

# 8
cosine = [Fr(1), Fr(1, 2), Fr(-1, 2), Fr(-1), Fr(-1, 2), Fr(1, 2)]
n = 6
for q in (Fr(2), Fr(1, 3), Fr(-7, 5)):
    K = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            f = Fr(2, n) * cosine[(i - j) % n]
            K[i][j] = (int(i == j) - Fr(1, n) - f) / q + f / (q + 1)
    zeta = [cosine[2 * j % n] for j in range(n)]
    e = Fr(2, n) / q**2 - Fr(2, n) / (q * (q + 1)) + Fr(1, n) / (q + 1)**2
    for i in range(n):
        assert sum(K[i][j]**2 * (zeta[i] - zeta[j]) for j in range(n)) == e * zeta[i]
for n in range(5, 41):
    residues = ((Fr(2 * (n - 3), n), Fr(2, n), n * n + 4 * n + 36), (Fr(4, n), Fr(1, n), n * n + 16),
                (2 - Fr(2 * (n - 1), n), Fr(1, n), (n + 2)**2))
    for c, e, square in residues:
        assert (1 - c)**2 + 8 * e == Fr(square, n * n)
print('8 the eigenvalue at n = 6 and the three differences of exponents, n = 5..40')

# 9
pr = pairs(6)


def signed(k):
    keep = [i for i in range(6) if i != k]
    return lambda X: tuple((-1)**(k + 1) * a % P for a in pentad([[X[i][j] for j in keep] for i in keep]))


def six(X):
    """The signed pentads, the derivatives theta_k, and the six expressions for the discriminant, modulo P."""
    p = [along(signed(k), X, [0] * 15, pr, True)[0] for k in range(6)]
    theta = [along(signed(k), X, W(X, k, pr), pr, True)[1] for k in range(6)]
    disc = [(theta[k]**2 + 4 * p[k] * sum(X[k][j]**2 * p[j] for j in range(6) if j != k)) % P for k in range(6)]
    return p, theta, disc


for _ in range(4):
    X = rnd(6, bound=10**6)
    p, theta, disc = six(X)
    Q = sum(p) % P
    v, w = [V(X, k, pr) for k in range(6)], [W(X, k, pr) for k in range(6)]
    assert Q and sum(theta) % P == 0 and len(set(disc)) == 1
    assert all(sum(2 * p[k] * w[k][a] + theta[k] * v[k][a] for k in range(6)) % P == 0 for a in range(15))
    gradient = [sum(along(signed(k), X, [int(a == b) for b in range(15)], pr, True)[1] for k in range(6)) % P for a in range(15)]
    for a, (i, j) in enumerate(pr):
        twice = sum((v[k][a] * w[k][b] - w[k][a] * v[k][b]) * gradient[b] for k in range(6) for b in range(15))
        assert (twice + 2 * Q * sum(X[i][m] * X[m][j] for m in range(6))) % P == 0
X = [[0] * 6 for _ in range(6)]
for (i, j), x in zip(pr, (1, 0, 1, 0, 1, 2, 1, 2, 0, 1, 1, 2, 0, 2, 1)):
    X[i][j] = X[j][i] = x
p, theta, disc = six(X)
centre = lambda a: a - P if a > P // 2 else a
p, theta = [centre(a) for a in p], [centre(a) for a in theta]
assert all(theta[k]**2 + 4 * p[k] * sum(X[k][j]**2 * p[j] for j in range(6) if j != k) == -23 for k in range(6))
print('9 n = 6: Q is a first integral with the field -Q times the flow; signed pentads', p, 'and discriminant -23 at the matrix in the text')
print('all checks passed')
