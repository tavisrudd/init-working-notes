"""Exact checks for the chapter on hidden blankets. Integers, fractions and arithmetic modulo 2; standard library only.

Checks 1, 2, 4, 5 and 6 support statements of the text; checks 3 and 7 test results that are proved there.
Run: python3 -B check_claims.py     (a few seconds; the output must equal check_claims.txt)
"""
import itertools
import random
from collections import defaultdict
from fractions import Fraction as Fr


# matrices are lists of rows, vectors are lists
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def mv(M, v): return [dot(r, v) for r in M]
def tr(M): return [list(c) for c in zip(*M)]
def mm(M, N): return [[dot(r, c) for c in zip(*N)] for r in M]
def add(M, N, s=1): return [[a + s * b for a, b in zip(r, t)] for r, t in zip(M, N)]
def diag(p): return [[p[i] if i == j else 0 for j in range(len(p))] for i in range(len(p))]
def cross(q): return [[0, -q[2], q[1]], [q[2], 0, -q[0]], [-q[1], q[0], 0]]


def det3(a, b, c):
    return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])


def reduce(M):
    """reduced row echelon form over the rationals and its pivot columns"""
    M = [[Fr(x) for x in r] for r in M]
    piv, r = [], 0
    for c in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank(M): return len(reduce(M)[1])


def nullspace(M):
    R, piv = reduce(M)
    out = []
    for f in range(len(M[0])):
        if f in piv:
            continue
        v = [Fr(0)] * len(M[0])
        v[f] = Fr(1)
        for row, c in zip(R, piv):
            v[c] = -row[f]
        out.append(v)
    return out


def upper_bound():
    """Example ex:bound-not-attained: n = 4, rank(A - A^T) = 2, and no three mutually separated coordinates."""
    p = [1, 2, 3, 4]
    x, y = [1, 1, 1, 1], [0, 1, -1, 2]
    K = [[x[i] * y[j] - y[i] * x[j] for j in range(4)] for i in range(4)]
    Q = [[Fr(2 * K[i][j], p[i] + p[j]) for j in range(4)] for i in range(4)]
    P = diag(p)
    QP, PQ = mm(Q, P), mm(P, Q)
    S = [[(a - b) / 2 for a, b in zip(r, t)] for r, t in zip(QP, PQ)]
    assert [[(a + b) / 2 for a, b in zip(r, t)] for r, t in zip(QP, PQ)] == K and Q == [[-a for a in r] for r in tr(Q)]
    A = [[-a - b for a, b in zip(r, t)] for r, t in zip(P, QP)]
    z1, z2 = [-2, 1, 1, 0], [1, -2, 0, 1]
    assert mv(K, z1) == [0] * 4 == mv(K, z2)
    y1 = [2 * b - a for a, b in zip(x, y)]
    assert dot(x, y1) == dot(x, z1) == dot(x, z2) == dot(y1, z1) == dot(y1, z2) == 0
    # projection to H = <z1, z2, l>, l = s x + t y1, is Pi + l l^T/|l|^2 with Pi the projection to the kernel of K
    g = [[dot(z1, z1), dot(z1, z2)], [dot(z1, z2), dot(z2, z2)]]
    d = g[0][0] * g[1][1] - g[0][1] ** 2
    Pi = [[Fr(g[1][1] * z1[i] * z1[j] - g[0][1] * (z1[i] * z2[j] + z2[i] * z1[j]) + g[0][0] * z2[i] * z2[j], d) for j in range(4)] for i in range(4)]

    def entry(l):   # |l|^2 times (z1^T P proj S z2 - z1^T S proj P z2)
        u, v, w, r = mv(P, z1), mv(S, z2), mv(S, z1), mv(P, z2)
        return dot(l, l) * (dot(u, mv(Pi, v)) - dot(w, mv(Pi, r))) + dot(u, l) * dot(l, v) - dot(w, l) * dot(l, r)
    f = lambda s, t: entry([s * a + t * b for a, b in zip(x, y1)])
    a, c = f(1, 0), f(0, 1)
    b = f(1, 1) - a - c
    scale = a / 2233
    print('1  rank(A - A^T) =', rank(add(A, tr(A), -1)), ' bound', 4 - rank(add(A, tr(A), -1)) // 2)
    print('1  commutator entry =', scale, '* (', a / scale, 's^2 +', b / scale, 's t +', c / scale, 't^2 ), discriminant negative:', b * b - 4 * a * c < 0)


# polynomials in nine variables, as dictionaries from exponent vectors to coefficients
class Poly(dict):
    def __add__(self, o):
        r = defaultdict(Fr, self)
        for e, c in lift(o).items():
            r[e] += c
        return Poly({e: c for e, c in r.items() if c})
    __radd__ = __add__
    def __neg__(self): return Poly({e: -c for e, c in self.items()})
    def __sub__(self, o): return self + (-lift(o))
    def __rsub__(self, o): return lift(o) - self
    def __mul__(self, o):
        r = defaultdict(Fr)
        for e, c in self.items():
            for f, d in lift(o).items():
                r[tuple(i + j for i, j in zip(e, f))] += c * d
        return Poly({e: c for e, c in r.items() if c})
    __rmul__ = __mul__


def lift(c): return c if isinstance(c, Poly) else Poly({(0,) * 9: Fr(c)} if c else {})
def var(i): return Poly({tuple(int(i == j) for j in range(9)): Fr(1)})


def cubic(p, th, b):
    """c(b), and the matrix S"""
    d = [p[1] - p[2], p[2] - p[0], p[0] - p[1]]
    s = [Fr(1, 2) * (t * e) for t, e in zip(th, d)]
    S = [[0, s[2], s[1]], [s[2], 0, s[0]], [s[1], s[0], 0]]
    v = [e * t for e, t in zip(d, s)]
    return dot(b, b) * dot(v, b) - det3(b, [x * y for x, y in zip(p, b)], mv(S, b)), S


def frames3():
    X = [var(i) for i in range(9)]
    p, th, b = X[:3], X[3:6], X[6:]
    c, S = cubic(p, th, b)
    x, y = [-b[1], b[0], lift(0)], [-b[2], lift(0), b[0]]
    P, Q = diag(p), cross(th)
    rows = [[dot(x, mv(M, x)), dot(x, mv(M, y)), dot(y, mv(M, y))] for M in (diag([1, 1, 1]), P, S)]
    assert not det3(*rows) - b[0] * b[0] * b[0] * c
    assert all(not a - 2 * e for r, t in zip(add(mm(Q, P), mm(P, Q), -1), S) for a, e in zip(r, t))
    al = [(p[1] + p[2]) * th[0], (p[2] + p[0]) * th[1], (p[0] + p[1]) * th[2]]
    assert all(not a - e for r, t in zip(add(mm(Q, P), mm(P, Q)), cross(al)) for a, e in zip(r, t))
    print('2  polynomial identities: restriction determinant = b1^3 c(b); S and the axis of 2K as stated')
    for p, th in (((1, 2, 3), (1, 1, 1)), ((1, 3, 4), (1, 1, 3)), ((2, 3, 4), (2, 2, 3))):
        a = [(p[1] + p[2]) * th[0], (p[2] + p[0]) * th[1], (p[0] + p[1]) * th[2]]
        e, f = [a[1], -a[0], 0], [a[2], 0, -a[0]]
        g = lambda s, t: cubic(p, th, [s * i + t * j for i, j in zip(e, f)])[0]
        A, D = g(1, 0), g(0, 1)
        m, k = g(1, 1) - A - D, g(1, -1) - A + D
        B, C = (m - k) / 2, (m + k) / 2
        disc = 18 * A * B * C * D - 4 * B ** 3 * D + B * B * C * C - 4 * A * C ** 3 - 27 * A * A * D * D
        print('2  P = diag%s, axis %s: discriminant %s, frames %d' % (p, th, 'positive' if disc > 0 else 'negative', 3 if disc > 0 else 1))


def example3():
    """Example ex:three."""
    P, Q = diag([2, 3, 4]), cross([2, 2, 3])
    A = [[-a - b for a, b in zip(r, t)] for r, t in zip(P, mm(Q, P))]
    T = [[2, 4, 1], [1, -1, 2], [3, -1, -2]]          # rows u, w, b
    G = mm(T, tr(T))
    M = mm(mm(T, A), tr(T))
    new = [[Fr(M[i][j], G[j][j]) for j in range(3)] for i in range(3)]
    print('3  A =', A, ' T T^t =', G, ' T P T^t =', mm(mm(T, P), tr(T)))
    print('3  drift in the new coordinates:', [[str(x) for x in r] for r in new])


def shapes():
    """The inequalities of prop:defect-bound below the harmonic mean."""
    found = defaultdict(list)
    tried = 0
    for n in range(3, 13):
        for q in range(1, n):
            for p in range(q, n - q):
                r = n - p - q
                delta = 2 * p * q - r * (p + q)
                if delta <= 0:
                    continue
                tried += 1
                a = max(a for a in range(p + 1) if a * (q + r) <= (p - a) * (q + r + a))
                b = max(b for b in range(q + 1) if b * (p + r) <= (q - b) * (p + r + b))
                if a * b >= delta:
                    found[n].append((p, q, r))
    print('4  shapes p >= q, r >= 1, p+q+r <= 12, below the harmonic mean:', tried, ' not excluded:', dict(found))


def times(f, i, j, sign, cap, mod2, k=1):
    """f * (z_i^k + sign z_j^k), exponents above cap dropped"""
    r = defaultdict(int)
    for e, c in f.items():
        for v, s in ((i, 1), (j, sign)):
            if e[v] + k <= cap:
                r[e[:v] + (e[v] + k,) + e[v + 1:]] += s * c
    return {e: 1 for e, c in r.items() if c % 2} if mod2 else {e: c for e, c in r.items() if c}


def expand(p, q, n, mod2):
    """prod(x_i -+ y_j)^4 prod_{i<i'}(x_i -+ x_i') prod_{j<j'}(y_j -+ y_j') with exponents at most n-1"""
    f = {(0,) * (p + q): 1}
    for block in (range(p), range(p, p + q)):
        for i, j in itertools.combinations(block, 2):
            f = times(f, i, j, 1 if mod2 else -1, n - 1, mod2)
    for i in range(p):
        for j in range(p, p + q):
            if mod2:
                f = times(f, i, j, 1, n - 1, True, 4)
            else:
                for _ in range(4):
                    f = times(f, i, j, -1, n - 1, False)
    return f


def counts():
    for p in (1, 2, 3):
        n = 3 * p
        top = tuple(n - 1 - i for i in range(p))
        print('5  N(%d,%d) =' % (p, p), abs(expand(p, p, n, False)[top + top]))


def classes():
    for p, q, r in ((3, 3, 4), (3, 4, 4), (4, 4, 5)):
        f = expand(p, q, p + q + r, True)
        print('6  shape', (p, q, r), 'monomials with all exponents at most n-1:', 'yes, for example' if f else 'none', max(f) if f else '')


def twelve():
    """The (7,2,3)-splitting of thm:failure written out for one integer system in 12 dimensions."""
    rng = random.Random(12)
    n = 12
    P = diag(list(range(1, n + 1)))
    Q = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            Q[i][j] = rng.randint(-5, 5)
            Q[j][i] = -Q[i][j]
    e = [1] + [0] * (n - 1)
    E = [e, mv(Q, e)]
    phi = E + [w for v in E for w in (mv(P, v), mv(Q, mv(P, v)), mv(P, mv(Q, v)))]
    I = nullspace(phi)
    B = nullspace(I + E)
    A = [[-a - b for a, b in zip(r, t)] for r, t in zip(P, mm(Q, P))]
    zero = all(dot(u, w) == dot(u, mv(P, w)) == dot(u, mv(A, w)) == dot(w, mv(A, u)) == 0 for u in I for w in E)
    print('7  n = 12: dimensions of I, E, B:', len(I), rank(E), len(B), ' all conditions hold:', zero)


for check in (upper_bound, frames3, example3, shapes, counts, classes, twelve):
    check()
print('all checks passed')
