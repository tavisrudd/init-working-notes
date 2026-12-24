"""Exact checks for the chapter on triangles, spheres and positive pencils (integers and fractions only, standard library).
1. triangle  : the worked example. Five Clifford matrices of size 8 and a vector v1 with g1 v1 = v1 and g5 g4 g3 g2 v1 = v1; the
               vectors v1, v2 = g3 v1, v3 = g5(1 - g2) v1 / sqrt 2 are orthonormal and give all entries of the pencil.
2. shift     : for the shift U1 and the clock U2 of C^3 and T = sum X_i^T (x) g_i the matrix K = T^2 - 2 satisfies K^2 = 3.
3. quaternion: N, R, S of the quaternionic witness: SR - RS = N i N^*, and the determinant of T(mu) equals the printed polynomial at
               7 x 7 integer points. Both sides have degree at most 6 in each variable, so this proves the identity.
4. real      : RS - SR = E21 - E12 for the real witness.
usage: python3 check_exact.py        (about a second)"""
from fractions import Fraction as F
from itertools import product


def mul(A, B):
    cols = list(zip(*B))
    return [[sum((x * y for x, y in zip(r, c)), 0 * r[0] * c[0]) for c in cols] for r in A]


def kron(A, B): return [[x * y for x in ra for y in rb] for ra in A for rb in B]
def add(A, B, s=1): return [[x + s * y for x, y in zip(p, q)] for p, q in zip(A, B)]
def scal(c, A): return [[c * x for x in r] for r in A]
def eye(n, one=1): return [[one if i == j else 0 * one for j in range(n)] for i in range(n)]


# ---------- 1. the right triangle
def triangle():
    I, X, Z = eye(2), [[0, 1], [1, 0]], [[1, 0], [0, -1]]
    J = mul(X, Z)
    strings = []
    for a, b, c in product((I, X, Z, J), repeat=3):
        M = kron(kron(a, b), c)
        if M != eye(8) and all(M[i][j] == M[j][i] for i in range(8) for j in range(8)):
            strings.append(M)

    def anti(A, B): return add(mul(A, B), mul(B, A)) == [[0] * 8 for _ in range(8)]

    def grow(found):
        if len(found) == 5:
            return found
        for M in strings:
            if all(anti(M, G) for G in found):
                r = grow(found + [M])
                if r:
                    return r
    g = grow([])
    g1, g2, g3, g4, g5 = g
    assert all(mul(G, G) == eye(8) for G in g)
    H = mul(mul(g5, g4), mul(g3, g2))
    if mul(g1, H) == scal(-1, eye(8)):          # five matrices of size 8: the product of all is a sign; choose it
        g5 = scal(-1, g5)
        H = scal(-1, H)
    assert mul(g1, H) == eye(8) and mul(H, H) == eye(8)
    P = add(eye(8), g1)                         # range: g1 v = v, and then H v = v
    v1 = next([r[c] for r in P] for c in range(8) if any(r[c] for r in P))
    ap = lambda M, v: [sum(x * y for x, y in zip(r, v)) for r in M]
    dot = lambda u, v: sum(x * y for x, y in zip(u, v))
    assert ap(g1, v1) == v1 and ap(H, v1) == v1
    v2 = ap(g3, v1)
    w3 = ap(g5, [x - y for x, y in zip(v1, ap(g2, v1))])        # sqrt 2 times v3
    n = dot(v1, v1)
    vs, sq = [v1, v2, w3], [1, 1, 2]                            # squares of the factors
    want = {(0, 0): [1, 1, 0, 0, 0, 0], (1, 1): [1, -1, 0, 0, 0, 0], (2, 2): [2, 0, 2, 0, 0, 0],
            (0, 1): [0, 0, 0, 1, 0, 0], (1, 2): [0, 0, 0, 0, 1, 0], (0, 2): [0, 0, 0, 0, 0, 1]}
    # entry (j,l) of A_i times the factors of v_j and v_l: 23 and 31 are 1/sqrt 2 times sqrt 2
    for (j, l), row in want.items():
        got = [dot(vs[j], ap(G, vs[l])) for G in (eye(8), g1, g2, g3, g4, g5)]
        assert got == [n * x for x in row], (j, l, got)
    assert sq[2] == 2
    print('triangle: v1, v2, v3 orthonormal, all entries of the pencil reproduced')


# ---------- 2. shift and clock. Ring Z[w,i], w^2 = -1-w, i^2 = -1; elements (a + b w) + i (c + d w)
class E:
    __slots__ = 'v'
    def __init__(s, *v): s.v = tuple(v)
    def __add__(s, o): return E(*[x + y for x, y in zip(s.v, o.v)])
    def __eq__(s, o): return s.v == o.v
    def __rmul__(s, c): return E(*[c * x for x in s.v])
    def __mul__(s, o):
        def m(p, q): return p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0] - p[1] * q[1]
        a, c, b, e = s.v[:2], s.v[2:], o.v[:2], o.v[2:]
        x, y, z, t = m(a, b), m(c, e), m(a, e), m(c, b)
        return E(x[0] - y[0], x[1] - y[1], z[0] + t[0], z[1] + t[1])
    def conj(s):
        a, b, c, d = s.v
        return E(a - b, -b, d - c, d)


def shift():
    o, one, w, i = E(0, 0, 0, 0), E(1, 0, 0, 0), E(0, 1, 0, 0), E(0, 0, 1, 0)
    neg = -1 * one
    X, Y, Z, I = [[o, one], [one, o]], [[o, -1 * i], [i, o]], [[one, o], [o, neg]], [[one, o], [o, one]]
    g = [kron(X, I), kron(Y, I), kron(Z, X), kron(Z, Y)]
    U1 = [[o, o, one], [one, o, o], [o, one, o]]
    U2 = [[one, o, o], [o, w, o], [o, o, w * w]]
    assert mul(U2, U1) == [[w * x for x in r] for r in mul(U1, U2)]
    T = None
    for a, U in enumerate((U1, U2)):
        for b, c in enumerate((one, i)):
            cU = [[c * x for x in r] for r in U]
            star = [[x.conj() for x in col] for col in zip(*cU)]
            X2 = [list(col) for col in zip(*add(cU, star))]          # twice X_i, transposed
            term = kron(X2, g[2 * a + b])
            T = term if T is None else add(T, term)
    n = len(T)
    K4 = add(mul(T, T), scal(-8, eye(n, one)))                        # 4K
    assert mul(K4, K4) == scal(48, eye(n, one))
    print(f'shift: size {n}, K^2 = 3, so |T|^2 <= 2 + sqrt 3')


# ---------- 3. quaternionic witness, as complex 6 x 6 matrices over the Gaussian rationals
class G:
    __slots__ = 'r', 'i'
    def __init__(s, r, i=0): s.r, s.i = F(r), F(i)
    def __add__(s, o): return G(s.r + o.r, s.i + o.i)
    def __sub__(s, o): return G(s.r - o.r, s.i - o.i)
    def __rmul__(s, c): return G(c * s.r, c * s.i)
    def __mul__(s, o): return G(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)
    def __truediv__(s, o):
        n = o.r * o.r + o.i * o.i
        return G((s.r * o.r + s.i * o.i) / n, (s.i * o.r - s.r * o.i) / n)
    def __eq__(s, o): return s.r == o.r and s.i == o.i
    def conj(s): return G(s.r, -s.i)


O, ONE, IM = G(0), G(1), G(0, 1)


def solve(A, B):
    """A^-1 B and det A by exact elimination."""
    n, d = len(A), ONE
    M = [list(a) + list(b) for a, b in zip(A, B)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != O), None)
        if p is None:
            return None, O
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = O - d
        q = M[c][c]
        d = d * q
        M[c] = [x / q for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != O:
                t = M[r][c]
                M[r] = [x - t * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M], d


def quaternion():
    q = {'0': [[O, O], [O, O]], '1': [[ONE, O], [O, ONE]], 'i': [[IM, O], [O, G(0, -1)]], 'j': [[O, ONE], [G(-1), O]]}
    q['k'] = mul(q['i'], q['j'])
    assert mul(q['j'], q['i']) == scal(-1, q['k'])

    def block(rows):
        return [[c * x for c, e in r for x in q[e][s]] for r in rows for s in (0, 1)]
    h, u, z = F(1, 2), F(1), F(0)
    N = block([[(u, '1'), (u, 'j'), (z, '0')], [(z, '0'), (u, '1'), (u, 'j')], [(u, 'j'), (z, '0'), (u, '1')]])
    R = block([[(-u, '1'), (z, '0'), (z, '0')], [(z, '0')] * 3, [(z, '0'), (z, '0'), (u, '1')]])
    S = block([[(z, '0'), (-u, 'k'), (-h, 'k')], [(u, 'k'), (z, '0'), (-u, 'k')], [(h, 'k'), (u, 'k'), (z, '0')]])
    D = block([[(u, 'i') if a == b else (z, '0') for b in range(3)] for a in range(3)])
    star = lambda A: [[x.conj() for x in c] for c in zip(*A)]
    assert S == star(S)
    assert add(mul(S, R), mul(R, S), -1) == mul(mul(N, D), star(N))
    one = eye(6, ONE)
    for a in range(7):
        for b in range(7):
            T = add(solve(N, add(R, scal(-a, one)))[0], mul(D, solve(N, add(S, scal(-b, one)))[0]), -1)
            t = a * a + b * b
            assert solve(T, T)[1] == G(F(16 * t**3 - 56 * t * t + 145 * t + 400 - 80 * b * b * (t - 2), 32)), (a, b)
    assert 56**2 < 4 * 16 * 145 and 136**2 < 4 * 16 * 305
    print('quaternion: SR - RS = N i N^*, determinant equals the printed polynomial at 49 points')


# ---------- 4. real witness
def real():
    R = [[0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 0]]
    S = [[0, 0, 1, 1], [0, -1, -1, 0], [1, -1, -1, 0], [1, 0, 0, -1]]
    assert add(mul(R, S), mul(S, R), -1) == [[0, -1, 0, 0], [1, 0, 0, 0], [0] * 4, [0] * 4]
    print('real: RS - SR = E21 - E12')


triangle()
shift()
quaternion()
real()
print('all exact checks passed')
