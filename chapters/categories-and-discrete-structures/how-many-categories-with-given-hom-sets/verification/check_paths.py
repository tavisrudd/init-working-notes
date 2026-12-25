"""Exact check of the path certificates certificates/path-h.json. Rational interval arithmetic, standard library only.

usage: check_paths.py certificates/path-8.json [more files]

Write L(j) = log2(h-j), a = g(x,y), b = g(y,z), c = g(x,z). A file gives symmetric matrices O, X and a vector u on the values 0..h-1 with
  s(a,b,c) = lam - a b L(c) - O[a,c] - O[b,c] - 2 X[a,b] - u(a) - u(b) + 2 u(c).
If O+X and O-X are positive semidefinite and s >= 0 for all a, b, c, then Lambda(h) <= lam. Checked here:
type "constant": lam = g^2 L(g); O, X, u vanish on g; O+X and O-X are positive definite on the other values; s > 0 except at (g,g,g).
type "mixed": L0 = L(g), D = L(g) - L(g+1), l = 2 g L0 - g^2 D, k = 2 g D - L0, 0 < l < k, e = l/(2k), lam = g^2 L0 + l^2/(4k).
  With f = (-e, 1-e) on the values g, g+1:  O = g D f f^T, X = -(L0/2) f f^T, u = (0, (g D - L0) e - g L0) there. All other entries are
  rational, and rows of other values are multiples of f on g, g+1. O+X and O-X are positive definite in the coordinates f and the other
  values. On {g,g+1}^3 one has s = D (a-g)(b-g)(c-g) identically, which is proved in the text; elsewhere s > 0 is checked.
A printed interval [p, q] contains the number, with p rounded down and q rounded up.
At the end e is printed for 7 <= h <= 32 and the largest g with l > 0: below 1/2 for the mixed certificates, above 1.1 for the constant ones,
and between for h = 7 and for the six sizes without a certificate."""
import json
import sys
from fractions import Fraction as F
from math import ceil, floor

R = 1 << 64


class I:
    """A closed interval with rational ends; products and inverses are rounded outwards."""
    __slots__ = 'a', 'b'

    def __init__(s, a, b=None):
        s.a, s.b = F(a), F(a if b is None else b)

    def __add__(s, o):
        o = iv(o)
        return I(s.a + o.a, s.b + o.b)

    def __neg__(s):
        return I(-s.b, -s.a)

    def __sub__(s, o):
        return s + (-iv(o))

    def __mul__(s, o):
        o = iv(o)
        p = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b)
        return out(min(p), max(p))

    def inv(s):
        assert s.a > 0
        return out(1 / s.b, 1 / s.a)
    __radd__, __rmul__ = __add__, __mul__


def iv(x):
    return x if isinstance(x, I) else I(x)


def out(a, b):
    return I(F(floor(a * R), R), F(ceil(b * R), R))


def ln(m):
    """ln m for 1 < m <= 2: 2 artanh((m-1)/(m+1)), a partial sum of the series below, and a geometric series for the tail above."""
    t = (m - 1) / (m + 1)
    total, power, n = F(0), t, 1
    while power > F(1, 1 << 70):
        total, power, n = total + 2 * power / n, power * t * t, n + 2
    return out(total, total + 2 * power / (1 - t * t))


LN2 = ln(F(2))


def log2(k):
    e = k.bit_length() - 1
    m = F(k, 1 << e)
    return I(e) if m == 1 else ln(m) * LN2.inv() + e


def positive_definite(M):
    M = [r[:] for r in M]
    n = len(M)
    for i in range(n):
        if M[i][i] <= 0:
            return False
        for j in range(i + 1, n):
            f = M[j][i] / M[i][i]
            if f:
                for k in range(j, n):
                    M[k][j] -= f * M[k][i]
    return True


def shown(x, digits):
    t = 10 ** digits
    return f'[{floor(x.a * t) / t:.{digits}f}, {ceil(x.b * t) / t:.{digits}f}]'


def numbers(h, g):
    L = [log2(h - j) for j in range(h)]
    D = L[g] - L[g + 1]
    return L, D, 2 * g * L[g] - g * g * D, 2 * g * D - L[g]


def check(name):
    z = json.load(open(name))
    h, g, den = z['h'], z['g'], z['denominator']
    mixed = z['type'] == 'mixed'
    L, D, l, k = numbers(h, g)
    L0, lam = L[g], g * g * L[g]
    core = [g, g + 1] if mixed else [g]
    rest = [t for t in range(h) if t not in core]
    off = 1 if mixed else 0
    n = len(rest) + off
    f = {t: [(i + off, I(1))] for i, t in enumerate(rest)}
    u = {t: I(F(z['u'][i], den)) for i, t in enumerate(rest)}
    head = {}
    f[g], u[g] = [], I(0)
    if mixed:
        assert l.a > 0 and (k - l).a > 0
        e = l * k.inv() * F(1, 2)
        lam = lam + l * l * k.inv() * F(1, 4)
        f[g], f[g + 1] = [(0, -e)], [(0, I(1) - e)]
        u[g + 1] = (g * D - L0) * e - g * L0
        head = {'O': g * D, 'X': L0 * F(-1, 2)}

    def entry(matrix, i, j):
        return head[matrix] if mixed and i == j == 0 else I(F(z[matrix][max(i, j)][min(i, j)], den))
    for sign in (1, -1):    # only the entry (0,0) is an interval, and its lower end is enough
        assert positive_definite([[(entry('O', i, j) + entry('X', i, j) * sign).a for j in range(n)] for i in range(n)])
    table = {}
    for m in 'OX':
        for a in range(h):
            for b in range(h):
                s = I(0)
                for i, p in f[a]:
                    for j, q in f[b]:
                        s = s + entry(m, i, j) * p * q
                table[m, a, b] = s
    least = None
    for a in range(h):
        for b in range(a, h):    # s is symmetric in a and b
            for c in range(h):
                s = lam - a * b * L[c] - table['O', a, c] - table['O', b, c] - 2 * table['X', a, b] - u[a] - u[b] + 2 * u[c]
                if a in core and b in core and c in core:    # here only a test that the intervals agree with the identity in the text
                    t = s - (D * ((a - g) * (b - g) * (c - g)) if mixed else 0)
                    assert t.a <= 0 <= t.b and t.b - t.a < F(1, 1 << 40)
                    continue
                assert s.a > 0, (name, a, b, c)
                least = s.a if least is None else min(least, s.a)
    print(f'h={h}: verified, {z["type"]}, g={g}, Lambda in {shown(lam, 5)}, other values of s > {floor(least * 10**4) / 10**4:.4f}'
          + (f', e in {shown(e, 5)}' if mixed else ''))


for name in sys.argv[1:]:
    check(name)
print('largest g with l > 0, and e:')
for h in range(7, 33):
    g = max(j for j in range(1, h - 1) if numbers(h, j)[2].b > 0)
    L, D, l, k = numbers(h, g)
    assert l.a > 0 and k.a > 0
    e = l * k.inv() * F(1, 2)
    kind = 'mixed' if e.b < F(1, 2) else 'constant' if e.a > F(11, 10) else 'between'
    assert kind == ('between' if h in (7, 11, 12, 17, 23, 24, 30) else 'mixed' if h in (8, 13, 18, 19, 25, 31, 32) else 'constant')
    print(f'h={h}: g={g}, e in {shown(e, 5)}, {kind}')
print('all path certificates verified')
