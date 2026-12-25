"""Enclosures for the example of four bits on a line. Standard library only.

Run: python3 -B enclose.py

The sites are 0, 1, 2, 3. X4 = 1 with probability 2/3, and X1, X2, X3 are copies of X4, each wrong with probability 1/3.
Every logarithm is enclosed between two rational numbers (series of atanh with a bound for its tail). All other
arithmetic is exact, except the search for a good point, which does not have to be trusted.
1. The prices of p* and of the rational law p* - x1x2x3/3200, in the orders 1,2,3,4 and 1,4,2,3.
2. For the order 1,2,3,4 an enclosure of the least price. Above: the price of a rational compatible law q0. Below: J is
   convex, so J(q) >= J(q0) + sum_S g_S (z_S(q) - z_S(q0)), where z_S is the mean of the product of x_i over i in S,
   g_S is the derivative of J along that character, and |z_S(q) - z_S(q0)| <= 2.
"""
import itertools, math
from fractions import Fraction as F
from functools import lru_cache
X = list(itertools.product((1, -1), repeat=4))
def atanh2(t, n=40):                       # 2 atanh t, 0 <= t <= 1/3
    s = sum(F(2, 2 * k + 1) * t ** (2 * k + 1) for k in range(n)); return s, s + 2 * t ** (2 * n + 1) / ((2 * n + 1) * (1 - t * t))
def rnd(lo, hi, D=10 ** 30): return F(math.floor(lo * D), D), F(math.ceil(hi * D), D)
L2 = atanh2(F(1, 3))
@lru_cache(None)
def log(q):
    k = 0
    while q >= 2: q /= 2; k += 1
    while q < 1: q *= 2; k -= 1
    a, b = atanh2((q - 1) / (q + 1)); lo, hi = (L2 if k >= 0 else L2[::-1]); return rnd(a + k * lo, b + k * hi)
def add(terms):                            # sum of c * [lo, hi]
    lo = hi = F(0)
    for c, (a, b) in terms: lo += c * (a if c >= 0 else b); hi += c * (b if c >= 0 else a)
    return lo, hi
def marg(p, S):
    r = {}
    for x, v in p.items(): k = tuple(x[i] for i in S); r[k] = r.get(k, 0) + v
    return r
def cuts(o): return [(o[:k], 1) for k in (1, 2, 3)] + [(o[k:], 1) for k in (1, 2, 3)] + [((0, 1, 2, 3), -3)]
def J(p, o): return add([(-c * v, log(v)) for S, c in cuts(o) for v in marg(p, S).values()])
chi = lambda S, x: math.prod(x[i] for i in S)
def grad(p, o, T):                         # derivative of J along chi_T/16
    d = {x: F(chi(T, x), 16) for x in X}; out = []
    for S, c in cuts(o):
        a, b = marg(p, S), marg(d, S); out += [(-c * b[k], log(a[k])) for k in a if b[k]]
    return add(out)
star = {x: (F(2, 3) if x[3] == 1 else F(1, 3)) * math.prod(F(2, 3) if x[i] == x[3] else F(1, 3) for i in range(3)) for x in X}
pairs = lambda p: [marg(p, S) for S in itertools.combinations(range(4), 2)]
new = {x: v - F(chi((0, 1, 2), x), 3200) for x, v in star.items()}
assert sum(star.values()) == 1 and min(new.values()) > 0 and pairs(new) == pairs(star)
show = lambda e: '[%.15f, %.15f] width %.0e' % (e[0], e[1], e[1] - e[0])
A, B = (0, 1, 2, 3), (0, 3, 1, 2)
for o in (A, B):
    a, b = J(star, o), J(new, o); assert (a[0] > b[1]) if o == A else (a[1] < b[0])
    print('order', [i + 1 for i in o], 'p*', show(a), '| other', show(b), '|', 'p* is dearer' if o == A else 'p* is cheaper')
print('derivatives of J at p*, order 1,2,3,4, along the characters 123, 124, 134, 234, 1234:')
Ts = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3), (0, 1, 2, 3)]
print([round(float(grad(star, A, T)[0]), 12) for T in Ts], ' log(625/544)/8 =', round(math.log(625 / 544) / 8, 12))
# least price: Newton's method in floating point, then a rational point near its result
def Jf(z):
    p = {x: float(star[x]) + sum(c * chi(T, x) for c, T in zip(z, Ts)) / 16 for x in X}
    g = [0.] * 5; H = [[0.] * 5 for _ in Ts]
    for S, c in cuts(A):
        m = marg(p, S); D = [marg({x: chi(T, x) / 16 for x in X}, S) for T in Ts]
        for k in m:
            for i in range(5):
                g[i] -= c * D[i][k] * math.log(m[k])
                for j in range(5): H[i][j] -= c * D[i][k] * D[j][k] / m[k]
    return g, H
def solve(M, b):
    n = len(b); M = [r[:] + [v] for r, v in zip(M, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i: f = M[r][i] / M[i][i]; M[r] = [a - f * c for a, c in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]
z = [0.] * 5
for _ in range(20): g, H = Jf(z); z = [a - b for a, b in zip(z, solve(H, g))]
q = [F(round(v * 10 ** 14), 10 ** 14) for v in z]
best = {x: star[x] + sum(c * chi(T, x) for c, T in zip(q, Ts)) / 16 for x in X}
assert min(best.values()) > 0 and pairs(best) == pairs(star)
up = J(best, A); gap = 2 * sum(max(abs(a), abs(b)) for a, b in (grad(best, A, T) for T in Ts))
print('least price, order 1,2,3,4: in [%.12f, %.12f]' % (up[0] - gap, up[1]), 'at characters', [round(v, 6) for v in z])
