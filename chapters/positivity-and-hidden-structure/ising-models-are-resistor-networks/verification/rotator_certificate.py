"""Certificate for the example of plane rotators on a 6-cycle: its boundary matrix is not that of a planar Ising model.

The model is O(2) with unit spins, so an edge with coupling b and angle x between its spins has the weight exp(b cos x).

Exact rational enclosures, standard library only. With K = M^-1, Jacobi's identity gives, for rows 2,3 and columns 0,5 (vertices 0..5 in cyclic order),
    det Phi(M)[2,3;0,5] = det M[1,2,3,4;0,1,4,5] / det M ,   det M > 0,
so the claim is that the 4x4 minor on the right is negative.
M_ij = sum_k prod_{arc} I_{k+1}(b_e) prod_{other arc} I_k(b_e) / sum_k prod_e I_k(b_e), k over all integers.
Truncation: I_k(b) by its power series, tail <= 2 * first omitted term (ratio <= 1/2); the sum over k by I_{k+1}/I_k <= b/(2(k+1)).
Replay: python3 rotator_certificate.py      Last line: CERTIFIED NEGATIVE
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
B = [F(1), F(1, 10), F(5), F(1, 10), F(1), F(1, 2)]     # edge e joins e and e+1 mod 6
KM, TERMS = 24, 60

def bessel(k, b):
    """(lower, upper) bounds of I_k(b)."""
    x = b * b / 4; term = (b / 2) ** k / factorial(k); s = F(0)
    for m in range(TERMS):
        s += term; term *= x / ((m + 1) * (m + 1 + k))
    assert x / ((TERMS + 1) * (TERMS + 1 + k)) <= F(1, 2)
    return s, s + 2 * term

def down(x): return F((x * 10**60).__floor__(), 10**60)
def up(x): return F((x * 10**60).__ceil__(), 10**60)
I = [[tuple(f(v) for f, v in zip((down, up), bessel(k, b))) for k in range(KM + 2)] for b in B]

def total(arc):
    lo = hi = F(0)
    for k in range(-KM, KM + 1):
        a = b = F(1)
        for e in range(6):
            l, h = I[e][abs(k + 1) if e in arc else abs(k)]
            a *= l; b *= h
        lo += a; hi += b
    # omitted |k| > KM: each product is at most prod_e I_KM(b_e), and falls by at least the factor q per step
    top = F(1); q = F(1)
    for e in range(6): top *= I[e][KM][1]; q *= B[e] / (2 * KM)
    assert q < F(1, 2)
    return lo, hi + 4 * top

Zl, Zh = total(())
M = [[F(1)] * 6 for _ in range(6)]; rad = F(0)
for i in range(6):
    for j in range(i):
        l, h = total(range(j, i)); l, h = l / Zh, h / Zl
        M[i][j] = M[j][i] = down((l + h) / 2); rad = max(rad, h - M[i][j], M[i][j] - l)

def det(A):
    n = len(A); s = F(0)
    for p in permutations(range(n)):
        t = F(1)
        for i in range(n): t *= A[i][p[i]]
        s += t * (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
    return s
d = det([[M[i][j] for j in (0, 1, 4, 5)] for i in (1, 2, 3, 4)])
err = 24 * 4 * rad * (1 + rad) ** 3                      # 24 products of 4 numbers in [0,1], each moved by at most rad
print('radius of the entries <', float(rad)); print('minor of M =', float(d), ' error <', float(err))
assert d + err < 0
print('CERTIFIED NEGATIVE')
