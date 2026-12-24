"""Certificate for the prime 37 with eight opponents.  Reads runs/kernels-8-37.txt: all forms f mod 37 (up to scaling and permutation of opponents) with weight >= 46945,
f(xi) != 0, rational kernel rank 9 and passing the simple tests of kernels.rs.  Exact integer checks:
 - each listed form is a scaling of one of the two top forms (weight 47376, nine types), or there is an integer vector h != 0 with h.sigma_A >= 0 on the kernel,
   so that the types usable with zero margins have rank < 9 (h is found by search over entries -2..2 and verified);
 - the top form: solves for the vertex and prints its coordinates; the two top forms are exchanged by reversal;
 - the small-steps condition and the exponents for K = 9, 10.
Replay: uv run --no-project --with numpy==2.5.5 python check_top37.py"""
import re, itertools, numpy as np
from fractions import Fraction as Q
from math import factorial as F, log
p, r = 37, 8
inc = np.array([[1] + [A >> j & 1 for j in range(r)] for A in range(1 << r)]); sig = 2 * inc[:, 1:] - 1
size = inc[:, 1:].sum(1); al = np.array([F(int(k)) * F(r - int(k)) for k in size])
can = lambda f: min(tuple([f[0] * s % p] + sorted(x * s % p for x in f[1:])) for s in range(1, p))
rev = lambda f: can([sum(f) % p] + [-x % p for x in f[1:]])
top = can((1, 11, 15, 20, 21, 25, 28, 30, 34)); tops = {top, rev(top)}
H = np.array(list(itertools.product(range(-2, 3), repeat=r)), dtype=np.int16); H = H[np.any(H != 0, axis=1)]
seen = set(); ex = 0; n = 0
for line in open('runs/kernels-8-37.txt'):
    if line[0] == '#': continue
    w, k, *f = map(int, re.findall(r'\d+', line)); n += 1; c = can(f)
    if c in seen: continue
    seen.add(c); ker = (inc @ np.array(c)) % p == 0
    assert int(al[ker].sum()) == w and int(ker.sum()) == k
    if c in tops: assert (w, k) == (47376, 9); continue
    ok = (H @ sig[ker].T.astype(np.int16)).min(1) >= 0
    assert ok.any(), ('not excluded', w, k, c); ex += 1
assert tops <= seen
print('listed %d, classes %d, excluded with an integer functional %d, top classes %d' % (n, len(seen), ex, len(tops)))
S = [A for A in range(256) if (inc[A] @ np.array(top)) % p == 0]
M = [[Q(int(inc[A][i])) for A in S] + [Q(1) if i == 0 else Q(1, 2)] for i in range(9)]; det = Q(1)
for i in range(9):
    k = next(k for k in range(i, 9) if M[k][i]); det *= (1 if k == i else -1) * M[k][i]; M[i], M[k] = M[k], M[i]; M[i] = [x / M[i][i] for x in M[i]]
    for k in range(9):
        if k != i: M[k] = [x - M[k][i] * y for x, y in zip(M[k], M[i])]
v = [row[-1] for row in M]; assert all(x > 0 for x in v)
print('top support', [[j + 1 for j in range(8) if A >> j & 1] for A in S], 'coordinates', [str(x) for x in v], 'determinant', abs(det))
def L(n):
    t = 0
    while n: n //= p; t += n
    return t
for K in (9, 10):
    a = [int(al[A]) * F(K) // F(9) for A in S]; m = sum(a) - 9; s = 0; lim = int(1.1 * (log(m) / log(p) + 1)) + 2
    for d in range(1, lim + 1):
        x = m - d + 1
        while x % p == 0: x //= p; s += 1
        assert s < d
    l = L(m) - sum(L(x - 1) for x in a); E = 1 + m - l; assert E > 46944 * F(K) // F(9)
    print('K=%d m=%d multinomial valuation %d exponent of 37: %d; other clusters at most %d' % (K, m, l, E, 46944 * F(K) // F(9)))
