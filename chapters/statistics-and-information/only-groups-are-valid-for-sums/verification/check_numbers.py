"""Checks of the quoted numbers and of small cases for the chapter on lists that are valid for sums. Standard library, a few seconds.

 1  power.txt, the stored output of power.py: the rows of the table of powers; the simulated sizes against the level; the
    simulated power of the t test, at every shift, against its exact value by numerical integration.
 2  Two samples of five and all 25 swaps: probability 1/252 of the least p-value, and no size above the level up to 1/2.
 3  All swaps of ten points: probability of at most one inversion.
 4  All graphs with at most five points, scores and data without ties, in exact integers: the bound (2k-1)/M, the bound at 1/2,
    exactly 1/2 for even M, equality at 1/M for stars only, and two swaps with a common point.
 5  The value 3/8 + 3 arcsin(1/8)/(4 pi).
 6  All lists with the identity on three points: those that are no group fail for some scores and some data.
 7  Sign flips {}, {2,3}, {1,2}: uniform p-value over the signed rearrangements of sample data.
Run: python3 -B check_numbers.py      The output must equal check_numbers.txt.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import asin, comb, erf, exp, factorial, lgamma, log, pi, sqrt
from pathlib import Path
import re


# 1
def upper(c, nu, shift, steps=4000):
    """P((Z + shift)/sqrt(V/nu) > c), Z standard normal, V chi-square with nu degrees, integrated over s = sqrt(V)"""
    top, const = sqrt(nu) + 9, log(2) - nu / 2 * log(2) - lgamma(nu / 2)
    total = 0
    for i in range(steps):
        s = (i + .5) * top / steps
        total += exp(const + (nu - 1) * log(s) - s * s / 2) * (1 + erf((shift - c * s / sqrt(nu)) / sqrt(2))) / 2
    return total * top / steps


def quantile(level, nu):
    lo, hi = 0, 20
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if upper(mid, nu, 0, 800) > level else (lo, mid)
    return lo


rows = re.findall(r'm=(\d+) cycles=\(([\d, ]+)\) level 1/(\d+) delta=([\d.]+): cyc ([\d.]+)  rnd ([\d.]+)  t ([\d.]+)',
                  Path(__file__).with_name('power.txt').read_text())
assert len(rows) == 20
cut = {}
for m, cycles, M, delta, cyc, rnd, t in rows:
    m, M, delta, cyc, rnd, t = int(m), int(M), float(delta), float(cyc), float(rnd), float(t)
    nu = 2 * m - 2
    if (M, nu) not in cut:
        cut[M, nu] = quantile(1 / M, nu)
    exact = upper(cut[M, nu], nu, delta * sqrt(m / 2))
    assert abs(t - exact) < 4 * sqrt(exact * (1 - exact) / 40000) + .0005
    if delta == 0:
        assert max(cyc, rnd) < 1 / M + 4 * sqrt(1 / M / 40000) + .0005
    if delta == 1:
        print('1 samples of %d, cycles %s, level 1/%d: %.2f %.2f %.2f' % (m, cycles.strip(', '), M, cyc, rnd, t))


# 2, 3
def times(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


mann_whitney = [0] * 26
for A in combinations(range(10), 5):
    mann_whitney[sum(A) - 10] += 1
assert sum(mann_whitney) == 252
assert all(F(sum(mann_whitney[:k]), 252) <= F(k, 26) for k in range(1, 14))
print('2 least p-value: %d/252' % mann_whitney[0])
inversions = [1]
for i in range(1, 11):
    inversions = times(inversions, [1] * i)
assert sum(inversions) == factorial(10) and 2 * 20 <= 46 < 3 * 20
print('3 at most one inversion of ten points: %d/10! = %.2e' % (sum(inversions[:2]), sum(inversions[:2]) / factorial(10)))

# 4
graphs = 0
for n in range(2, 6):
    edges, orders = list(combinations(range(n), 2)), list(permutations(range(n)))
    signs = [[x[i] > x[j] for i, j in edges] for x in orders]          # scores 0 < 1 < ..., so these are the discordant edges
    for g in range(1, 1 << len(edges)):
        chosen = [e for e in range(len(edges)) if g >> e & 1]
        m = len(chosen)
        law = [0] * (m + 1)
        for s in signs:
            law[sum(s[e] for e in chosen)] += 1
        N, M = len(orders), m + 1
        size = [sum(law[:k]) for k in range(M + 1)]
        assert all(size[k] * M <= (2 * k - 1) * N for k in range(1, M + 1)) and 2 * size[M // 2] <= N
        assert M % 2 or 2 * size[M // 2] == N
        common = [c for c in range(n) if all(c in edges[e] for e in chosen)]
        extreme = any(len({edges[e][0] == c for e in chosen}) == 1 for c in common)
        assert (size[1] * M == N) == extreme
        if n == 3 and chosen == [0, 2]:
            assert F(size[2], N) == F(5, 6)
        graphs += 1
print('4 graphs with at most five points: %d, all bounds hold; two swaps, middle centre, level 2/3: 5/6' % graphs)

# 5
print('5 %.5f' % (3 / 8 + 3 * asin(1 / 8) / (4 * pi)))

# 6
e, S3 = (0, 1, 2), list(permutations(range(3)))
good = []
for r in range(1, 6):
    for rest in combinations(S3[1:], r):
        P, M = (e,) + rest, r + 1
        group = all(tuple(g[h[i]] for i in range(3)) in P for g in P for h in P)
        fails = False
        for a, x in product(product((0, 1, 3, -1, -3), repeat=3), ((0, 1, 3), (0, 2, 3))):
            total = {g: sum(a[i] * x[g[i]] for i in range(3)) for g in S3}
            counts = [sum(total[tuple(g[u[i]] for i in range(3))] >= total[g] for u in P) for g in S3]
            fails |= any(sum(c <= k for c in counts) * M > k * 6 for k in range(1, M))
        assert fails != group
        good.append(group)
print('6 lists on three points: %d, of which %d groups; every other list fails' % (len(good), sum(good)))

# 7
for size in ((1, 2, 4), (2, 3, 4), (1, 5, 7)):
    counts = [0] * 4
    for y in permutations(size):
        for s in product((1, -1), repeat=3):
            x = [u * v for u, v in zip(y, s)]
            counts[1 + (x[1] + x[2] <= 0) + (x[0] + x[1] <= 0)] += 1
    assert counts == [0, 16, 16, 16]
print('7 three flips that are no group: p-value uniform')
print('all checks passed')
