#!/usr/bin/env python3
"""Exact checks for three candidates, and signs of differences for up to seven.   (standard library)

1. For voters with P(x,y) = (1+rho x y)/4, rho = 1/3, 1/2, and N <= 13: the law of the two margins, in rational arithmetic, against
   the change through ties, S_(2j+1) = S_(2j) + rho c_j theta_j, the orthant formula for even N, and the level weights of majority.
2. data/S2.txt, S4.txt, S6.txt hold integer enclosures of S^(d)_n = E[product of the signs of d majorities], written by moments.rs.
   The enclosures for d = 2 are compared with the exact values from the change through ties.
3. C(m,n) = m 2^(1-m) sum over even j of binom(m-1,j) S^(j)_n, and C(4) = 2C(3)-1, C(6) = 3C(5)-5C(3)+3.  Every difference
   (-1)^D Delta^D C(m,2k+1) that the data allow is tested with intervals of integers.
usage: check_three.py          (run in this directory)
"""
from fractions import Fraction as F
from math import comb

c = lambda k: F(comb(2 * k, k), 4**k)
theta = lambda k, r: sum(c(j) * c(k - j) * r**(2 * j) for j in range(k + 1))
sgn = lambda x: (x > 0) - (x < 0)

for rho in (F(1, 3), F(1, 2)):
    law, S, W = {(0, 0): F(1)}, [F(0)], [F(0)]
    for N in range(1, 14):
        new = {}
        for (x, y), p in law.items():
            for a in (1, -1):
                for b in (1, -1):
                    new[x + a, y + b] = new.get((x + a, y + b), 0) + p * (1 + rho * a * b) / 4
        law = new
        S.append(sum(p * sgn(x) * sgn(y) for (x, y), p in law.items()))
        W.append(sum(p for (x, y), p in law.items() if x > 0 and y > 0))
    for k in range(6):
        assert S[2 * k + 3] - S[2 * k + 1] == rho * c(k + 1) * (theta(k + 1, rho) - theta(k, rho))
        assert S[2 * k + 1] == sum(F(2 * k + 1, 2 * j + 1) * c(k) * c(j) * c(k - j) * rho**(2 * j + 1) for j in range(k + 1))
    for j in range(1, 7):
        assert S[2 * j + 1] == S[2 * j] + rho * c(j) * theta(j, rho)
        assert 4 * W[2 * j] == 1 + S[2 * j] - 2 * c(j) + c(j) * theta(j, rho)
    print(f'rho = {rho}: identities hold for N <= 13')


def load(d):
    rows, sh = {}, None
    for line in open(f'data/S{d}.txt'):
        t = line.split()
        if t and t[0] == 'SH':
            sh = int(t[1])
        elif len(t) == 4:
            rows[int(t[1])] = (int(t[2]), int(t[3]))
    assert sorted(rows) == list(range(1, 2 * len(rows), 2))
    return [(F(lo, 2**sh), F(hi, 2**sh)) for _, (lo, hi) in sorted(rows.items())]


S = {d: load(d) for d in (2, 4, 6)}
s, exact = F(1, 3), []
for k in range(len(S[2])):
    exact.append(s)
    s += F(1, 3) * c(k + 1) * (theta(k + 1, F(1, 3)) - theta(k, F(1, 3)))
assert all(lo <= v <= hi for v, (lo, hi) in zip(exact, S[2]))
print('three candidates: the enclosures contain the exact values for n <=', 2 * len(exact) - 1)
print('C(3,n), n = 3, 5, 7, 13, 21, 41, 101:', ' '.join(f'{float(F(3, 4) * (1 + exact[(n - 1) // 2])):.5f}' for n in (3, 5, 7, 13, 21, 41, 101)))


def combine(terms, const, length):
    """Interval of const + sum of a * S^(d), a >= 0 or a < 0."""
    out = []
    for k in range(length):
        lo = hi = const
        for a, d in terms:
            u, v = S[d][k]
            lo, hi = lo + a * (u if a > 0 else v), hi + a * (v if a > 0 else u)
        out.append((lo, hi))
    return out


C3 = (F(3, 4), {2: F(3, 4)})
C5 = (F(5, 16), {2: F(30, 16), 4: F(5, 16)})
C7 = (F(7, 64), {2: F(7 * 15, 64), 4: F(7 * 15, 64), 6: F(7, 64)})
C4 = (2 * C3[0] - 1, {2: 2 * C3[1][2]})
C6 = (3 * C5[0] - 5 * C3[0] + 3, {2: 3 * C5[1][2] - 5 * C3[1][2], 4: 3 * C5[1][4]})
for m, (const, terms) in zip((3, 4, 5, 6, 7), (C3, C4, C5, C6, C7)):
    K = min(len(S[d]) for d in terms)
    cur, D, bad, undecided, total = combine([(a, d) for d, a in terms.items()], const, K), 0, 0, 0, 0
    while cur:
        for lo, hi in cur:
            u, v = (lo, hi) if D % 2 == 0 else (-hi, -lo)
            total += 1; bad += v < 0; undecided += u <= 0 <= v
        cur = [(b[0] - a[1], b[1] - a[0]) for a, b in zip(cur, cur[1:])]
        D += 1
    print(f'C({m},n), n <= {2 * K - 1}: {total} differences, {bad} with the wrong sign, {undecided} undecided')
