"""Finite electorates, four candidates: a second program for the table in finite.txt, written independently of finite.rs.
For the 4-cycle 1-2-3-4 let Y = (X12, X23, X34, X41) be the margins of n voters. The law of Y is found by adding one voter at a time.
 1 n <= 13, exact: numbers of profiles as 64-bit integers (at most 24^13 < 2^63), so E sgn(Y1 Y2 Y3 Y4) is an exact fraction
 2 n <= 61, binary64: only positive numbers are added, up to the two last sums. Each entry of the law has relative error below 1e-12, and
   each of the last two sums adds fewer than 8 million positive terms with total at most 1, so the absolute error is below 1e-8
Each value must agree with finite.txt within 1e-8, and each gain for n >= 3 must exceed 0.0104.
Run: uv run --no-project --with numpy==2.5.5 python check_finite.py ; the output must equal check_finite.txt"""
from fractions import Fraction as F
from itertools import combinations, permutations
import numpy as np


def one_voter(even_only):
    law = {}
    for p in permutations(range(4)):
        inversions = sum(p[i] > p[j] for i, j in combinations(range(4), 2))
        if even_only and inversions % 2:
            continue
        place = {candidate: position for position, candidate in enumerate(p)}
        y = tuple(int(place[i] < place[(i+1) % 4]) for i in range(4))
        law[y] = law.get(y, 0)+1
    return law


def sign_means(even_only, last, exact):
    law, voters = one_voter(even_only), 12 if even_only else 24
    grid, out = np.ones((1, 1, 1, 1), dtype=np.int64 if exact else np.float64), {}
    for n in range(1, last+1):
        new = np.zeros((n+1,)*4, dtype=grid.dtype)
        for y, count in law.items():
            new[tuple(slice(b, b+n) for b in y)] += grid*(count if exact else count/voters)
        grid = new
        if n % 2:                                       # keep the total for each pattern of four signs, then combine
            h = (n+1)//2
            total = grid.reshape(2, h, 2, h, 2, h, 2, h).sum(axis=(1, 3, 5, 7))
            plus = sum(total[i] for i in np.ndindex(2, 2, 2, 2) if sum(i) % 2 == 0)
            minus = sum(total[i] for i in np.ndindex(2, 2, 2, 2) if sum(i) % 2)
            out[n] = F(int(plus)-int(minus), voters**n) if exact else plus-minus
    return out


table = {int(n): tuple(map(float, rest)) for n, *rest in (line.split() for line in open('finite.txt').read().splitlines()[1:])}
ic, even = sign_means(False, 13, True), sign_means(True, 13, True)
for n in ic:
    gain = F(3, 8)*(ic[n]-even[n])
    print('1 n', n, 'exact gain', gain if n < 6 else '%.12f' % gain, 'positive' if gain > 0 else 'zero' if gain == 0 else 'NEGATIVE',
          'agrees', max(abs(float(x)-y) for x, y in zip((ic[n], even[n], gain), table[n])) < 1e-8)
ic, even = sign_means(False, 61, False), sign_means(True, 61, False)
gains = {n: 0.375*(ic[n]-even[n]) for n in ic}
print('2 odd n from', min(gains), 'to', max(gains), 'agree', sorted(gains) == sorted(table) and all(
    max(abs(x-y) for x, y in zip((ic[n], even[n], gains[n]), table[n])) < 1e-8 for n in gains))
print('2 smallest gain for n >= 3: %.10f at n = %d' % min((g, n) for n, g in gains.items() if n >= 3), min(g for n, g in gains.items() if n >= 3) > 0.0104)
