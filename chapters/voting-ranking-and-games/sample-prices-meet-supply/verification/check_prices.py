"""Exact checks of the chapter in small cases, in integers and rationals. Standard library only.

1. The table of the three buyers a, b, c in the introduction.
2. Random markets with integer values, up to four goods. For each sample S the vector p_j = W(S,q-e_0) - W(S,q-e_j) is
   computed, and shown to be balanced by the inequalities of the definition; balanced vectors are unique. Then
   - exactly n buyers of S are tied at p, and exactly q_j - 1 demand j alone;
   - the number of samples whose outsiders demand the goods with counts c is prod_j C(q_j-1+c_j, c_j);
   - for one outsider r: she has her demanded good in a best assignment of S and r, and her utility is W(S+r,q) - W(S,q-e_0);
     the values demanded by the outsiders of all samples of m+1 buyers add up to W of the m+1 buyers;
   - if q_0 > n: the smallest clearing vector clears, a price lowered by 1 no longer clears, and among m+1 buyers the number
     who buy when left out lies between Q+1 and Q+n.
   Value laws: 'free' independent values of both signs; 'inner' good 0 is an ordinary good with a random value; 'curve' all
   values are functions of one number; 'plane' minus the squared distances of a point of the plane to fixed sites.
3. The probability that at least a of the first 2a-1 points are marked, for m unmarked and M marked points, against the law of
   the demand of M new buyers, m, M <= 12; the value 1/2 for M = m <= 40; and s_{q,m}: s_{1,m} = 1/2, increasing in m for
   q >= 2, below q C(2q,q)/4^q, all q <= m <= 40.

Usage: python3 check_prices.py
"""
import random
from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations
from math import comb, prod

BIG = 10 ** 9


def shift(q, j, d):
    return tuple(c + d * (i == j) for i, c in enumerate(q))


def welfare(values, q):
    @lru_cache(None)
    def go(k, left):
        if k == len(values):
            return 0
        return max(values[k][j] + go(k + 1, shift(left, j, -1)) for j, c in enumerate(left) if c)
    return go(0, tuple(q))


def prices(values, q):
    top = welfare(values, shift(q, 0, -1))
    return [top - welfare(values, shift(q, j, -1)) for j in range(len(q))]


def demand(v, p):
    gain = [a - b for a, b in zip(v, p)]
    return [j for j, x in enumerate(gain) if x == max(gain)]


def balanced(sets, q):
    goods = range(len(q))
    for J in range(1, 2 ** len(q) - 1):
        inside = {j for j in goods if J >> j & 1}
        if sum(inside.issuperset(d) for d in sets) > sum(q[j] for j in inside) - 1:
            return False
    return True


def clears(values, p, supply):
    """The assignment bound is attained exactly if the supply clears at p."""
    bound = sum(max(a - b for a, b in zip(v, p)) for v in values) + sum(a * b for a, b in zip(supply, p))
    return welfare(values, supply) == bound


def table():
    buyers = {'a': (0, 6, 5), 'b': (0, 9, 7), 'c': (0, 4, 8)}
    for out in 'cba':
        p = prices([buyers[r] for r in buyers if r != out], (1, 1, 1))
        d = demand(buyers[out], p)
        assert len(d) == 1
        print('left out', out, 'prices', p[1:], 'demands', d[0] or 'nothing')


def buyer(law, k, rng, sites):
    if law == 'free':
        return (0,) + tuple(rng.randrange(-BIG, 3 * BIG) for _ in range(k - 1))
    if law == 'inner':
        return tuple(rng.randrange(BIG) for _ in range(k))
    if law == 'curve':
        t = rng.randrange(1, 40000)
        return (0,) + tuple((j + 1) * t * t - 20000 * j * t for j in range(1, k))
    x, y = rng.randrange(40000), rng.randrange(40000)
    return tuple(-(x - a) ** 2 - (y - b) ** 2 for a, b in sites)


SHAPES = [((1, 1), 2), ((2, 1, 1), 2), ((1, 1, 1), 3), ((1, 2, 1), 2), ((3, 1, 1), 2), ((1, 1, 1, 1), 3), ((2, 1, 2), 2),
          ((2, 2, 1, 1), 1), ((3, 2, 1), 1), ((4, 1, 1), 1), ((5, 1, 1, 1), 1)]


def markets(seed, trials):
    rng, vectors, samples, ends = random.Random(seed), 0, 0, Counter()
    for q, N in SHAPES:
        k, m = len(q), sum(q) - 1
        for law in ('free', 'inner', 'curve', 'plane'):
            for _ in range(trials):
                sites = [(rng.randrange(40000), rng.randrange(40000)) for _ in q]
                T = [buyer(law, k, rng, sites) for _ in range(m + N)]
                counts, low, total = Counter(), 0, 0
                samples += 1
                for S in combinations(range(m + N), m):
                    vectors += 1
                    values = [T[r] for r in S]
                    p = prices(values, q)
                    sets = [demand(v, p) for v in values]
                    assert balanced(sets, q)
                    assert sum(len(d) > 1 for d in sets) == k - 1
                    assert all(sets.count([j]) == q[j] - 1 for j in range(k))
                    picks = {r: demand(T[r], p) for r in range(m + N) if r not in S}
                    assert all(len(d) == 1 for d in picks.values())
                    counts[tuple(sum(d == [j] for d in picks.values()) for j in range(k))] += 1
                    if N > 1:
                        continue
                    (r, (j,)), = picks.items()
                    whole = welfare(T, q)
                    base = shift(q, 0, -1)
                    assert whole == T[r][j] + welfare(values, shift(q, j, -1))
                    assert whole - welfare(values, base) == T[r][j] - p[j]
                    total += T[r][j]
                    if q[0] >= k:
                        w = welfare(values, base)
                        small = [0] + [welfare(values, shift(shift(base, i, 1), 0, -1)) - w for i in range(1, k)]
                        assert clears(values, small, base)
                        assert not any(clears(values, shift(small, i, -1), base) for i in range(1, k))
                        assert all(a <= b for a, b in zip(small, p))
                        low += demand(T[r], small) != [0]
                assert sum(counts.values()) == comb(m + N, m)
                assert all(x == prod(comb(a - 1 + b, b) for a, b in zip(q, c)) for c, x in counts.items())
                if N == 1:
                    assert total == welfare(T, q)
                    if q[0] >= k:
                        Q = sum(q[1:])
                        assert Q + 1 <= low <= Q + k - 1
                        ends[q, low - Q] += 1
    print('markets', samples, 'price vectors', vectors, 'all balanced, all counts right')
    for (q, extra), x in sorted(ends.items()):
        print('  smallest prices, q', q, 'buyers who buy when left out: Q +', extra, 'in', x, 'markets')


def demand_law(a, m, M):
    return [Fr(comb(a - 1 + c, c) * comb(m - a + M - c, M - c), comb(m + M, M)) for c in range(M + 1)]


def halves():
    for m in range(1, 13):
        for M in range(1, 13):
            for a in range(1, m + 1):
                if 2 * a - 1 <= m + M:
                    marked = Fr(sum(comb(M, h) * comb(m, 2 * a - 1 - h) for h in range(a, 2 * a)), comb(m + M, 2 * a - 1))
                    law = demand_law(a, m, M)
                    assert sum(law) == 1 and sum(law[a:]) == marked
    for q in range(1, 41):
        s = []
        for m in range(q, 41):
            law = demand_law(q, m, m)
            assert sum(law[q:]) == Fr(1, 2)
            s.append(sum((q - c) * law[c] for c in range(q)))
        limit = Fr(q * comb(2 * q, q), 4 ** q)
        if q == 1:
            assert all(x == Fr(1, 2) == limit for x in s)
        else:
            assert all(x < y for x, y in zip(s, s[1:])) and s[-1] < limit
        if q in (1, 2, 5, 20):
            print('copies', q, 'guaranteed share: m=q %.4f, m=40 %.4f, every m %.4f' % (1 - s[0] / q, 1 - s[-1] / q, 1 - limit / q))
    print('probability 1/2 and the bounds for the share sold: right for all q <= m <= 40')


if __name__ == '__main__':
    table()
    markets(1, 6)
    halves()
