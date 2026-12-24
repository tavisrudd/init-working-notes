#!/usr/bin/env python3
"""Exact checks for the chapter on refreshed sample prices.  Integers and rationals, standard library, a few seconds.

1. The table of the introduction: values 2, 4, 6, one sample buyer, two arrivals.
2. For random sets of s+M buyers with integer values, over all orders of arrival and all random subsets: the law of the vector
   (J_1..J_M) of named goods, the value and the revenue of refreshed prices.  Prices are differences of optimal values of the
   subset alone, and the favourite is found by comparing utilities.  The program also checks that the buyers are generic.
   If s+1 >= Q: the law is the product law with q_j/(s+1), and value and revenue equal sum phi_j V_j(s+1) and sum phi_j P_j(s+1).
   If s+1 < Q: value and revenue are at least these sums.
3. phi >= 1-1/e for 1 <= a <= m <= 60, where phi = E min(a, Bin(m, a/m))/a.
4. Rational enclosures of c_n = n sum_k (-1)^(k+1) C(n,k) log(k+1).
Replay: python3 check_refreshed.py; the output must equal check_refreshed.txt"""
import random
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def best(vals, q):
    """largest total value of an assignment of buyers to copies; buyers may stay out"""
    state = {tuple(q): 0}
    for v in vals:
        new = dict(state)
        for st, w in state.items():
            for j, c in enumerate(st):
                if c:
                    k = less(st, j)
                    new[k] = max(new.get(k, 0), w + v[j])
        state = new
    return max(state.values())


def less(q, j):
    return tuple(c - (i == j) for i, c in enumerate(q))


def binom_share(a, m, x):
    return sum(min(a, k) * comb(m, k) * x ** k * (1 - x) ** (m - k) for k in range(m + 1)) / a


def table():
    rows = []
    for a, b, c in sorted(permutations((2, 4, 6))):
        fixed = b if b > a else c if c > a else 0
        fresh = F(b) if b > a else F(c * ((c > a) + (c > b)), 2)
        rows.append((fixed, fresh, max(b, c)))
    print('table (fixed, refreshed, best):', ' '.join('(%s, %s, %s)' % r for r in rows))
    means = [sum(F(r[i]) for r in rows) / 6 for i in range(3)]
    assert means == [F(11, 3), 4, F(16, 3)]
    print('means', *means)


def market(q, s, M, rng):
    n, N = len(q), s + M
    R = [tuple(rng.randrange(1, 10 ** 6) for _ in q) for _ in range(N)]
    name = {}
    for A in combinations(range(N), s):
        S = [R[a] for a in A]
        w = best(S, q)
        p = [w - best(S, less(q, j)) for j in range(n)]
        for r in set(range(N)) - set(A):
            u = [0] + [R[r][j] - p[j] for j in range(n)]
            assert u.count(max(u)) == 1
            j = u.index(max(u))
            name[A, r] = j, (p[j - 1] if j else 0)
    value = money = F(0)
    law, orders = Counter(), 0
    for o in permutations(range(N)):
        if any(o[i] > o[i + 1] for i in range(s - 1)):
            continue                                       # the sample is a set
        orders += 1
        runs = {(): F(1)}
        for i in range(M):
            r, subsets = o[s + i], list(combinations(sorted(o[:s + i]), s))
            new = Counter()
            for A in subsets:
                j, pay = name[A, r]
                for past, w in runs.items():
                    w = w / len(subsets)
                    if j and past.count(j) < q[j - 1]:
                        value += w * R[r][j - 1]
                        money += w * pay
                    new[past + (j,)] += w
            runs = new
        for past, w in runs.items():
            law[past] += w
    value, money = value / orders, money / orders
    # V_j and P_j: holders found by leaving a buyer out, payments as losses of the others
    V, P, subs = [F(0)] * n, [F(0)] * n, list(combinations(range(N), s + 1))
    for U in subs:
        total, count = best([R[r] for r in U], q), [0] * n
        for r in U:
            rest = [R[t] for t in U if t != r]
            held = [j for j in range(n) if R[r][j] + best(rest, less(q, j)) == total]
            assert len(held) <= 1 and (best(rest, q) < total) == bool(held)
            for j in held:
                count[j] += 1
                V[j] += F(R[r][j], len(subs))
                P[j] += F(best(rest, q) - (total - R[r][j]), len(subs))
        assert all(c <= min(a, s + 1) for c, a in zip(count, q)) and (s + 1 < sum(q) or count == list(q))
    a = [min(c, s + 1) for c in q]
    phi = [binom_share(c, M, F(c, s + 1)) for c in a]
    low, low_money = sum(f * v for f, v in zip(phi, V)), sum(f * v for f, v in zip(phi, P))
    if s + 1 >= sum(q):
        x = [1 - F(sum(q), s + 1)] + [F(c, s + 1) for c in q]
        assert all(F(law[w], orders) == prod(x[j] for j in w) for w in product(range(n + 1), repeat=M))
        assert value == low and money == low_money
        return 'product law and both identities hold'
    assert value >= low and money >= low_money
    return 'both bounds hold'


def ln(k):
    """rational enclosure of log k from 2 artanh((k-1)/(k+1))"""
    z = F(k - 1, k + 1)
    lo = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(60))
    return lo, lo + 2 * z ** 121 / (121 * (1 - z * z))


table()
rng = random.Random(7)
for q, s, M in [((1,), 0, 1), ((1,), 1, 3), ((1,), 2, 3), ((1, 1), 1, 2), ((1, 1), 2, 3), ((1, 1), 3, 2), ((2, 1), 2, 3), ((2, 1), 3, 3),
                ((1, 1, 1), 2, 3), ((1, 1), 0, 1), ((1, 1, 1), 1, 2), ((3, 1), 1, 2), ((2, 1, 1), 2, 3), ((2, 2), 2, 3)]:
    found = {market(q, s, M, rng) for _ in range(3)}
    assert len(found) == 1
    print('q', q, 's', s, 'M', M, 'three sets of buyers:', *found)
above = sum(F((-1) ** k, factorial(k)) for k in range(31))   # above 1/e, by less than 1/31!
assert all(binom_share(a, m, F(a, m)) >= 1 - above + F(1, 10 ** 30) for m in range(1, 61) for a in range(1, m + 1))
print('phi >= 1-1/e for 1 <= a <= m <= 60')
for n in (1, 2, 3, 4, 5, 8):
    ends = [n * sum((-1) ** (k + 1) * comb(n, k) * ln(k + 1)[(k + 1 + side) % 2] for k in range(1, n + 1)) for side in (0, 1)]
    assert ends[0] < ends[1] and (ends[0] > F(1, 2) if n <= 3 else ends[1] < F(1, 2))
    print('c_%d in [%.6f, %.6f]' % (n, *map(float, ends)))
print('all checks passed')
