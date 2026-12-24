"""Exact checks for the chapter on the core of a random assignment market. Integers and rationals only, fixed seed.

1. Pathwise: on random integer cost matrices with n > m, all prices and outlays are computed from least costs by enumeration
   and compared with the subsidy process: departure times are the seller-optimal prices, the least outlay formula, the least
   cost of each market left, and min (U_i - u_i) = least price of a sold good.
2. The numbers of the worked example.
3. Laws: means under the release process are computed by enumeration of all orders and draws, for unequal rational rates.
   Independent relations between the two ends and between markets of different size must then hold exactly:
   a. the mean least cost, summed over buyers who join one at a time, does not depend on their order;
   b. for n = m it does not change when buyers and goods are exchanged;
   c. E C(without good j) - E C, from the buyer end, is the mean seller-optimal price of good j, from the seller end;
   d. P(S = A) and E[u_i; S = A] from the market with the goods A only agree with size-biased draws;
   e. the Laplace transform of sum r_i u_i agrees with serial dictatorship;
   f. for equal good rates one more good saves (1/(n+1)) sum E u_i on average.
4. Unit rates: the closed formulas for E C and for the mean width against the enumeration, and the table of the introduction.

Replay: python3 check_core.py    Standard library, about one second. The program stops with an error if a check fails.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
import random

random.seed(20261223)


def least(c, rows, cols):
    """least cost of the given buyers with the given goods, and the matching"""
    return min((sum(c[i][j] for i, j in zip(rows, p)), p) for p in permutations(cols, len(rows)))


def ends(c, rows, n):
    """least cost, matching, smallest outlays, largest prices, largest outlays"""
    goods = range(n)
    C, p = least(c, rows, goods)
    u = {i: C - least(c, [k for k in rows if k != i], goods)[0] for i in rows}
    P = [least(c, rows, [g for g in goods if g != j])[0] - C for j in goods]
    U = {i: min(c[i][j] + P[j] for j in goods) for i in rows}
    return C, dict(zip(rows, p)), u, P, U


def explore(c, n):
    c = [row[:] for row in c]
    rows, T, steps, costs = list(range(len(c))), 0, [], []
    while rows:
        C, match, u, P, U = ends(c, rows, n)
        S = set(match.values())
        mu, k = min((c[i][j] - u[i], i) for i in rows for j in range(n) if j not in S)
        assert mu > 0 and mu == min(P[j] for j in S) == min(U[i] - u[i] for i in rows)
        for i in rows:
            for j in range(n):
                if j not in S:
                    c[i][j] -= mu
        rows.remove(k)
        T += mu
        after = set(least(c, rows, range(n))[1])
        assert after < S and len(after) == len(S) - 1
        steps.append((k, (S - after).pop(), T))
        costs.append(C)
    return steps, costs + [0]


count = 0
for m, n, trials in ((1, 2, 40), (2, 3, 60), (2, 4, 60), (3, 4, 60), (3, 5, 40), (4, 5, 15)):
    for _ in range(trials):
        c = [[random.randint(1, 10 ** 9) for _ in range(n)] for _ in range(m)]
        C, match, u, P, U = ends(c, list(range(m)), n)
        steps, costs = explore(c, n)
        assert {a for _, a, _ in steps} == set(match.values())
        for l, (k, a, T) in enumerate(steps):
            assert P[a] == T and U[k] == T + costs[l] - costs[l + 1]
            assert costs[l] == least(c, [q for q, _, _ in steps[l:]], range(n))[0]
        assert sum(U.values()) - sum(P) == C
        count += 1
print(f"1. subsidy process = seller-optimal point on {count} random integer markets")

c = [[2, 5, 9], [3, 8, 7]]
C, match, u, P, U = ends(c, [0, 1], 3)
assert (C, match, u, P, U) == (8, {0: 1, 1: 0}, {0: 5, 1: 6}, [4, 1, 0], {0: 6, 1: 7})
assert explore(c, 3)[0] == [(1, 1, 1), (0, 0, 4)]
print("2. worked example: least cost 8, outlays 5, 6 and 6, 7, prices 4, 1, 0; buyer 2 leaves at 1, buyer 1 at 4")


def orders(w, q):
    """size-biased draws without replacement: (sequence of q indices, probability)"""
    for g in permutations(range(len(w)), q):
        left, p = sum(w), F(1)
        for j in g:
            p *= F(w[j]) / left
            left -= w[j]
        yield g, p


def release(r, s, q):
    """(probability, departing buyers, draws, rates of the waiting times) in the release process of order q"""
    for b, pb in orders(r, len(r)):
        for g, pg in orders(s, q):
            rates, present, active = [], sum(r), sum(s) - sum(s[j] for j in g)
            for l, i in enumerate(b):
                rates.append(F(present) * active)
                present -= r[i]
                if l < q:
                    active += s[g[q - 1 - l]]
            yield pb * pg, b, g, rates


def outlays(r, s):
    e = [F(0)] * len(r)
    for p, b, _, rates in release(r, s, len(r) - 1):
        t = F(0)
        for i, x in zip(b, rates):
            t += 1 / x
            e[i] += p * t
    return e


def prices(r, s):
    e = [F(0)] * len(s)
    for p, _, g, rates in release(r, s, len(r)):
        t = F(0)
        for j, x in zip(reversed(g), rates):
            t += 1 / x
            e[j] += p * t
    return e


def cost(r, s):
    return sum(outlays(r[:a], s)[a - 1] for a in range(1, len(r) + 1))


cases = [([1, 2, 5], [1, 2, 3, 7]), ([3, 1], [2, 2, 5]), ([1, 1, 6], [1, 4, 1, 9]), ([2, 3], [1, 2, 4, 4]), ([2, 3, 4], [1, 1, 1, 1])]
for r, s in cases:
    m, n, goods = len(r), len(s), range(len(s))
    EC = cost(r, s)
    assert all(cost(list(q), s) == EC for q in permutations(r))
    P = prices(r, s)
    assert all(cost(r, s[:j] + s[j + 1:]) - EC == P[j] for j in goods)
    for A in combinations(goods, m):
        sA, out = [s[j] for j in A], sum(s) - sum(s[j] for j in A)
        lhs, rhs = [F(0)] * (m + 1), [F(0)] * (m + 1)
        # market with the goods A only, weighted by exp(-out * sum r_i v_i)
        for p, b, _, rates in release(r, sA, m - 1):
            tilt, left = [], sum(r)
            for i, x in zip(b, rates):
                tilt.append(x + out * left)
                left -= r[i]
            w = p
            for x, y in zip(rates, tilt):
                w *= x / y
            lhs[m] += w
            t = F(0)
            for i, y in zip(b, tilt):
                t += 1 / y
                lhs[i] += w * t
        for b, pb in orders(r, m):
            for h, ph in orders(s, m):
                if set(h) != set(A):
                    continue
                rhs[m] += pb * ph
                t = F(0)
                for q in range(1, m + 1):
                    t += 1 / (F(sum(r[i] for i in b[q - 1:])) * (sum(s) - sum(s[j] for j in h[:m - q])))
                    rhs[b[q - 1]] += pb * ph * t
        assert lhs == rhs
    for eps in (F(1), F(1, 3), F(7)):
        left = F(0)
        for p, b, _, rates in release(r, s, m - 1):
            present = sum(r)
            for i, x in zip(b, rates):
                p *= x / (x + eps * present)
                present -= r[i]
            left += p
        right = F(0)
        for h, p in orders(s, m):
            rest = sum(s)
            for j in h:
                p *= F(rest) / (rest + eps)
                rest -= s[j]
            right += p
        assert left == right
for r, s in (([1, 2, 5], [2, 3, 4]), ([1, 7], [3, 5]), ([1, 1, 3], [2, 5, 9])):
    assert cost(r, s) == cost(s, r)
for r, n in (([1, 2, 5], 3), ([1, 2, 5], 4), ([3, 4], 2)):
    assert cost(r, [1] * n) - cost(r, [1] * (n + 1)) == sum(outlays(r, [1] * n)) / (n + 1)
print(f"3. relations a to f hold exactly for {len(cases)} choices of rates, b for 3 and f for 3 more")


def H(k):
    return sum(F(1, i) for i in range(1, k + 1))


def mean_cost(m, n):
    total, part = F(0), F(0)
    for a in range(1, m + 1):
        part += F(1, n - a + 1)
        total += part / a
    return total


for m in range(1, 5):
    for n in range(m, 6):
        one, all_ = [1] * m, [1] * n
        assert cost(one, all_) == mean_cost(m, n) and sum(outlays(one, all_)) == H(n) - H(n - m)
        if n > m:
            width = cost(one, all_) + sum(prices(one, all_)) - sum(outlays(one, all_))
            assert width == mean_cost(m, n) + F(1, n - m) - F(1, n)
print("4. mean cost and mean width for unit rates, m <= 4, n <= 5")
print("     m     n      E C       E W   E sum u   E sum P   E sum p")
for m in (1, 10, 100, 1000):
    for n in (m + 1, m + 2, 2 * m if m > 2 else 0):
        if n:
            x = [mean_cost(m, n), mean_cost(m, n) + F(1, n - m) - F(1, n), H(n) - H(n - m), H(n - 1) - H(n - m - 1)]
            x.append(x[2] - x[0])
            assert x[3] - x[4] == x[1]
            print(f"{m:6d}{n:6d}" + "".join(f"{float(v):9.3f} " for v in x))
print("all checks passed")
