#!/usr/bin/env python3
"""Exact small tests of the statements of the chapter. Integers and fractions only, fixed seeds, standard library.
usage: small_cases.py

waiting   Theorem on the waiting time, three goods, a = (1,1,1) and (2,1,1): the mean number of lists needed, by a recursion
          over the counts of lists that meet each set of goods, against the mean of max G(K)/g(K), by integration of
          max x(K)/g(K) over the triangle; and the formula for two goods in the introduction.
hall      Hall's condition for random lists, two goods with one copy each, m = 2 and 3, any lists.
box       the same for lists with at most one element, copies a in {1,2}^2, m <= 5.
flow      mean size of a largest matching: two goods, one copy each, M = 3 lists.
quantile  prices of a sample, laws with atoms and lists, three goods, q = (1,1,1) and (2,1,1): the law of the prices
          against the Dirichlet mass of the polygon of possible demands; the rest is the chance that no highest prices exist.
core      mean value of the critical goods, three goods, q = (1,1,1), laws with atoms and lists.
Each line printed ends in ok, or the program stops with an error."""
import random
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod

SUBSETS3 = [frozenset(c) for k in range(1, 4) for c in combinations(range(3), k)]
SUBSETS2 = [frozenset(c) for k in range(0, 3) for c in combinations((1, 2), k)]


def simpson(f, a, b):
    """Integral of a polynomial of degree at most 3."""
    return (b - a) * (f(a) + 4 * f((a + b) / 2) + f(b)) / 6


def pieces(f, cuts, a, b):
    pts = sorted({a, b, *(c for c in cuts if a < c < b)})
    return sum((simpson(f, u, v) for u, v in zip(pts, pts[1:])), F(0))


def random_law(rng, kinds):
    w = [rng.randint(0, 5) for _ in kinds]
    if not sum(w):
        w[-1] = 1
    return {k: F(a, sum(w)) for k, a in zip(kinds, w)}


def matching(lists):
    """Largest number of the goods 1, 2 (one copy each) that go to different buyers who accept them."""
    one, two = [i for i, s in enumerate(lists) if 1 in s], [i for i, s in enumerate(lists) if 2 in s]
    if any(i != j for i in one for j in two):
        return 2
    return int(bool(one or two))


def hits(law, goods):
    return sum((p for s, p in law.items() if s & set(goods)), F(0))


def clip(poly, a, b, c):
    """Part of a convex polygon with a x + b y <= c."""
    out = []
    for P, Q in zip(poly, poly[1:] + poly[:1]):
        s, t = c - a * P[0] - b * P[1], c - a * Q[0] - b * Q[1]
        if s >= 0:
            out.append(P)
        if s * t < 0:
            r = s / (s - t)
            out.append((P[0] + r * (Q[0] - P[0]), P[1] + r * (Q[1] - P[1])))
    return out


def needed(phi, a, goods):
    """Mean number of lists until a can be served. State: for each K the number of lists that meet K, cut off at a(K)."""
    sets = [frozenset(c) for k in range(1, len(goods) + 1) for c in combinations(goods, k)]
    need = tuple(sum(a[j] for j in K) for K in sets)
    memo = {need: F(0)}

    def go(st):
        if st not in memo:
            stay, rest = F(0), F(1)
            for s, x in phi.items():
                t = tuple(min(c + bool(s & K), b) for c, K, b in zip(st, sets, need))
                if t == st:
                    stay += x
                else:
                    rest += x * go(t)
            memo[st] = rest / (1 - stay)
        return memo[st]
    return go((0,) * len(sets))


def mean_maximum(g, a):
    """E max G(K)/g(K) for three goods. G = R X with R of mean |a|, independent of X ~ Dirichlet(a), a = (1,1,1) or (2,1,1).
    The triangle is cut into the polygons on which each K attains the maximum; the integrand has degree at most 2."""
    total = F(0)
    lin = {K: [F(int(j in K)) / g[K] for j in range(3)] for K in g}          # coefficients of x0, x1, x2
    for K in g:
        poly = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]                    # coordinates x1, x2
        for H in g:
            if H != K and poly:
                d = [h - k for h, k in zip(lin[H], lin[K])]                  # lin[H] - lin[K] <= 0
                poly = clip(poly, d[1] - d[0], d[2] - d[0], -d[0])

        def f(P):
            x = (1 - P[0] - P[1], P[0], P[1])
            return sum(c * y for c, y in zip(lin[K], x)) * (2 if a == (1, 1, 1) else 6 * x[0])
        for A, B in zip(poly[1:], poly[2:]):
            O = poly[0]
            area = abs((A[0] - O[0]) * (B[1] - O[1]) - (A[1] - O[1]) * (B[0] - O[0])) / 2
            mid = [((P[0] + Q[0]) / 2, (P[1] + Q[1]) / 2) for P, Q in ((O, A), (A, B), (B, O))]
            total += area * sum(map(f, mid)) / 3
    return sum(a) * total


def waiting():
    rng = random.Random(21)
    kinds = [frozenset()] + SUBSETS3
    done = 0
    for trial in range(120):
        phi = {s: x for s, x in random_law(rng, kinds).items() if x}
        if trial < 10:                                # lists with one element: the coupon collector
            w = [rng.randint(1, 5) for _ in range(3)]
            phi = {frozenset({j}): F(x, sum(w)) for j, x in enumerate(w)}
        g = {K: hits(phi, K) for K in SUBSETS3}
        if min(g.values()) == 0:
            continue
        for a in ((1, 1, 1), (2, 1, 1)):
            assert needed(phi, a, range(3)) == mean_maximum(g, a), (phi, a)
            done += 1
    print(f'waiting: three goods, {done} cases, mean number of lists = mean of the maximum: ok')
    for _ in range(100):
        phi = {s: x for s, x in random_law(rng, SUBSETS2).items() if x}
        g1, g2, g = hits(phi, {1}), hits(phi, {2}), hits(phi, {1, 2})
        if g1 and g2:
            assert needed(phi, {1: 1, 2: 1}, (1, 2)) == 1 / g1 + 1 / g2 - 1 / g + phi.get(frozenset({1, 2}), 0) / g ** 2
    third = F(1, 3)
    print('waiting: two goods, formula of the example; lists {1}, {2}, {12} equally likely:',
          needed({frozenset({1}): third, frozenset({2}): third, frozenset({1, 2}): third}, {1: 1, 2: 1}, (1, 2)), ': ok')


def hall():
    rng = random.Random(11)
    for _ in range(200):
        law = random_law(rng, SUBSETS2)
        g1, g2, g = hits(law, {1}), hits(law, {2}), hits(law, {1, 2})
        for m in (2, 3):
            left = sum(prod(law[s] for s in S) for S in product(law, repeat=m) if matching(S) == 2)

            def inner(x):
                h = min(g2, g - x)          # g <= 1, so x + y <= 1 holds
                return 2 * h if m == 2 else 6 * ((1 - x) * h - h * h / 2)
            assert left == pieces(inner, [g - g2], F(0), g1), (law, m)
    print('hall: 200 laws of lists, m = 2 and 3, equality in all: ok')


def box_dirichlet(p, a, m):
    """Pr(X_1 <= p_1, X_2 <= p_2), X ~ Dirichlet(a_1, a_2, m+1-a_1-a_2), p_1+p_2 <= 1, by expanding (1-x-y)^(m-|a|)."""
    d = m - sum(a)
    const = F(factorial(m), factorial(a[0] - 1) * factorial(a[1] - 1) * factorial(d))
    tot = F(0)
    for i in range(d + 1):
        for k in range(d - i + 1):
            coef = factorial(d) // (factorial(i) * factorial(k) * factorial(d - i - k)) * (-1) ** (i + k)
            tot += coef * p[0] ** (a[0] + i) / (a[0] + i) * p[1] ** (a[1] + k) / (a[1] + k)
    return const * tot


def box():
    rng, done = random.Random(3), 0
    for _ in range(40):
        w = [rng.randint(1, 5) for _ in range(3)]
        p = [F(x, sum(w)) for x in w]
        if rng.random() < .5:                      # no empty list
            p = [F(w[0], w[0] + w[1]), F(w[1], w[0] + w[1]), F(0)]
        for a in product((1, 2), repeat=2):
            for m in range(sum(a), 6):
                left = sum((prod(p[i] for i in s) for s in product(range(3), repeat=m)
                            if s.count(0) >= a[0] and s.count(1) >= a[1]), F(0))
                assert left == box_dirichlet(p, a, m)
                done += 1
    print(f'box: lists of size at most one, {done} cases: ok')


def flow():
    rng = random.Random(12)
    for _ in range(200):
        law = random_law(rng, SUBSETS2)
        g1, g2, g = hits(law, {1}), hits(law, {2}), hits(law, {1, 2})
        left = sum(prod(law[s] for s in S) * matching(S) for S in product(law, repeat=3))

        def cut(x, y):
            return min(x + y, x + g2, y + g1, g)

        def inner(x):
            return pieces(lambda y: cut(x, y), [g2, g - x, g - g1, g1 + g2 - x], F(0), 1 - x)
        cuts = [g1, g - g2, 1 - g2, 1 - g + g1, 1 - g, 1 - g1 - g2, g1 + g2 - g]
        assert left == 3 * 2 * pieces(inner, cuts, F(0), F(1)), law
    print('flow: 200 laws of lists, three buyers, equality in all: ok')


def assign(vals, S, cap):
    state = {tuple(cap): 0}
    for r in S:
        new = {}
        for s, x in state.items():
            for j, v in vals[r].items():
                if s[j]:
                    t = s[:j] + (s[j] - 1,) + s[j + 1:]
                    if t not in new or new[t] < x + v:
                        new[t] = x + v
        state = new
    return next(iter(state.values())) if state else None


def sample_prices(vals, S, q):
    W = [assign(vals, S, tuple(a - (i == j) for i, a in enumerate(q))) for j in range(len(q))]
    return None if None in W else tuple(W[0] - w for w in W)


def polygon(low):
    """Corners, in the coordinates (x1, x2), of {x in the triangle: x(J) >= low(J)}; low is a function on sets."""
    ineq = []  # a1 x1 + a2 x2 <= b
    for J in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]:
        c = [int(j in J) for j in range(3)]      # c0 (1-x1-x2) + c1 x1 + c2 x2 >= low
        ineq.append((c[0] - c[1], c[0] - c[2], c[0] - low(J)))
    poly = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    for a, b, c in ineq:
        out = []
        for P, Q in zip(poly, poly[1:] + poly[:1]):
            fp, fq = c - a * P[0] - b * P[1], c - a * Q[0] - b * Q[1]
            if fp >= 0:
                out.append(P)
            if fp * fq < 0:
                t = fp / (fp - fq)
                out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
        poly = out
        if not poly:
            break
    return poly


def mass(poly, q):
    """Dirichlet(q) mass of a polygon, q = (1,1,1) or (2,1,1): density 2 or 6 x0; exact on triangles by the centroid."""
    tot = F(0)
    for A, B in zip(poly[1:], poly[2:]):
        O = poly[0]
        area = abs((A[0] - O[0]) * (B[1] - O[1]) - (A[1] - O[1]) * (B[0] - O[0])) / 2
        x0 = 1 - sum(P[0] + P[1] for P in (O, A, B)) / 3
        tot += area * (2 if q == (1, 1, 1) else 6 * x0)
    return tot


def quantile():
    rng = random.Random(5)
    subs = [c for k in range(1, 4) for c in combinations(range(3), k)]
    laws = seen = without = 0
    for trial in range(150):
        k = rng.randint(1, 5)
        vals = [{j: rng.randint(0, 3) for j in (rng.choice(subs) if trial % 2 else (0, 1, 2))} for _ in range(k)]
        w = [rng.randint(1, 5) for _ in range(k)]
        mu = [F(a, sum(w)) for a in w]
        for q in ((1, 1, 1), (2, 1, 1)):
            law = {}
            for S in product(range(k), repeat=sum(q) - 1):
                p = sample_prices(vals, S, q)
                law[p] = law.get(p, 0) + prod(mu[r] for r in S)
            for p, pr in law.items():
                if p is None:
                    demand = [set(v) for v in vals]
                    pr = 1 - pr                       # all samples with prices against P(phi)
                    without += 1
                else:
                    demand = [{j for j in v if v[j] - p[j] == max(v[i] - p[i] for i in v)} for v in vals]
                poly = polygon(lambda J: sum(m for m, d in zip(mu, demand) if d <= set(J)))
                assert pr == mass(poly, q), (vals, mu, q, p, pr, mass(poly, q))
                seen += 1
            laws += 1
    print(f'quantile: {laws} cases, {seen} price vectors (in {without} cases some samples have no prices), equality in all: ok')


def best(buyers, cap):
    """Largest total value of an assignment of all buyers with exactly cap[j] at each good, or None."""
    out = None
    slots = [j for j, c in enumerate(cap) for _ in range(c)]
    for order in set(permutations(slots)):
        if all(j in b for j, b in zip(order, buyers)):
            v = sum(b[j] for j, b in zip(order, buyers))
            out = v if out is None else max(out, v)
    return out


def prices(buyers, q):
    w = [best(buyers, tuple(c - (i == j) for i, c in enumerate(q))) for j in range(len(q))]
    return None if None in w else tuple(w[0] - x for x in w)


def core():
    rng = random.Random(13)
    q, some_missing = (1, 1, 1), 0
    for trial in range(150):
        k = rng.randint(1, 5)
        types = [{j: rng.randint(-2, 3) for j in rng.choice(SUBSETS3)} for _ in range(k)]
        w = [rng.randint(1, 5) for _ in types]
        mu = [F(a, sum(w)) for a in w]
        left = F(0)
        for U in product(range(k), repeat=3):
            lists = [frozenset(types[r]) for r in U]
            # critical goods: those in every tight set, provided that U can be assigned at all
            if any(sum(i <= J for i in lists) > len(J) for J in SUBSETS3):
                continue
            C = frozenset(range(3))
            for J in SUBSETS3:
                if sum(i <= J for i in lists) == len(J):
                    C &= J
            inside = [types[r] for r, i in zip(U, lists) if i <= C]
            if C:
                assert len(inside) == len(C)
                left += prod(mu[r] for r in U) * best(inside, tuple(int(j in C) for j in range(3)))
            some_missing += len(C) < 3
        right = F(0)
        for p in {prices([types[r] for r in S], q) for S in product(range(k), repeat=2)} - {None}:
            top = [max(t[j] - p[j] for j in t) for t in types]
            want = [{j for j in t if t[j] - p[j] == h} for t, h in zip(types, top)]
            poly = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
            for J in SUBSETS3[:-1]:
                low = sum(m for m, d in zip(mu, want) if d <= J)
                c = [int(j in J) for j in range(3)]
                poly = clip(poly, c[0] - c[1], c[0] - c[2], c[0] - low) if poly else poly
            base = sum(m * h for m, h in zip(mu, top))
            for A, B in zip(poly[1:], poly[2:]):
                O = poly[0]
                area = abs((A[0] - O[0]) * (B[1] - O[1]) - (A[1] - O[1]) * (B[0] - O[0])) / 2
                right += 2 * area * (base + sum(p[i + 1] * (O[i] + A[i] + B[i]) / 3 for i in range(2)))
        assert left == 3 * right, (types, mu, left, right)
    assert some_missing
    print('core: 150 populations with lists and atoms, equality in all: ok')


if __name__ == '__main__':
    waiting()
    hall()
    box()
    flow()
    quantile()
    core()
