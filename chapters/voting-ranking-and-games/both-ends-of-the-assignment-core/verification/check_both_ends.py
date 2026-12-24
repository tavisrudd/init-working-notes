#!/usr/bin/env python3
"""Exact checks for the chapter on both ends of the assignment core. Integers and rationals, standard library only.

1. The market with two buyers and three goods in the introduction.
2. Random integer cost matrices: Lemma lem:step for random subsidy speeds, Lemmas lem:prices and lem:joins.
3. Proposition prop:atom: the closed forms of Q_2, Q_3, Q_4 for every n > m, and the total probability of all forests.
4. The remark after Theorem thm:which-row: the conditional means of mu.

Part 3 proves an identity of rational functions. Every term of the integral is a constant over a product of linear factors in n.
The difference of the two sides, times all distinct linear factors, is a polynomial in n of known degree bound. It is
evaluated at more points than this bound, and all values are 0.

Replay: python3 check_both_ends.py ; the output must equal check_both_ends.txt.
"""
import random
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial


def least(c, rows, goods):
    """Least cost and best matching of the given buyers with the given goods."""
    best, goods_used = min((sum(c[i][j] for i, j in zip(rows, g)), g) for g in permutations(goods, len(rows)))
    return best, dict(zip(rows, goods_used))


def ends(c, rows, n):
    """Matching, lowest outlays, lowest prices, highest prices."""
    C, pi = least(c, rows, range(n))
    u = {i: C - least(c, [h for h in rows if h != i], range(n))[0] for i in rows}
    p, P = [0] * n, [0] * n
    for i in rows:
        p[pi[i]] = u[i] - c[i][pi[i]]
        P[pi[i]] = least(c, rows, [g for g in range(n) if g != pi[i]])[0] - C
    return pi, u, p, P


# 1. The market of the introduction.
c = [[2, 5, 9], [3, 8, 7]]
pi, u, p, P = ends(c, [0, 1], 3)
assert (pi, u, p, P) == ({0: 1, 1: 0}, {0: 5, 1: 6}, [3, 0, 0], [4, 1, 0])
assert ends(c, [0], 3)[3] == [3, 0, 0] and ends(c, [1], 3)[3] == [4, 0, 0]
assert ends([[2, 5, 8]], [0], 3)[3] == [3, 0, 0]
print('1. market of the introduction: lowest prices 3, 0, 0; highest prices 4, 1, 0; one buyer alone 3, 0, 0 or 4, 0, 0')

# 2. The deterministic lemmas.
rng, done = random.Random(3), 0
for m, n, repeats in [(2, 3, 200), (2, 4, 100), (3, 4, 150), (3, 5, 50), (4, 5, 15)]:
    for _ in range(repeats):
        c = [[rng.randrange(1, 10 ** 9) for _ in range(n)] for _ in range(m)]
        rows = list(range(m))
        pi, u, p, P = ends(c, rows, n)
        sold = set(pi.values())
        O = [j for j in range(n) if j not in sold]
        X = {i: min(c[i][j] for j in O) - u[i] for i in rows}
        for w in ([1] * n, [rng.randrange(1, 9) for _ in range(n)]):
            mu, k = min((F(c[i][j] - u[i], w[j]), i) for i in rows for j in O)
            c1 = [[c[i][j] - (w[j] * mu if j in O else 0) for j in range(n)] for i in rows]
            rest = [i for i in rows if i != k]
            assert min(c1[i][j] for i in rest for j in range(n)) > 0
            pi1, _, _, P1 = ends(c1, rest, n)
            lost = sold - set(pi1.values())
            assert set(pi1.values()) < sold and len(lost) == 1
            a = lost.pop()
            assert p[a] == 0 and least(c1, rest, range(n))[0] == least(c, rest, range(n))[0]
            if w == [1] * n:
                assert P[a] == mu and all(P1[j] == (P[j] - mu if j in sold else 0) for j in range(n))
        d = {(i, h): 0 if i == h else c[i][pi[h]] - c[i][pi[i]] + p[pi[h]] - p[pi[i]] for i in rows for h in rows}
        assert min(d.values()) >= 0
        for x, i, h in product(rows, repeat=3):
            d[i, h] = min(d[i, h], d[i, x] + d[x, h])
        for k in rows:
            before = ends(c, [i for i in rows if i != k], n)[3]
            for i in rows:
                assert before[pi[i]] == p[pi[i]] + min([d[i, k]] + [X[h] + d[i, h] for h in rows if h != k])
            assert before[pi[k]] == p[pi[k]] and all(before[j] == 0 for j in O)
        done += 1
print('2. first event at equal and unequal speeds, prices after it, and a buyer joining: exact on', done, 'random integer markets')


# 3. The probability of one chain. A function is a dictionary {exponent vector in the gaps of the sorted outlays: coefficient}.
def mul(f, g):
    out = {}
    for x, a in f.items():
        for y, b in g.items():
            key = tuple(s + t for s, t in zip(x, y))
            out[key] = out.get(key, 0) + a * b
    return out


def add(f, g):
    out = dict(f)
    for key, a in g.items():
        out[key] = out.get(key, 0) + a
    return out


def weights(m):
    """H at the sorted outlays, where H(y) is the integral of h(x) = exp(-sum_i (u_i - x)^+) over 0 < x < y; and h(0)."""
    U = [tuple(int(i <= l) for i in range(m)) for l in range(m)]
    H, acc = [], {}
    for l in range(m):
        base = tuple(-sum(U[k][i] for k in range(l, m)) for i in range(m))
        high = tuple(b + (m - l) * x for b, x in zip(base, U[l]))
        low = tuple(b + (m - l) * x for b, x in zip(base, U[l - 1])) if l else base
        acc = add(acc, add({high: F(1, m - l)}, {low: F(-1, m - l)}))
        H.append(acc)
    return H, {tuple(-sum(U[k][i] for k in range(m)) for i in range(m)): F(1)}


def chain(m):
    H, _ = weights(m)
    total = {}
    for v in permutations(range(m)):
        t = {(0,) * m: F(1)}
        for x, y in zip(v, v[1:]):
            t = mul(t, H[min(x, y)])
        total = add(total, t)
    return total


def forests(m):
    H, h0 = weights(m)
    total = {}
    for parent in product(range(-1, m), repeat=m):
        def rooted(i):
            for _ in range(m + 1):
                if i < 0:
                    return True
                i = parent[i]
            return False
        if not all(rooted(i) for i in range(m)):
            continue
        t = {(0,) * m: F(1)}
        for _ in range(parent.count(-1) - 1):
            t = mul(t, h0)
        for i, x in enumerate(parent):
            if x >= 0:
                t = mul(t, H[min(i, x)])
        total = add(total, t)
    return total


def value(f, m, n):
    """n!/(n-m)! times the integral of h(0)^(n-m+1) f over all outlays; the sum over orders of the outlays gives m!."""
    total = F(0)
    for e, a in f.items():
        for i in range(m):
            a /= (n - m + 1) * (m - i) - e[i]
        total += a
    return total * factorial(m) * factorial(n) / factorial(n - m)


closed = {
    2: (lambda n: F(1, n), 1),
    3: (lambda n: F(2 * (3 * n - 2), 3 * n ** 2 * (n - 1)), 3),
    4: (lambda n: F(66 * n ** 3 - 200 * n ** 2 + 179 * n - 54, 12 * n ** 3 * (n - 1) ** 2 * (n - 2)), 6),
}
for m, (Q, degree) in closed.items():
    f = chain(m)
    # Numerator degree: at most m from n!/(n-m)!, plus the distinct linear factors, plus the denominator of the closed form,
    # plus 3 for its numerator.
    bound = m + sum(len({e[i] for e in f}) for i in range(m)) + degree + 3
    assert all(value(f, m, n) == Q(n) for n in range(m + 1, m + bound + 3))
    all_forests = forests(m)
    assert all(value(all_forests, m, n) == 1 for n in range(m + 1, m + 4))
    print(f'3. m = {m}: closed form of Q_m holds at {bound + 2} values of n, degree bound {bound}; all forests have total probability 1')

# 4. Conditional means of mu, rates r = (1,1), s = (1,2,4).
s, means = (1, 2, 4), []
for b in range(3):
    others = [j for j in range(3) if j != b]
    means.append(sum(F(s[a], sum(s) - s[b]) / (2 * s[3 - a - b]) for a in others))
assert means == [F(5, 24), F(17, 40), F(5, 12)]
print('4. conditional means of mu:', ', '.join(map(str, means)))
print('all checks passed')
