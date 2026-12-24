"""Exact small checks for the chapter, in rational arithmetic (standard library, a few seconds). No proof uses them.
1 the five tables of three equal players at d = 1/5, 1/3, 1/2.  2 levelling: number of violations of P(s+e_i-e_j) <= P(s), s_i >= s_j,
for n = 2..5 at d = 1/3, just below it, at d = 1/2, and for one point per win without draws.  3 the factor for tournaments without draws:
violations for random strengths, and whether equality for equal players occurs exactly for a = b = 1, n = 3..6.
4 the three-player exchange: random log-concave laws for three players, and games with d^2 >= 4wl for four players.
5 football points: the table (4,2,2) and its neighbours.  6 the decimals of c_n and the draw probabilities in the text."""
import itertools, random
from collections import defaultdict
from fractions import Fraction as F
random.seed(2131)


def law(n, games):
    table = {(0,) * n: F(1)}
    for i, j, results in games:
        new = defaultdict(F)
        for s, c in table.items():
            for a, b, q in results:
                if q:
                    u = list(s); u[i] += a; u[j] += b
                    new[tuple(u)] += c * q
        table = new
    return table


def pair(mu):
    return [(a, len(mu) - 1 - a, q) for a, q in enumerate(mu)]


def robin(n, mu):
    return [(i, j, pair(mu)) for i, j in itertools.combinations(range(n), 2)]


def move(s, *steps):
    u = list(s)
    for i, e in steps:
        u[i] += e
    return tuple(u)


def draws(d):
    return ((1 - d) / 2, d, (1 - d) / 2)


for d in (F(1, 5), F(1, 3), F(1, 2)):
    t = law(3, robin(3, draws(d)))
    print('1 d =', d, *(f'{s}: {t[s]}' for s in ((4, 2, 0), (4, 1, 1), (3, 3, 0), (3, 2, 1), (2, 2, 2))))
for name, mu in (('d = 1/3', draws(F(1, 3))), ('d = 33/100', draws(F(33, 100))), ('d = 1/2', draws(F(1, 2))), ('no draws', (F(1, 2), F(1, 2)))):
    counts = []
    for n in (2, 3, 4, 5):
        t = law(n, robin(n, mu))
        # t runs over the possible less level tables; an impossible one cannot violate the inequality.
        counts.append(sum(c > t.get(move(s, (i, -1), (j, 1)), 0) for s, c in t.items()
                          for i, j in itertools.permutations(range(n), 2) if s[i] - 1 >= s[j] + 1))
    print('2', name, 'violations for n = 2..5:', *counts)


def newton(t, n):
    for s, c in t.items():
        for i, j in itertools.combinations(range(n), 2):
            q = t.get(move(s, (i, 1), (j, -1)), 0) * t.get(move(s, (i, -1), (j, 1)), 0)
            if q:
                a, b = min(s[i], n - 1 - s[j]), min(s[j], n - 1 - s[i])
                yield a, b, c * c - (1 + F(1, a)) * (1 + F(1, b)) * q


bad = 0
for _ in range(20):
    n = random.choice((4, 5))
    w = {e: F(random.randint(1, 30), 31) for e in itertools.combinations(range(n), 2)}
    bad += sum(x < 0 for _, _, x in newton(law(n, [(*e, pair((1 - p, p))) for e, p in w.items()]), n))
print('3 random strengths, violations:', bad)
print('3 equality exactly for a = b = 1, n = 3..6:',
      all((x == 0) == (a == b == 1) and x >= 0 for n in (3, 4, 5, 6) for a, b, x in newton(law(n, robin(n, (F(1, 2), F(1, 2)))), n)))


def exchange(t, n):
    bad = tests = 0
    for s, c in t.items():
        for i, j, k in itertools.product(range(n), repeat=3):
            if j in (i, k):
                continue
            left = c * t.get(move(s, (j, -2), (i, 1), (k, 1)), 0)
            if left:
                tests += 1
                bad += left > t.get(move(s, (j, -1), (i, 1)), 0) * t.get(move(s, (j, -1), (k, 1)), 0)
    return tests, bad


def concave(m):
    ratio, u = F(random.randint(1, 60), 10), [F(1)]
    for _ in range(m):
        u.append(u[-1] * ratio)
        ratio *= F(random.randint(1, 10), 10)
    return [x / sum(u) for x in u]


def split():
    p, q = (F(random.randint(1, 20), 21) for _ in range(2))
    return ((1 - p) * (1 - q), p * (1 - q) + q * (1 - p), p * q)


r = [exchange(law(3, [(i, j, pair(concave(random.randint(1, 4)))) for i, j in itertools.combinations(range(3), 2)]), 3) for _ in range(60)]
print('4 three players, log-concave laws: tests', sum(x for x, _ in r), 'violations', sum(y for _, y in r))
r = [exchange(law(4, [(i, j, pair(split())) for i, j in itertools.combinations(range(4), 2)]), 4) for _ in range(15)]
print('4 four players, d^2 >= 4wl: tests', sum(x for x, _ in r), 'violations', sum(y for _, y in r))
t = law(3, [(i, j, [(3, 0, F(1, 3)), (1, 1, F(1, 3)), (0, 3, F(1, 3))]) for i, j in itertools.combinations(range(3), 2)])
print('5 football:', *(f'{s}: {t.get(s, 0)}' for s in ((4, 3, 1), (4, 2, 2), (4, 1, 3))))
for n in (3, 4, 5, 6):
    def G(v):
        f, e = F(1), v * v
        for _ in range(n - 2):
            f, e = 2 * f + v * e, v * v * f + (1 + 2 * v) * e
        return (1 + v) ** (2 * (n - 2)) - f
    lo = next(k for k in range(10000) if G(F(k + 1, 10000)) > 0)
    print('6 n =', n, 'c_n in', (lo / 10000, (lo + 1) / 10000), 'draw probability from', round(lo / (20000 + lo), 4))
