"""Exact checks of the examples in this chapter. Standard library only.

1 eight units: the seven rows are pairwise balanced; ten splits beat all 36 balanced
  re-draws in the example with five responders; the recipe with the seven rows, over all
  permutations of the units, is valid for the response rates and for one statistic without ties.
2 four units: the largest set of pairwise balanced splits; the rule of "Balanced against
  each other is not enough"; the p-values of a linear statistic with four re-draws.
3 nine units in three arms and 25 units in five arms: the listed assignments are pairwise balanced,
  and the largest pairwise balanced set for nine units.
4 seven units, three treated: the seven sets, and the largest clique.
5 the graph on the integers mod 13: clique number, independence number, and validity of the
  re-draws that look at the statistic, for 3000 random statistics, most of them with ties.
6 the recipe for an experiment already run has the same law as the recipe before it, four units.
7 two-valued statistics on four points.
8 balanced re-draws: the eigenvalues of the balance relation for all n up to 200 divisible by 4;
  the table of bounds at level 0.05, with rounding; the first n where the second bound is smaller.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial
import random


def clique_number(points, adjacent):
    best = 0

    def grow(size, rest):
        nonlocal best
        best = max(best, size)
        for i, x in enumerate(rest):
            if size + len(rest) - i <= best:
                return
            grow(size + 1, [y for y in rest[i + 1:] if adjacent(x, y)])
    grow(0, list(points))
    return best


def splits(n):
    return [frozenset(c) for c in combinations(range(n), n // 2)]


# 1
rows = ["TCTCTCTC", "TTCCTTCC", "TCCTTCCT", "TTTTCCCC", "TCTCCTCT", "TTCCCCTT", "TCCTCTTC"]
rows = [frozenset(i for i, a in enumerate(r) if a == "T") for r in rows]
assert all(len(r) == 4 for r in rows) and all(len(a & b) == 2 for a, b in combinations(rows, 2))
E = splits(8)
near = {x: [y for y in E if len(x & y) == 2] for x in E}
assert {len(v) for v in near.values()} == {36}
rate = {x: abs(F(len([u for u in x if u < 5]), 4) - F(5 - len([u for u in x if u < 5]), 4)) for x in E}
top = [x for x in E if all(rate[x] > rate[y] for y in near[x])]
assert len(E) == 70 and len(top) == 10 and {rate[x] for x in top} == {F(3, 4)}
assert max(rate[y] for x in top for y in near[x]) == F(1, 4)
print("eight units: 7 rows balanced, 70 splits, 36 re-draws each,", len(top), "splits on top")
# The recipe: a uniform permutation of the units, then a uniform row as the data. All 8! permutations.
def law(T):
    count = [0] * 8
    for g in permutations(range(8)):
        v = [T[sum(1 << g[u] for u in r)] for r in rows]
        for s in v:
            count[sum(t >= s for t in v)] += 1
    return [F(sum(count[:c + 1]), 7 * factorial(8)) for c in range(1, 8)]


code = lambda x: sum(1 << u for u in x)
random.seed(1)
order = random.sample(range(70), 70)
p = law({code(x): rate[x] for x in E})
assert p[0] == F(1, 7) and all(p[c - 1] <= F(c, 7) for c in range(1, 8))
assert law({code(x): t for x, t in zip(E, order)}) == [F(c, 7) for c in range(1, 8)]
print("eight units: test from the seven rows, response rates and one statistic without ties: valid at every level")

# 2
E = E4 = splits(4)
adj = lambda x, y: len(x & y) == 1
assert clique_number(E, adj) == 3
beaten = 0
for x in E:
    redraws = [y for y in E if 0 in y and adj(x, y)]
    assert len(redraws) == 2 and adj(*redraws)
    beaten += all((0 not in x) > (0 not in y) for y in redraws)
assert F(beaten, 6) == F(1, 2)
y = [7, 3, 2, -1]
T = {x: sum(v if u in x else -v for u, v in enumerate(y)) for x in E}
p = sorted(F(1 + sum(T[z] >= T[x] for z in E if adj(x, z)), 5) for x in E)
assert p == [F(1, 5), F(2, 5), F(3, 5), F(3, 5), F(4, 5), F(1)]
print("four units: clique number 3, revealing rule 1/2, p-values", *p)


# 3
def balanced(q):
    return lambda x, y: len(set(zip(x, y))) == q * q


for q in (3, 5):
    cells = [(i, j) for i in range(q) for j in range(q)]
    fam = [tuple(j for i, j in cells)] + [tuple((i + c * j) % q for i, j in cells) for c in range(q)]
    assert len(fam) == q + 1 and all(balanced(q)(a, b) for a, b in combinations(fam, 2))
q3 = set(permutations((0, 0, 0, 1, 1, 1, 2, 2, 2)))
base = (0, 0, 0, 1, 1, 1, 2, 2, 2)
print("nine units:", len(q3), "assignments, largest balanced set",
      1 + clique_number(sorted(x for x in q3 if balanced(3)(base, x)), balanced(3)))

# 4
fano = [{1, 2, 4}, {2, 3, 5}, {3, 4, 6}, {4, 5, 7}, {5, 6, 1}, {6, 7, 2}, {7, 1, 3}]
assert all(len(a & b) == 1 for a, b in combinations(fano, 2))
triples = [frozenset(c) for c in combinations(range(1, 8), 3)]
print("seven units: largest set of triples with overlap one", clique_number(triples, lambda a, b: len(a & b) == 1))

# 5
step = {1, 5, 8, 12}
adj = lambda x, y: (x - y) % 13 in step
print("integers mod 13: clique number", clique_number(range(13), adj),
      "independence number", clique_number(range(13), lambda x, y: not adj(x, y)))
for _ in range(3000):
    T = [random.randrange(random.choice((2, 4, 13))) for _ in range(13)]
    count = [0] * 4
    for x in range(13):
        best = max(T[(x + d) % 13] for d in step)
        count[3 if best >= T[x] else 1] += 1
    assert F(count[1], 13) < F(1, 3)
print("integers mod 13: re-draws that look at the statistic valid for 3000 random statistics")

# 6
for n, rs in ((4, [{0, 1}, {0, 2}, {0, 3}]), ):
    before, after = {}, {}
    perms = list(permutations(range(n)))
    image = lambda g, r: frozenset(g[u] for u in r)
    for g in perms:
        for r in range(3):
            key = (image(g, rs[r]), frozenset(image(g, h) for h in rs))
            before[key] = before.get(key, 0) + F(1, 3 * len(perms))
    for x in E4:
        for r in range(3):
            fit = [g for g in perms if image(g, rs[r]) == x]
            for g in fit:
                key = (x, frozenset(image(g, h) for h in rs))
                after[key] = after.get(key, 0) + F(1, 6 * 3 * len(fit))
    assert before == after
print("four units: the two forms of the recipe have the same law")

# 7
for m in range(16):
    assert F(sum(m >> x & 1 and not m >> y & 1 for x in range(4) for y in range(4) if x != y), 12) <= F(1, 3)
assert F(sum(x > y for x in range(4) for y in range(4) if x != y), 12) == F(1, 2)
print("four points: two-valued statistics at most 1/3, a statistic without ties 1/2")

# 8
for k in range(2, 101, 2):
    n, d = 2 * k, comb(k, k // 2) ** 2
    phi = [F(sum((-1) ** h * comb(j, h) * (comb(k - j, k // 2 - h) if h <= k // 2 else 0) ** 2
                 for h in range(j + 1)), d) for j in range(k + 1)]
    assert phi[0] == 1 and phi[2] == F(-1, n - 2) and all(abs(p) <= F(1, n - 2) for p in phi[1:])
first = lambda n, a: 2 * a * F(n - 2, n - 1) + F(1, n - 1)
old = lambda n, a: 2 * a * F(n - 2, n - 1) + F(2, n - 1)


def second(n, a):  # a + delta_n(a), rounded down to a multiple of 2^-40
    lo, hi = 0, 3 << 40
    while hi - lo > 1:
        mid = (lo + hi) // 2
        x = F(mid, 1 << 40)
        lo, hi = (mid, hi) if 4 * (n - 2) ** 2 * x ** 3 <= 27 * (a + 2 * x / 3) else (lo, mid)
    return a + F(lo, 1 << 40)


level = F(1, 20)
for n in (24, 100, 1000):
    lo, hi = 0, 1 << 30
    while hi - lo > 1:
        mid = (lo + hi) // 2
        a = F(mid, 1 << 30)
        lo, hi = (mid, hi) if min(first(n, a), second(n, a)) <= level else (lo, mid)
    print(f"n={n}: {float(old(n, level)):.3f} {float(first(n, level)):.3f} {float(second(n, level)):.3f}, needed {lo / 2 ** 30:.4f}")
print("second bound smaller at 0.05 from n =", min(n for n in range(8, 400, 4) if second(n, level) < first(n, level)))
assert all(second(n, level) < first(n, level) for n in range(48, 2001, 4))
print("all checks passed")
