"""Exact checks for the chapter on three thresholds for a random matching. Standard library only.

A. The equations at the vertex of degree 3 for E6, E7, E8, in the field of 2cos(pi/h). Used in the proof on Dynkin diagrams.
B. The two examples worked by hand and the row for K_4 of the table.
C. The signed sources: the law of the outcomes on K_4 and on its double cover, the 3-cube, at p = 1/8 equals the forced law
   and is nonnegative; at p = 1/8 + 1/50 a finite part of the cubic tree has a negative probability.
D. The construction from sources on the triangle at p = 1/4 and on K_4 at p = 1/9, by listing all choices.
Only A is used in a proof.
"""
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations, product


# A. polynomials in z = 2cos(alpha), lists of integer coefficients, lowest first
def mul(f, g):
    r = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            r[i + j] += a * b
    return r


def sub(f, g):
    n = max(len(f), len(g))
    return [a - b for a, b in zip(f + [0] * (n - len(f)), g + [0] * (n - len(g)))]


def add(f, g):
    return sub(f, [-b for b in g])


def rem(f, g):
    """Remainder and quotient by a monic g."""
    f, q = f[:], [0] * max(1, len(f) - len(g) + 1)
    for i in range(len(f) - len(g), -1, -1):
        q[i] = f[i + len(g) - 1]
        for j, b in enumerate(g):
            f[i + j] -= q[i] * b
    return f[:len(g) - 1], q


def sine(l):
    """S_l with sin((l+1)a) = S_l(2cos a) sin a"""
    a, b = [0], [1]
    for _ in range(l):
        a, b = b, sub([0] + b, a)
    return b


def cyclotomic(n):
    f = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            r, f = rem(f, cyclotomic(d))
            assert not any(r)
            while f[-1] == 0:
                f.pop()
    return f


def at_root(f, h):
    """f(z) for z = u + 1/u, u = exp(i pi/h) a primitive root of unity of order 2h: is it zero? Exact."""
    n = len(f) - 1
    total = [0] * (2 * n + 1)                      # u^n f(u + 1/u)
    for k, c in enumerate(f):
        power = [1]
        for _ in range(k):
            power = mul(power, [1, 0, 1])          # u^k (u + 1/u)^k
        for i, b in enumerate(power):
            total[i + n - k] += c * b
    r, _ = rem(total, cyclotomic(2 * h))
    return not any(r)


for name, arms, h in (('E6', (1, 2, 2), 12), ('E7', (1, 2, 3), 18), ('E8', (1, 2, 4), 30)):
    den = [1]
    for l in arms:
        den = mul(den, sine(l))
    num = [0]
    for i, l in enumerate(arms):
        term = sine(l - 1)
        for j, k in enumerate(arms):
            if j != i:
                term = mul(term, sine(k))
        num = add(num, term)
    assert at_root(sub(num, mul([0, 1], den)), h) and not at_root(den, h)
    print('A', name, 'arms', arms, 'h =', h, 'equation holds: True')


# B, C, D. graphs as lists of edges (a, b), a < b
def counts(edges):
    """number of matchings with k edges"""
    if not edges:
        return [1]
    (a, b), rest = edges[0], edges[1:]
    return add(counts(rest), [0] + counts([e for e in rest if a not in e and b not in e]))


def signed(edges, p):
    return sum((-1) ** k * c * p ** k for k, c in enumerate(counts(edges)))


def forced(edges, p):
    law = {}

    def go(i, chosen, used):
        if i == len(edges):
            law[frozenset(chosen)] = p ** len(chosen) * signed([e for e in edges if not used & set(e)], p)
            return
        go(i + 1, chosen, used)
        if not used & set(edges[i]):
            go(i + 1, chosen + [edges[i]], used | set(edges[i]))
    go(0, [], set())
    return law


TRIANGLE = [(0, 1), (0, 2), (1, 2)]
HEXAGON = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 5)]
PATH = [(0, 1), (1, 2), (2, 3)]
K4 = list(combinations(range(4), 2))
CUBE = [(a, a | 1 << i) for a in range(8) for i in range(3) if not a >> i & 1]
print('B matchings by size: triangle', counts(TRIANGLE), 'hexagon', counts(HEXAGON), 'path', counts(PATH), 'K_4', counts(K4))
print('B hexagon at 1/3: no edge has weight', signed(HEXAGON, Fr(1, 3)))
print('B hexagon at 1/4: least mass', min(forced(HEXAGON, Fr(1, 4)).values()))


def outcome_law(edges, s):
    """push the product of the signed sources forward to the outcomes"""
    at = defaultdict(list)
    for e in edges:
        at[e[0]].append(e)
        at[e[1]].append(e)
    law = {(frozenset(), frozenset()): Fr(1)}      # marks waiting for the other end, tests with outcome 1
    for v in sorted(at):
        new = defaultdict(Fr)
        for (wait, ones), x in law.items():
            passed = frozenset(e for e in wait if v not in e)
            new[passed, ones] += x * (1 - sum(s[v, e] for e in at[v]))
            for e in at[v]:
                if v == min(e):
                    new[passed | {e}, ones] += x * s[v, e]
                else:
                    new[passed, ones | {e} if e in wait else ones] += x * s[v, e]
        law = new
    result = defaultdict(Fr)
    for (_, ones), x in law.items():
        result[ones] += x
    return result


for name, edges in (('K_4', K4), ('3-cube', CUBE)):
    s = {(v, e): Fr(1, 2) if v == e[0] else Fr(1, 4) for e in edges for v in e}
    a, b = outcome_law(edges, s), forced(edges, Fr(1, 8))
    assert all(a.get(k, 0) == b.get(k, 0) for k in set(a) | set(b))
    assert min(b.values()) >= 0 and sum(b.values()) == 1
    none = min(1 - sum(x for (w, _), x in s.items() if w == v) for v in {w for w, _ in s})
    print('C', name, 'at 1/8: law of outcomes = forced law >= 0: True; least weight of no mark', none)
p, r, depth = Fr(1, 8) + Fr(1, 50), Fr(1), 0
while r > 0:
    r, depth = 1 - 2 * p / r, depth + 1
print('C p = 1/8 + 1/50: the ratio of a binary tree is negative at depth', depth)

for name, edges, n in (('triangle', TRIANGLE, 3), ('K_4', K4, 4)):
    near = [[w for w in range(n) if w != v] for v in range(n)]
    all_choices = list(product(*near))
    seen = {e: sum(c[e[0]] == e[1] and c[e[1]] == e[0] for c in all_choices) for e in edges}
    assert len(set(seen.values())) == 1
    print('D', name, 'mutual choice: each edge has probability', Fr(seen[edges[0]], len(all_choices)))
