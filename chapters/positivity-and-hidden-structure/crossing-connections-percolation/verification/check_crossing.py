"""Exact checks for the chapter on crossing connections.

1. The square: the factorised difference of parallel and crossing, for four arbitrary edge parameters, and the values at 1/2.
2. Small graphs, all parameters and all q > 0 at once: with w = p/(1-p) for each edge, right side minus left side of each inequality,
   times Z^2, is a polynomial in the w and q. All coefficients are computed. If none is negative, the inequality holds for that graph
   and all q > 0. The graph with the two diagonals has disjoint crossing paths and must show negative coefficients.
3. The product formula for hidden signs with five terminals on a graph that is not planar, at rational parameters.
4. The coefficients used for K_{2,3}, and the identities for the four-cycle.
All arithmetic is with integers or fractions. Run: uv run --no-project --with numpy==2.5.5 python check_crossing.py
"""
import itertools
from fractions import Fraction as Fr

import numpy as np


def join(part, u, v):
    a, b = part[u], part[v]
    return part if a == b else tuple(min(a, b) if x in (a, b) else x for x in part)


def states(n, edges):
    """Partition of the vertices for each set of open edges; bit e of the index is edge e."""
    out = [tuple(range(n))]
    for u, v in edges:
        out += [join(s, u, v) for s in out]
    return out


def joined(s, vertices):
    return len({s[v] for v in vertices}) == 1


# 1. The square with vertices 0,1,2,3 and edges 01, 12, 23, 30.
square = states(4, [(0, 1), (1, 2), (2, 3), (3, 0)])


def percolation(parameters, u, v):
    total = 0
    for k, s in enumerate(square):
        if s[u] == s[v]:
            weight = 1
            for e, p in enumerate(parameters):
                weight *= p if k >> e & 1 else 1 - p
            total += weight
    return total


# Both sides have degree at most 3 in each parameter, so the 4^4 grid proves the identity.
for a, b, c, d in itertools.product(range(4), repeat=4):
    pr = (a, b, c, d)
    left = percolation(pr, 0, 1) * percolation(pr, 2, 3) - percolation(pr, 0, 2) * percolation(pr, 1, 3)
    assert left == a * c * (1 - b) * (1 - d) * ((1 + b) * (1 + d) - (a + c) * b * d)
half = (Fr(1, 2),) * 4
print('square: identity holds; at 1/2 neighbours', percolation(half, 0, 1), 'opposite', percolation(half, 0, 2))


# 2. Coefficients. An indicator on {0,1}^m is a polynomial with exponents 0,1 in each w. It is evaluated at w = 0, 1, infinity in each
# variable, multiplied there, and interpolated back to exponents 0,1,2. These maps have integer entries.
def evaluate(x, m):
    for axis in range(m):
        x = np.moveaxis(x, axis, 0)
        x = np.moveaxis(np.stack([x[0], x[0] + x[1], x[1]]), 0, axis)
    return x


def interpolate(x, m):
    for axis in range(m):
        x = np.moveaxis(x, axis, 0)
        x = np.moveaxis(np.stack([x[0], x[1] - x[0] - x[2], x[2]]), 0, axis)
    return x


# Each row: larger side (two events), smaller side (two events). i,j,k,l = 0,1,2,3.
INEQUALITIES = [('parallel ij,kl', '01', '23', '02', '13'), ('parallel il,jk', '03', '12', '02', '13'),
                ('same side ij', '01', '0123', '012', '013'), ('same side jk', '12', '0123', '012', '123'),
                ('same side kl', '23', '0123', '023', '123'), ('same side li', '03', '0123', '013', '023'),
                ('opposite ik', '012', '023', '02', '0123'), ('opposite jl', '013', '123', '13', '0123')]


def coefficients(name, n, edges):
    m, table = len(edges), states(n, edges)
    count = [len(set(s)) for s in table]
    cache = {}

    def graded(event):
        if event not in cache:
            vertices, layers = [int(x) for x in event], {}
            for g in set(count):
                flat = np.array([count[k] == g and joined(s, vertices) for k, s in enumerate(table)], dtype=np.int64)
                if flat.any():
                    layers[g] = evaluate(flat.reshape((2,) * m), m)
            cache[event] = layers
        return cache[event]

    negative = {}
    for title, a, b, c, d in INEQUALITIES:
        total = {}
        for x, y, sign in ((a, b, 1), (c, d, -1)):
            for g, u in graded(x).items():
                for h, v in graded(y).items():
                    total[g + h] = total.get(g + h, 0) + sign * u * v
        negative[title] = sum(int((interpolate(t, m) < 0).sum()) for t in total.values())
    print(f'{name}: {n} vertices, {m} edges, negative coefficients', list(negative.values()))
    return negative


frame = [(0, 1), (1, 2), (2, 3), (3, 0)]
filled = [(0, 4), (1, 4), (2, 4), (0, 5), (1, 5), (2, 5), (4, 5)]
assert not any(coefficients('square with one diagonal', 4, frame + [(0, 2)]).values())
assert not any(coefficients('the same, an edge joined to one triangle', 6, frame + [(0, 2)] + filled).values())
assert all(coefficients('square with both diagonals', 4, frame + [(0, 2), (1, 3)]).values())


# 3. Five terminals 0..4 on a cycle with the chords 02, 03, and two adjacent vertices 5, 6 joined to 0, 1, 2. Those five vertices span a
# complete graph, so the graph is not planar.
edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2), (0, 3), (0, 5), (1, 5), (2, 5), (0, 6), (1, 6), (2, 6), (5, 6)]
odds = [Fr(x) for x in ('1/3', '1/2', '2', '1/5', '1', '1/4', '1/2', '3', '1/2', '1', '2/3', '1/7', '2', '1')]
table = states(7, edges)
products = [Fr(1)]
for w in odds:
    products += [x * w for x in products]
for q in (1, Fr(3, 2), 2, 3):
    weight = [x * q ** len(set(s)) for x, s in zip(products, table)]
    z = sum(weight)
    P = [[sum(w for w, s in zip(weight, table) if s[u] == s[v]) / z for v in range(5)] for u in range(5)]
    square_of_mean = {}
    for a, b in itertools.combinations(range(5), 2):
        a1, b1 = (a + 1) % 5, (b + 1) % 5
        square_of_mean[a, b] = P[a][b] * P[a1][b1] / (P[a][b1] * P[a1][b])
    assert all(0 < x <= 1 for x in square_of_mean.values())
    for c, d in itertools.combinations(range(5), 2):
        value = Fr(1)
        for (a, b), x in square_of_mean.items():
            arc = {(a + 1 + r) % 5 for r in range((b - a) % 5)}
            if (c in arc) != (d in arc):
                value *= x
        assert value == P[c][d] ** 2
print('hidden signs: product formula exact and all means at most 1 for five terminals, q = 1, 3/2, 2, 3')

# 4. K_{2,3} with degree-three vertices 0,1: number of open sets with fewest edges that join a pair.
table = states(5, [(u, v) for u in (0, 1) for v in (2, 3, 4)])
lowest = {}
for u, v in ((0, 2), (0, 1), (2, 3)):
    sizes = [bin(k).count('1') for k, s in enumerate(table) if s[u] == s[v]]
    lowest[u, v] = (min(sizes), sizes.count(min(sizes)))
assert list(lowest.values()) == [(1, 1), (2, 3), (2, 2)]
# Four-cycle: degree at most 8 in t and at most 2 in q, so the grid proves the identities.
for t, q in itertools.product(range(1, 10), range(1, 4)):
    z = na = nb = Fr(0)
    for k, s in enumerate(square):
        w = Fr(q) ** (len(set(s)) - 4) * Fr(t * q) ** bin(k).count('1')
        z += w
        na += w * (s[0] == s[1])
        nb += w * (s[0] == s[2])
    assert z == 1 + 4 * t + 6 * t ** 2 + 4 * t ** 3 + q * t ** 4
    assert nb * (z + nb) - 2 * na ** 2 == (q - 2) * t ** 4 and z + nb - 2 * na == 1 + 2 * t + 2 * t ** 2
print('K(2,3): lowest terms t, 3t^2, 2t^2; four-cycle: identities hold')
