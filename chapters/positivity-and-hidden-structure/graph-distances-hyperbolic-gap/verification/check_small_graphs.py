"""Exact checks for the chapter. All tests use rational or integer arithmetic; decimals are only printed.
G has path metric d, and q*(G) is the supremum of the q >= 1 for which (q^d) has exactly one positive eigenvalue.
  1. For named graphs a bracket lo < q* < hi of width 1e-7 with exact inertia: one positive eigenvalue at lo, at least two at hi.
     For two cliques the cubic of the text changes sign in the bracket.
  2. The band of the convolution identity for the strip d(i,j) = ceil(|i-j|/2), at three rational q.
  3. Cones over the Dynkin diagrams A_2..A_8, D_4..D_8, E_6, E_7, E_8: the Gram matrix d(x,z)+d(y,z)-d(x,y) is positive definite with the
     determinant of the root lattice, for each base vertex z; for h >= 4 the value 1/(2cos(pi/h)-1) lies in a bracket as in 1.
  4. All 995 connected graphs on 2 to 7 vertices (networkx atlas): strict negative type against one positive eigenvalue at 1001/1000;
     one positive eigenvalue at 1619/1000 against the list of blocks; determinants of the blocks of strict negative type.
Run: see README.md. No proof uses these numbers."""
import collections
import itertools
import math
import sys
from fractions import Fraction as F

import networkx as nx
from networkx.generators.atlas import graph_atlas_g


def inertia(M):
    """(positive, negative, zero) of a symmetric rational matrix, by exact congruence."""
    M = [[F(x) for x in r] for r in M]
    p = n = 0
    while M:
        k = len(M)
        i = next((i for i in range(k) if M[i][i]), None)
        if i is None:
            pair = next(((i, j) for i in range(k) for j in range(i) if M[i][j]), None)
            if pair is None:
                return p, n, k
            i, j = pair
            for c in range(k):
                M[i][c] += M[j][c]
            for r in range(k):
                M[r][i] += M[r][j]
        v = M[i][i]
        p, n = (p + 1, n) if v > 0 else (p, n + 1)
        rest = [r for r in range(k) if r != i]
        M = [[M[r][c] - M[r][i] * M[i][c] / v for c in rest] for r in rest]
    return p, n, 0


def dist(n, edges):
    d = [[0 if i == j else n for j in range(n)] for i in range(n)]
    for a, b in edges:
        d[a][b] = d[b][a] = 1
    for k, i, j in itertools.product(range(n), repeat=3):
        d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    return d


def pos(d, q):
    return inertia([[F(q) ** x for x in r] for r in d])[0]


def gram(d, z=0):
    rest = [x for x in range(len(d)) if x != z]
    return [[d[x][z] + d[y][z] - d[x][y] for y in rest] for x in rest]


def det(M):
    M = [[F(x) for x in r] for r in M]
    out = F(1)
    for i in range(len(M)):
        k = next((r for r in range(i, len(M)) if M[r][i]), None)
        if k is None:
            return 0
        if k != i:
            M[i], M[k], out = M[k], M[i], -out
        out *= M[i][i]
        for r in range(i + 1, len(M)):
            c = M[r][i] / M[i][i]
            M[r] = [x - c * y for x, y in zip(M[r], M[i])]
    return int(out)


def cliques(k, a, b):
    """Two complete graphs with k common vertices, a and b private ones."""
    n = k + a + b
    return dist(n, [(i, j) for i in range(n) for j in range(i) if not (j < k + a <= i and j >= k)])


def cycle(n):
    return dist(n, [(i, (i + 1) % n) for i in range(n)])


def dynkin(kind, n):
    """Edges of the diagram on 1..n: a path, with the last node moved to a branch for D and E."""
    if kind == 'A':
        return [(i, i + 1) for i in range(1, n)]
    branch = n - 2 if kind == 'D' else 3
    return [(i, i + 1) for i in range(1, n - 1)] + [(branch, n)]


def cone(n, edges):
    return dist(n + 1, edges + [(0, i) for i in range(1, n + 1)])


def bracket(d):
    lo, hi = F(1), F(3)
    while hi - lo > F(1, 10 ** 7):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if pos(d, mid) == 1 else (lo, mid)
    return lo, hi, pos(d, lo) == 1 and pos(d, hi) >= 2


def named():
    good = True
    W = dist(6, [(0, 1), (0, 2), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4), (3, 5), (4, 5)])
    sizes = [(2, a, 1) for a in range(1, 8)] + [(2, 2, 2), (3, 1, 1), (2, 3, 2)]
    graphs = [(f'K({k};{a},{b})', cliques(k, a, b), (k, a, b)) for k, a, b in sizes]
    graphs += [('pentagon', cycle(5), None), ('heptagon', cycle(7), None), ('three cliques W', W, None)]
    for name, d, kab in graphs:
        lo, hi, ok = bracket(d)
        if kab:
            k, a, b = kab
            p = lambda q: (k - 1) * a * b * q ** 3 - a * b * q ** 2 - (k - 1 + a + b) * q - 1
            ok &= p(lo) < 0 < p(hi)
        good &= ok
        print(f'{name}: q* = {float(lo):.6f}')
    return good


def strip():
    f = lambda q, k: q ** ((abs(k) + 1) // 2)
    good = True
    for q in (F(11, 10), F(3, 2), F(7, 3)):
        band = [(1 + q * q) * f(q, k) - q * (f(q, k + 2) + f(q, k - 2)) for k in range(12)]
        good &= band == [1 - q * q, q - q * q] + [0] * 10
    print('strip: the band is 1-q^2, q-q^2, 0, 0, ...')
    return good


def dynkin_cones():
    types = [('A', n, n + 1, n + 1) for n in range(2, 9)] + [('D', n, 2 * n - 2, 4) for n in range(4, 9)]
    types += [('E', 6, 12, 3), ('E', 7, 18, 2), ('E', 8, 30, 1)]
    good = True
    for kind, n, h, disc in types:
        d = cone(n, dynkin(kind, n))
        for z in range(n + 1):
            g = gram(d, z)
            good &= inertia(g)[0] == n and det(g) == disc
        if h == 3:
            good &= pos(d, 1000) == 1
            print(f'cone over {kind}_{n}: determinant {disc}, a triangle')
            continue
        lo, hi, ok = bracket(d)
        value = 1 / (2 * math.cos(math.pi / h) - 1)
        good &= ok and float(lo) - 1e-9 <= value <= float(hi) + 1e-9
        print(f'cone over {kind}_{n}: determinant {disc}, q* = {value:.6f}')
    return good


def atlas():
    listed = {(1, a, 1) for a in range(1, 9)} | {(1, 2, 2), (1, 3, 2), (2, 1, 1)}
    total = strict = above = bad = 0
    dets = collections.Counter()
    for G in graph_atlas_g():
        n = len(G)
        if n < 2 or not nx.is_connected(G):
            continue
        total += 1
        d = dist(n, G.edges)
        g = gram(d)
        s = inertia(g)[0] == n - 1
        strict += s
        bad += s != (pos(d, F(1001, 1000)) == 1)
        if s and (n == 2 or nx.is_biconnected(G)):
            dets[n, det(g)] += 1
        ok = True
        for B in nx.biconnected_components(G):
            cl = sorted(map(set, nx.find_cliques(G.subgraph(B))), key=len)
            if len(cl) > 1:
                k = len(cl[0] & cl[1])
                ok &= len(cl) == 2 and (k - 1, len(cl[1]) - k, len(cl[0]) - k) in listed
        big = pos(d, F(1619, 1000)) == 1
        above += big
        bad += big != ok
    print(f'connected graphs on 2 to 7 vertices: {total}, of strict negative type: {strict}, one positive eigenvalue at 1.619: {above}, disagreements: {bad}')
    print('blocks of strict negative type, (vertices, determinant): count', dict(sorted(dets.items())))
    return not bad


if __name__ == '__main__':
    results = [named(), strip(), dynkin_cones(), atlas()]
    print('ALL CHECKS HOLD' if all(results) else 'FAILURE')
    sys.exit(not all(results))
