"""Exact check of the certificates for E M^2 <= 5/21 and E M^3 <= 19/105 (two calibration points, one miss). Standard library only.

A structure marks one point in each of the 10 triples of 5 points: 3^10 structures, 513 up to renaming the points.
For each structure G, in the notation of the chapter:
   c(G)    share of the choices of a pair S and of 2 (or 3) of the other points that are all marked in their triple with S;
   s_1(G)  average of v(r;b,b') v(r;d,d'), with v = -2 if r is marked in {r,b,b'} and 1 if not;
   s_3(G)  average of Q[lambda(u)][lambda(u')] over the 40 namings x,y,z,u,u' of the points with z marked in {x,y,z}.
A certificate file holds a rational kappa (key "q") and the upper triangle, row by row, of a rational symmetric 24 x 24 matrix R
(key "R"). Then Q = B R B^T, where the columns of B span the orthogonal complement of the three vectors in nested_vectors().
The program checks in rational arithmetic
   kappa > 0,   R positive definite (all pivots of the elimination are positive),
   c(G) + kappa s_1(G) + s_3(G) <= 5/21 (or 19/105) for each of the 513 structures,
and that equality holds for exactly the structures of the three shapes of binary trees with five leaves.
Replay: python3 -B nested_halving.py     (less than a second; reads second-moment.json and third-moment.json)
"""
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product

TR = list(combinations(range(5), 3))
IX = {t: i for i, t in enumerate(TR)}
PW = [3 ** i for i in range(10)]
GOAL = {2: F(5, 21), 3: F(19, 105)}
FILE = {2: "second-moment.json", 3: "third-moment.json"}
# TAB[g][t][s]: contribution to the code of the renamed structure if triple t has its s-th point marked
TAB = [[[PW[IX[tuple(sorted(g[v] for v in t))]] * sorted(g[v] for v in t).index(g[t[s]]) for s in range(3)] for t in TR]
       for g in permutations(range(5))]


def codes(d):
    return [sum(t[i][d[i]] for i in range(10)) for t in TAB]


def structures():
    """One representative of each orbit under renaming."""
    seen = bytearray(3 ** 10)
    out = []
    for d in product(range(3), repeat=10):
        if not seen[sum(x * w for x, w in zip(d, PW))]:
            out.append(d)
            for c in codes(d):
                seen[c] = 1
    return out


def data(d, power):
    """30 c(G), and the counts of pairs of flags for s_1 (30 pairs) and s_3 (40 pairs)."""
    def marked(*t):
        s = sorted(t)
        return s[d[IX[tuple(s)]]]
    c = 0
    for x, y in combinations(range(5), 2):
        n = sum(marked(x, y, z) == z for z in range(5) if z not in (x, y))
        c += n * (n - 1) // 2 if power == 2 else 3 * (n == 3)
    a1, a3 = Counter(), Counter()
    for r in range(5):
        others = [v for v in range(5) if v != r]
        for a, b in combinations(others, 2):
            e, f = [v for v in others if v not in (a, b)]
            a1[int(marked(r, a, b) == r), int(marked(r, e, f) == r)] += 1
    for t in TR:
        z = marked(*t)
        x, y = [v for v in t if v != z]
        rest = [w for w in range(5) if w not in t]
        for X, Y in ((x, y), (y, x)):
            flag = []
            for w in rest:
                q = 0
                for p in ((X, Y), (X, z), (Y, z)):
                    m = marked(*p, w)
                    q = 3 * q + (0 if m == p[0] else 1 if m == p[1] else 2)
                flag.append(q)
            a3[flag[0], flag[1]] += 1
            a3[flag[1], flag[0]] += 1
    assert sum(a1.values()) == 30 and sum(a3.values()) == 40
    return c, a1, a3


def tree(t):
    """Nested pairs of leaves -> structure: in each triple the leaf that is separated first is marked."""
    path = {}

    def walk(u, p):
        if isinstance(u, int):
            path[u] = p
        else:
            walk(u[0], p + "0")
            walk(u[1], p + "1")
    walk(t, "")

    def common(a, b):
        return next(i for i in range(9) if path[a][i] != path[b][i])
    return tuple(max(range(3), key=lambda s: common(*[v for v in T if v != T[s]])) for T in TR)


TREES = [tree(t) for t in (((((0, 1), 2), 3), 4), (((0, 1), (2, 3)), 4), (((0, 1), 2), (3, 4)))]


def nested_vectors():
    """Three vectors on the 27 flags, supported on the flags of trees. The flag of u is 9a+3b+c, where a, b, c say who is
    marked in {x,y,u}, {x,z,u}, {y,z,u}: 0 the first point, 1 the second, 2 the point u."""
    beyond, with_z, between, with_x, with_y = 26, 18, 22, 13, 4
    out = []
    for w in ((1, 0, 0, 0, 0), (-2, 1, 1, 0, 0), (0, 0, -2, 1, 1)):
        v = [0] * 27
        for f, x in zip((beyond, with_z, between, with_x, with_y), w):
            v[f] += x
        out.append(v)
    return out


def complement(vectors):
    """Columns that span the orthogonal complement, from the reduced row echelon form."""
    M = [[F(x) for x in v] for v in vectors]
    piv = []
    r = 0
    for c in range(27):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r:
                M[i] = [a - M[i][c] * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    cols = []
    for c in range(27):
        if c not in piv:
            v = [F(0)] * 27
            v[c] = F(1)
            for i, p in enumerate(piv):
                v[p] = -M[i][c]
            cols.append(v)
    return [[v[i] for v in cols] for i in range(27)]


def check(power):
    z = json.load(open(FILE[power]))
    kappa = F(z["q"])
    B = complement(nested_vectors())
    k = len(B[0])
    assert len(z["R"]) == k * (k + 1) // 2
    it = iter(z["R"])
    R = [[F(0)] * k for _ in range(k)]
    for a in range(k):
        for b in range(a, k):
            R[a][b] = R[b][a] = F(next(it))
    M = [r[:] for r in R]
    for a in range(k):
        assert M[a][a] > 0
        for b in range(a + 1, k):
            f = M[b][a] / M[a][a]
            if f:
                M[b] = [x - f * y for x, y in zip(M[b], M[a])]
    BR = [[sum(x * R[i][j] for i, x in enumerate(r) if x) for j in range(k)] for r in B]
    Q = [[sum(x * u[j] for j, x in enumerate(r) if x) for r in B] for u in BR]
    v = (1, -2)
    S = structures()
    val = []
    for d in S:
        c, a1, a3 = data(d, power)
        val.append(F(c, 30) + kappa * F(sum(n * v[x] * v[y] for (x, y), n in a1.items()), 30)
                   + sum(n * Q[x][y] for (x, y), n in a3.items()) / 40)
    top = max(val)
    equal = {min(codes(d)) for d, x in zip(S, val) if x == GOAL[power]}
    trees = {min(codes(t)) for t in TREES}
    assert kappa > 0 and len(S) == 513 and top == GOAL[power] and equal == trees and len(trees) == 3
    print("moment %d: %d structures, largest value %s, next value %.6f, equality in %d structures, the binary trees"
          % (power, len(S), top, float(max(x for x in val if x != top)), len(equal)))


if __name__ == "__main__":
    check(2)
    check(3)
