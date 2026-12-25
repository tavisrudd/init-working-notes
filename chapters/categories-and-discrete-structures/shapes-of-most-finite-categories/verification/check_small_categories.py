#!/usr/bin/env python3
"""Exact enumeration of small finite categories and semigroupoids.

The proofs of the chapter count, for a given kind of category, the smallest
possible number s of non-identity morphisms outside the largest endomorphism
monoid, and then the categories with exactly that s.  These counts are exact.
This program finds all categories with d <= 4 non-identity morphisms and
k <= 5 objects, up to isomorphism, and tests

  N_0 = M(d+1), and N_1 = 0, 4 M(d), 5 M(d) for k = 1, k = 2, k >= 3   (d >= 3)
  connected, s = k-1:            2 r_k M(d-k+2)
  no isolated object, least s:   M(d+1-j) for k = 2j+1, b_j M(d+1-j) for k = 2j

(the last two if the largest endomorphism monoid then has order at least 3).
It compares the totals with the tables A125697 and A125699 of the OEIS and
the number of Cauchy-complete categories with the table in the slides of
Cruttwell and Leblanc.  It then finds all semigroupoids with n <= 4 arrows, no
isolated vertex and s <= 1, and tests the counts S(n) for s = 0 and 4 S(n-1)
for s = 1 (n >= 3).

Method: run over the directed multigraphs with d edges on k vertices, one for
each isomorphism class, fill in the composites of composable pairs by
backtracking with associativity tests, and count the tables up to the
symmetries of the multigraph.  Exact, standard library only, no input.

Usage: python3 -B check_small_categories.py
"""
import itertools
import sys
from collections import Counter

M = [None, 1, 2, 7, 35, 228, 2237, 31559, 1668997, 3685886630]     # A058129
S = [1, 1, 5, 24, 188]                                             # A027851
R = [None, 1, 1, 2, 4, 9]                                          # A000081
# A125697: row n, categories with n morphisms and k = 1, 2, ... objects
T = {1: [1], 2: [2, 1], 3: [7, 3, 1], 4: [35, 16, 3, 1], 5: [228, 77, 20, 3, 1],
     6: [2237, 485, 111, 21, 3, 1], 7: [31559, 4013, 716, 127, 21, 3, 1],
     8: [1668997, 47648, 5623, 862, 131, 21, 3, 1],
     9: [3685886630, 1868157, 60322, 6739, 926, 132, 21, 3, 1]}
# A125699: the connected ones
CONN = {1: [1], 2: [2], 3: [7, 1], 4: [35, 6], 5: [228, 28, 2], 6: [2237, 159, 11],
        7: [31559, 1075, 77, 3], 8: [1668997, 9389, 497, 24]}
# Slides of Cruttwell and Leblanc, Cauchy-complete categories
CAUCHY = {2: [1, 1], 3: [1, 2, 1], 4: [2, 6, 2, 1], 5: [1, 12, 9, 2, 1], 6: [2, 23, 25, 10, 2, 1],
          7: [1, 45, 69, 35, 10, 2, 1], 8: [5, 98, 178, 119, 38, 10, 2, 1],
          9: [2, 278, 457, 371, 151, 39, 10, 2, 1]}
failures = 0


def test(name, got, want):
    global failures
    failures += got != want
    print(f"    {name}: {got}" + ("" if got == want else f"  MISMATCH, expected {want}"))


def multigraphs(d, k):
    arrows = [(a, b) for a in range(k) for b in range(k)]
    perms = list(itertools.permutations(range(k)))
    seen = set()
    for g in itertools.combinations_with_replacement(arrows, d):
        c = min(tuple(sorted((p[a], p[b]) for a, b in g)) for p in perms)
        if c not in seen:
            seen.add(c)
            yield c


def symmetries(g, k):
    """Permutations of the edges of g induced by its automorphisms."""
    where, out = {}, set()
    for i, e in enumerate(g):
        where.setdefault(e, []).append(i)
    for p in itertools.permutations(range(k)):
        images = [where.get((p[a], p[b]), ()) for a, b in where]
        if any(len(v) != len(w) for v, w in zip(images, where.values())):
            continue
        for choice in itertools.product(*map(itertools.permutations, images)):
            s = [0] * len(g)
            for old, new in zip(where.values(), choice):
                for i, j in zip(old, new):
                    s[i] = j
            out.add(tuple(s))
    return out


def classes(g, k, identities):
    """One table for each isomorphism class; -1 stands for an identity."""
    d = len(g)
    pairs = [(i, j) for i in range(d) for j in range(d) if g[i][1] == g[j][0]]
    values = [[m for m in range(d) if g[m] == (g[i][0], g[j][1])]
              + ([-1] if identities and g[i][0] == g[j][1] else []) for i, j in pairs]
    triples = [(i, j, l) for i, j in pairs for l in range(d) if g[j][1] == g[l][0]]
    t = {}

    def mul(a, b):
        return b if a == -1 else a if b == -1 else t.get((a, b))

    def consistent():
        for i, j, l in triples:
            a, b = t.get((i, j)), t.get((j, l))
            if a is not None and b is not None:
                u, v = mul(a, l), mul(i, b)
                if u is not None and v is not None and u != v:
                    return False
        return True

    def go(n):
        if n == len(pairs):
            yield tuple(t[p] for p in pairs)
            return
        for v in values[n]:
            t[pairs[n]] = v
            if consistent():
                yield from go(n + 1)
        t.pop(pairs[n], None)

    index = {p: n for n, p in enumerate(pairs)}
    syms = [(s, [index[s[i], s[j]] for i, j in pairs]) for s in symmetries(g, k)]
    seen = set()
    for tab in go(0):
        if tab not in seen:
            for s, where in syms:
                new = [0] * len(pairs)
                for n, v in enumerate(tab):
                    new[where[n]] = v if v == -1 else s[v]
                seen.add(tuple(new))
            yield dict(zip(pairs, tab))


def cauchy_complete(t):
    """Every idempotent e other than an identity is a product p i with i p an identity."""
    return all(any(v == e and t.get((i, p)) == -1 for (p, i), v in t.items())
               for e in {i for (i, j), v in t.items() if i == j == v})


def connected(g, k):
    comp = list(range(k))
    for a, b in g:
        comp = [comp[a] if c == comp[b] else c for c in comp]
    return len(set(comp)) == 1


def categories():
    for d in range(1, 5):
        for k in range(1, 6):
            n = d + k
            level, conn, noiso, cauchy = Counter(), Counter(), Counter(), 0
            for g in multigraphs(d, k):
                s = d - max(g.count((v, v)) for v in range(k))
                found = list(classes(g, k, True))
                level[s] += len(found)
                conn[s] += len(found) * connected(g, k)
                noiso[s] += len(found) * (len({v for e in g for v in e}) == k)
                cauchy += sum(map(cauchy_complete, found))
            print(f"d={d} k={k}: by s {dict(sorted(level.items()))}")
            test(f"T({n},{k})", sum(level.values()), T[n][k - 1])
            if n in CONN:
                test("connected", sum(conn.values()), (CONN[n] + [0] * k)[k - 1])
            test("Cauchy complete", cauchy, CAUCHY[n][k - 1])
            test("s=0", level[0], M[d + 1])
            if d >= 3:
                test("s=1", level[1], {1: 0, 2: 4}.get(k, 5) * M[d])
            if k >= 2 and d - k + 2 >= 3:
                test("connected, s=k-1", conn[k - 1], 2 * R[k] * M[d - k + 2])
            j = k // 2
            if k >= 2 and d + 1 - j >= 3 and d - j > j:
                b = 1 if k % 2 else 4 if j == 1 else 6
                test("no isolated object, least s", noiso[j], b * M[d + 1 - j])


def semigroupoids():
    for n in range(1, 5):
        level = Counter()
        for k in range(1, 4):       # s <= 1 leaves at most three vertices
            for g in multigraphs(n, k):
                if len({v for e in g for v in e}) == k:
                    s = n - max(g.count((v, v)) for v in range(k))
                    if s <= 1:
                        level[s] += sum(1 for _ in classes(g, k, False))
        print(f"semigroupoids, n={n} arrows")
        test("s=0", level[0], S[n])
        if n >= 3:
            test("s=1", level[1], 4 * S[n - 1])


def table():
    print("n, C(n), C(n)-M(n), share of categories with more than one object, C(n) minus the first terms")
    for n in range(3, 10):
        c = sum(T[n])
        print(f"    {n} {c} {c - M[n]} {(c - M[n]) / c:.5f} {c - M[n] - M[n - 1] - 5 * M[n - 2]}")
    print(f"T(9,2)/M(8) = {T[9][1] / M[8]:.3f}, connected (9,2)/(2 M(7)) = {112403 / (2 * M[7]):.3f}")


if __name__ == "__main__":
    table()
    categories()
    semigroupoids()
    print("failures", failures)
    sys.exit(failures > 0)
