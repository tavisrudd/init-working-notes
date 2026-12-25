#!/usr/bin/env python3
"""Rules on small finite sets that have the counts A_p on every proper subset and not on the whole set.
Exact and complete checks, no search.  Standard library only.

1. The four rules stored in sharp_rules_data.txt, for p = (1,1), (2,1), (3,1), (2,2), on 3, 5, 7, 9 points.  Each line is
   "m q N: U/L U/L ...": p = (m+1-q, q), the points are the digits 0..m+N-1, U runs through all (m+1)-element sets,
   and L is the set of the points r of U with label 1 for the sample U - {r}.  For every subset with at least m points
   the program counts the samples by their number of points with label 1, and compares with
   A_p = binom(q-1+j, j) binom(m-q+M-j, M-j).
2. The intervals [U, U'] of the lemma on odd gaps, m <= 4: they partition the nonempty subsets of Z/(2m+1).  For m = 2 the
   three rows of the table in the example with five points.
3. The rule on Z/(2m+1) made from them in the proof that 2m points do not decide: one basis for every subset with m to
   2m points and none for the whole set, m <= 4.  For m = 2 the counts in the example with two sample points.
4. The matrix in the example with three cells: probability 25/48.
The program stops with an error if a check fails.
Replay: python3 sharp_rules.py ; the output must equal sharp_rules.txt
"""
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path


def stored():
    for line in Path(__file__).with_name("sharp_rules_data.txt").read_text().splitlines():
        head, body = line.split(":")
        m, q, N = map(int, head.split())
        size, ones = m + N, {}
        for item in body.split():
            U, L = (frozenset(map(int, part)) for part in item.split("/"))
            assert L <= U and U not in ones
            ones[U] = L
        assert set(ones) == set(map(frozenset, combinations(range(size), m + 1)))
        label1 = {S: {r for r in range(size) if r not in S and r in ones[frozenset(S + (r,))]}
                  for S in combinations(range(size), m)}
        for M in range(N + 1):
            A = [comb(q - 1 + j, j) * comb(m - q + M - j, M - j) for j in range(M + 1)]
            for T in map(set, combinations(range(size), m + M)):
                F = [0] * (M + 1)
                for S, one in label1.items():
                    if T.issuperset(S):
                        F[len(one & T)] += 1
                assert (F == A) == (M < N)
        print(f"p = ({m + 1 - q},{q}), {size} points: counts A_p on all proper subsets; on the whole set F = {F}, A_p = {A}")


def interval(V, l):
    """The interval that contains the nonempty set V, from the points of V with an odd gap."""
    def gap(v, W):
        return next(d for d in range(1, l + 1) if (v - d) % l in W)
    U = {v for v in V if gap(v, V) % 2}
    top = set(U)
    for v in U:
        assert gap(v, U) % 2
        top |= {(v - gap(v, U) + e) % l for e in range(2, gap(v, U), 2)}
    return frozenset(U), frozenset(top)


def odd_gaps(m):
    l, count, lower = 2 * m + 1, {}, {}
    for size in range(1, l + 1):
        for V in map(set, combinations(range(l), size)):
            U, top = interval(V, l)
            assert U and U <= V <= top and len(U) % 2 and len(top) == m + (len(U) + 1) // 2
            count[U, top] = count.get((U, top), 0) + 1
            if size <= m + 1:
                Z = frozenset(V) | set(sorted(top - V)[:m + 1 - size])
                lower[Z] = lower.get(Z, Z) & V
    assert all(k == 2 ** (len(top) - len(U)) for (U, top), k in count.items())
    points = frozenset(range(l))
    assert len(lower) == comb(l, m + 1) and all(lower.values())
    for size in range(m, l + 1):
        for W in map(frozenset, combinations(points, size)):
            bases = sum(not (W - S) & lower[points - S] for S in map(frozenset, combinations(W, m)))
            assert bases == (size < l)
    print(f"m = {m}: {len(count)} intervals partition the nonempty subsets of {l} points; one basis for {m} to {2 * m} points, none for {l}")
    if m == 2:
        for U in ({0}, {0, 1, 2}, set(range(5))):
            top = interval(U, 5)[1]
            assert interval(U, 5)[0] == U
            rotations = len({frozenset((u + a) % 5 for u in U) for a in range(5)})
            print(f"  U = {sorted(U)}, upper end {sorted(top)}, {count[frozenset(U), top]} sets, {rotations} rotations")
        F = [0] * 4
        for S in map(frozenset, combinations(points, 2)):
            F[len(points - S - lower[points - S])] += 1
        print("  F for 3, 2, 1, 0 points with label 0:", *F[::-1])


def three_cells():
    f = ((2, 5, 5), (5, 0, 0), (5, 0, 2))
    for t in (Fraction(-1, 5), Fraction(0), Fraction(1, 9)):  # a polynomial of degree 2 in t is given by three values
        q = Fraction(1, 2) + t, Fraction(1, 4) + t, Fraction(1, 4) - 2 * t
        assert min(q) > 0 and sum(q) == 1
        assert sum(f[i][j] * q[i] * q[j] for i in range(3) for j in range(3)) / 6 == Fraction(25, 48)
    print("three cells: probability 25/48 for all t")


stored()
for m in range(1, 5):
    odd_gaps(m)
three_cells()
