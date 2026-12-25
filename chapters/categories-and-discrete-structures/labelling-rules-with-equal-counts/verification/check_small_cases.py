#!/usr/bin/env python3
"""Exact checks of the examples, the stored rules and designs, and the arithmetic. Standard library only, some seconds.

For a rule with two labels on N points and sample size m, D(S) is the set of the points marked for the sample S. The table of
a set T is the list of the numbers of samples S in T with exactly j marked points in T - S, j = 0, 1, ...
1. Rules from the definition: for every set T with at least m points the table is computed, and it must depend on the size
   of T only. The cyclic tournament on three points; one matching of the middle levels for m = 2; the Fano rules (seven
   choices); the rules from a 1-(4,2,1), a 2-(6,3,2), a 3-(8,4,1) design; the two rules in stored_rules.txt.
   Format of that file: "m q I: U/L U/L ...", the points are the digits 0..9,a, U runs through all (m+1)-element sets, and
   L is the set of the points r of U that are marked for the sample U - {r}.
2. Designs, block by block: S(5,6,12), and the 6-(14,7,4) design in design_6_14_7_4.txt. That file has one block from each
   orbit of the permutation x -> x+1 mod 13 that fixes the point 13. The numbers k_i are counted for all sets of 7+i points,
   i = 1, 2, 5, 6, 7.
3. The numbers 2 and 60 of perfect matchings of the middle levels for m = 1, 2, by listing all of them, and how often each
   point is c(U); the number 30 of Fano planes on seven points.
4. The complete lists of sequences that pass on 2m+2 points for q = 1, m <= 4, and on 9 and 10 points for m = 3, q = 2: all
   k_i from 0 to binom(m+i, m) are tried.
5. The sequence 1 + binom(i,2): it passes on 1 + binom(m+1,2) points and not on one more, m = 2..12.
6. The polynomial of degree 8 for m = 14: no root in (0,oo) by a Sturm sequence in rational arithmetic; and, as a second
   method, positive Bernstein coefficients on a finite subdivision of [0,1]. The first terms of the sequence.
The program stops with an error if a check fails.
Replay: python3 -B check_small_cases.py ; the output must equal check_small_cases.txt
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path

HERE = Path(__file__).parent


def tables(m, N, D):
    """The table for each size; D maps each sample (a sorted tuple) to the set of its marked points."""
    out = {}
    for M in range(m, N + 1):
        found = set()
        for T in combinations(range(N), M):
            t, Ts = [0] * (M - m + 1), set(T)
            for S in combinations(T, m):
                t[len(D[S] & Ts)] += 1
            found.add(tuple(t))
        assert len(found) == 1
        out[M] = found.pop()
    return out


def report(name, m, N, D):
    t = tables(m, N, D)
    k = [t[M][-1] for M in range(m, N + 1)]
    q = k[1]
    dirichlet = [comb(q - 1 + j, j) * comb(m - q + N - m - j, N - m - j) for j in range(N - m + 1)]
    assert all(entry == h(k, m, M, j) for M in t for j, entry in enumerate(t[M]))
    assert list(t[N]) != dirichlet
    print(f"{name}: m = {m}, {N} points, type ({q},{m + 1 - q}), k = {k}, table {list(t[N])}, Dirichlet {dirichlet}")


def h(k, m, M, j):
    return sum((-1) ** (i - j) * comb(i, j) * k[i] * comb(M, m + i) for i in range(j, M - m + 1))


def marks(m, N, marked):
    """D from the function that gives the marked points of each (m+1)-element set."""
    return {S: {r for r in range(N) if r not in S and r in marked[tuple(sorted(S + (r,)))]}
            for S in combinations(range(N), m)}


def all_or_none(N, blocks):
    size = len(next(iter(blocks)))
    full = {tuple(x for x in range(N) if x not in b) for b in blocks}
    return {S: set(range(N)) - set(S) if S in full else set() for S in combinations(range(N), N - size)}


# 1
report("cyclic tournament", 1, 3, {(w,): {(w + 1) % 3} for w in range(3)})


def matchings(m):
    """All injective maps from the (m+1)-element to the m-element subsets of 2m+1 points, as lists of pairs (U, c(U))."""
    ups = list(combinations(range(2 * m + 1), m + 1))

    def grow(i, used, chosen):
        if i == len(ups):
            yield list(chosen)
            return
        for r in ups[i]:
            S = tuple(x for x in ups[i] if x != r)
            if S not in used:
                yield from grow(i + 1, used | {S}, chosen + [(ups[i], r)])
    return grow(0, frozenset(), [])


report("middle levels", 2, 5, marks(2, 5, {U: {r} for U, r in next(matchings(2))}))
lines = [tuple(sorted((x + s) % 7 for x in (0, 1, 3))) for s in range(7)]
for shift in range(7):
    marked = {}
    for U in combinations(range(7), 4):
        inside = [L for L in lines if set(L) <= set(U)]
        assert len(inside) <= 1
        marked[U] = set(U) - set(inside[0]) if inside else {U[(shift * (U[0] + 1) + sum(U)) % 4]}
    if shift == 0:
        report("Fano plane", 3, 7, marks(3, 7, marked))
    else:
        assert [t[-1] for t in tables(3, 7, marks(3, 7, marked)).values()] == [1, 1, 2, 4, 7]


def design(N, size, t, lam, number, chosen=(), start=0, degree=None):
    """The first t-(N,size,lam) design in lexicographic order, by trying."""
    if len(chosen) == number:
        return list(chosen)
    every = list(combinations(range(N), size))
    degree = degree or {}
    for i in range(start, len(every)):
        parts = list(combinations(every[i], t))
        if all(degree.get(p, 0) < lam for p in parts):
            more = dict(degree)
            for p in parts:
                more[p] = more.get(p, 0) + 1
            found = design(N, size, t, lam, number, chosen + (every[i],), i + 1, more)
            if found:
                return found
    return None


report("1-(4,2,1) design", 2, 4, all_or_none(4, design(4, 2, 1, 1, 2)))
report("2-(6,3,2) design", 3, 6, all_or_none(6, design(6, 3, 2, 2, 10)))
report("3-(8,4,1) design", 4, 8, all_or_none(8, [b for b in combinations(range(8), 4) if b[0] ^ b[1] ^ b[2] ^ b[3] == 0]))
for text in (HERE / "stored_rules.txt").read_text().splitlines():
    head, body = text.split(":")
    m, q, I = map(int, head.split())
    marked = {}
    for item in body.split():
        U, L = (tuple(int(x, 16) for x in part) for part in item.split("/"))
        assert U not in marked and set(L) <= set(U) and len(L) == q
        marked[U] = set(L)
    assert set(marked) == set(combinations(range(m + I), m + 1))
    report("stored rule", m, m + I, marks(m, m + I, marked))

# 2
squares = frozenset({11, 1, 3, 4, 5, 9})  # 11 stands for infinity; the group is generated by x -> x+1 and x -> -1/x
seen, todo = {squares}, [squares]
moves = ({**{x: (x + 1) % 11 for x in range(11)}, 11: 11},
         {**{x: -pow(x, -1, 11) % 11 for x in range(1, 11)}, 0: 11, 11: 0})
while todo:
    b = todo.pop()
    for g in moves:
        image = frozenset(g[x] for x in b)
        if image not in seen:
            seen.add(image)
            todo.append(image)
count = dict.fromkeys(combinations(range(12), 5), 0)
for b in seen:
    for p in combinations(sorted(b), 5):
        count[p] += 1
assert len(seen) == 132 and set(count.values()) == {1}
samples = [set(range(12)) - b for b in seen]
k = [{sum(S <= set(W) for S in samples) for W in combinations(range(12), 6 + i)} for i in range(1, 7)]
assert all(len(x) == 1 for x in k)
print("S(5,6,12): 132 blocks, k =", [1] + [x.pop() for x in k])

blocks = {tuple(sorted(x if x == 13 else (x + s) % 13 for x in map(int, text.split())))
          for text in (HERE / "design_6_14_7_4.txt").read_text().splitlines() for s in range(13)}
count = dict.fromkeys(combinations(range(14), 6), 0)
for b in blocks:
    for p in combinations(b, 6):
        count[p] += 1
assert len(blocks) == 1716 and set(count.values()) == {4}
samples = [sum(1 << x for x in range(14) if x not in b) for b in blocks]
formula = [1] + [4 * comb(7 + i, i - 1) // i for i in range(1, 8)]
for i in (1, 2, 5, 6, 7):
    sets = [sum(1 << x for x in W) for W in combinations(range(14), 7 + i)]
    assert {sum(S & ~W == 0 for S in samples) for W in sets} == {formula[i]}
print("6-(14,7,4): 1716 blocks, every six points in 4 of them, k =", formula)

# 3
for m in (1, 2):
    number = 0
    for c in matchings(m):
        number += 1
        assert all(sum(r == x for _, r in c) == comb(2 * m, m) // (m + 1) for x in range(2 * m + 1))
    print(f"m = {m}: {number} perfect matchings of the middle levels; every point is c(U) for {comb(2 * m, m) // (m + 1)} sets U")


def planes(chosen, rest):
    if len(chosen) == 7:
        return 1
    return sum(planes(chosen + [b], rest[i + 1:]) for i, b in enumerate(rest)
               if all(len(set(b) & set(c)) == 1 for c in chosen))


print("Fano planes on seven points:", planes([], list(combinations(range(7), 3))))

# 4
for m, q, last in ((1, 1, 4), (2, 1, 6), (3, 1, 8), (4, 1, 10), (3, 2, 10)):
    level = [[1, q]]
    for M in range(m + 2, last + 1):
        level = [k + [x] for k in level for x in range(comb(M, m) + 1)
                 if all(h(k + [x], m, M, j) >= 0 for j in range(M - m + 1))]
        if M == last or (m, q, M) == (4, 1, 8):
            print(f"m = {m}, q = {q}: sequences that pass on {M} points:", *level)

# 5
for m in range(2, 13):
    end = 1 + comb(m + 1, 2)
    k = [1 + comb(i, 2) for i in range(end + 2)]
    for M in range(m, end + 2):
        assert (min(h(k, m, M, j) for j in range(M - m + 1)) >= 0) == (M <= end)
print("1 + binom(i,2) passes up to 1 + binom(m+1,2) points and not on one more, m = 2..12")

# 6
a = [3, -7, 14, -22, 26, -22, 13, -5, 1]
assert sum(a) == 1 and sum(l * x for l, x in enumerate(a)) == 0
poly = [x * comb(13, l) for l, x in enumerate(a)]


def remainder(f, g):
    f = f[:]
    while len(f) >= len(g):
        c = f[-1] / g[-1]
        for i in range(len(g)):
            f[len(f) - len(g) + i] -= c * g[i]
        f.pop()
    while f and f[-1] == 0:
        f.pop()
    return f


def positive_roots(f):
    """Number of different roots in (0,oo), for f(0) != 0."""
    f = [Fraction(x) for x in f]
    chain = [f, [i * f[i] for i in range(1, len(f))]]
    while r := remainder(chain[-2], chain[-1]):
        chain.append([-x for x in r])

    def changes(v):
        v = [x for x in v if x != 0]
        return sum(x * y < 0 for x, y in zip(v, v[1:]))
    return changes([g[0] for g in chain]) - changes([g[-1] for g in chain])


assert positive_roots([-6, 11, -6, 1]) == 3 and positive_roots([1, 0, 1]) == 0
assert poly[0] > 0 and positive_roots(poly) == 0
print("m = 14: polynomial", poly, "has no root in (0,oo)")
todo, pieces = [([Fraction(a[l]) if l < 9 else Fraction(0) for l in range(14)], True)], 0
while todo:  # the Bernstein coefficients of sum a_l binom(13,l) x^l (1-x)^(13-l) on [0,1] are the a_l
    c, last = todo.pop()
    if min(c) > 0 or (last and min(c) >= 0 and c[0] > 0):  # on the last piece the value at x = 1 may be 0
        pieces += 1
        assert pieces < 100
        continue
    left, right, row = [], [], c
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(x + y) / 2 for x, y in zip(row, row[1:])]
    todo += [(left, False), (right[::-1], last)]
print("m = 14: positive Bernstein coefficients on", pieces, "pieces of [0,1)")
print("m = 14: k =", *[sum(x * comb(l + i, i) for l, x in enumerate(a)) for i in range(8)])
print("all checks passed")
