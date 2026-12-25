#!/usr/bin/env python3
"""Small cases for the chapter, in integers.  Standard library only.

1. F_T = A_p for every rule that labels a point by the number of sample points below it:
   all gap labels l_0..l_m with m <= 3, n <= 2, for N <= 4.
2. The three counts in the example of the middle gap: m = 2, gap labels 0, 1, 0, N = 2.
3. N_p of the finite test for two blocks, for m <= 3.  The search is complete: with j next to N/2, of either
   parity, binom(N, j) >= 2^N/(N+1)^2 for N >= 2, and the right side is at most (N+1)^(m-1), since
   binom(p-1+j, j) <= (j+1)^(p-1).  So no N with 2^N > (N+1)^(m+1) counts.  For m <= 3 this holds for N = 17,
   and then for all larger N, because ((N+2)/(N+1))^(m+1) < 2 for N >= 17.
4. N*(m, n, 1) of the general finite test, for n = 1, 2 and m <= 3.  As c_1 = log 2 and c_2 = (log 2)/2, the condition is
   2^N <= 2 binom(m+N, N) for n = 1 and 2^N <= 4 binom(m+N, N)^2 for n = 2.  The search is complete: for N >= 3m the
   right side grows by a factor of at most ((m+N+1)/(N+1))^2 < 2 at each step, so after one failure all larger N fail.
The program stops with an error if a check fails.
Replay: python3 small_samples.py ; the output must equal small_samples.txt
"""
from itertools import combinations, product
from math import comb, prod


def A(p, c):
    return prod(comb(a - 1 + k, k) if a else int(k == 0) for a, k in zip(p, c))


def F(l, n, N):
    """Counts of the label vectors over all m-element subsets of m+N ordered points."""
    m, counts = len(l) - 1, {}
    for S in combinations(range(m + N), m):
        c = [0] * (n + 1)
        for r in range(m + N):
            if r not in S:
                c[l[sum(s < r for s in S)]] += 1
        counts[tuple(c)] = counts.get(tuple(c), 0) + 1
    return counts


cases = 0
for m in range(4):
    for n in (1, 2):
        for l in product(range(n + 1), repeat=m + 1):
            p = [l.count(i) for i in range(n + 1)]
            for N in range(5):
                found = F(l, n, N)
                for c in product(range(N + 1), repeat=n + 1):
                    if sum(c) == N:
                        assert found.get(c, 0) == A(p, c)
                        cases += 1
print("F_T = A_p in all", cases, "cases with m <= 3, n <= 2, N <= 4")

middle = F((0, 1, 0), 1, 2)
assert middle == {(0, 2): 1, (1, 1): 2, (2, 0): 3}
print("middle gap, N = 2: F_T(0,2), F_T(1,1), F_T(2,0) =", middle[0, 2], middle[1, 1], middle[2, 0])

LIMIT = 17


def possible(p, N):
    return any(all(comb(N, j) <= A(p, (j, N - j)) for j in range(e, N + 1, 2)) for e in (0, 1))


for m in (1, 2, 3):
    assert 2 ** LIMIT > (LIMIT + 1) ** (m + 1) and (LIMIT + 2) ** (m + 1) < 2 * (LIMIT + 1) ** (m + 1)
    print(f"m = {m}: N_p for p_0 = 1..{m}:",
          *(max(N for N in range(1, LIMIT) if possible((a, m + 1 - a), N)) for a in range(1, m + 1)))


for n in (1, 2):
    sizes = []
    for m in (1, 2, 3):
        def holds(N):
            return 2 ** N <= (2 * comb(m + N, N)) ** n
        stop = next(N for N in range(3 * m, 1000) if not holds(N))
        assert (m + 3 * m + 1) ** 2 < 2 * (3 * m + 1) ** 2
        sizes.append(max(N for N in range(stop) if holds(N)))
    print(f"n = {n}: N*(m, n, 1) for m = 1, 2, 3:", *sizes)
