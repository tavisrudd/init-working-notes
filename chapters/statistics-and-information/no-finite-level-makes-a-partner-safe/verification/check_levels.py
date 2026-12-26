"""Exact checks for two partners of level 1, in rational arithmetic with the Python standard library.

A partner with the outcomes 0 (silent), 1, ..., n is given by a symmetric tensor T >= 0 of order three. Its table is
M'_ij = sum_k T_ijk, divided by the sum of all entries. If every slice (T_ijk)_ij is positive semidefinite, the partner
is of level 1. For the walk on the pentagon and for the Schlaefli walk the program builds T, proves by symmetric
elimination that all slices are positive semidefinite, and evaluates the quotient of one joint statistic, which is 1 at
the pairs (x, x) with x >= 1 and zero elsewhere. That quotient is a lower bound for the inflation beside the partner.

Run: python3 -B check_levels.py          The last line is "all checks passed".
"""
from fractions import Fraction as Fr
from itertools import combinations, product


def psd(M):
    """Exact test of positive semidefiniteness of a symmetric matrix."""
    M = [r[:] for r in M]
    n = len(M)
    for k in range(n):
        d = M[k][k]
        if d < 0 or (d == 0 and any(M[k][j] != 0 for j in range(k, n))):
            return False
        if d == 0:
            continue
        for i in range(k + 1, n):
            if M[i][k] != 0:
                f = M[i][k] / d
                for j in range(k, n):
                    M[i][j] -= f * M[k][j]
    return True


assert psd([[Fr(1), Fr(1)], [Fr(1), Fr(1)]]) and not psd([[Fr(1), Fr(2)], [Fr(2), Fr(1)]])
assert not psd([[Fr(0), Fr(1)], [Fr(1), Fr(5)]])


def level_one_effect(M, N, p):
    """M: table of the test, N: table of a valid partner, both with uniform law. Returns the quotient described above."""
    n = len(M)
    q = Fr(1, n)
    for A in (M, N):
        assert sum(map(sum, A)) == 1 and all(sum(r) == q for r in A) and min(map(min, A)) >= 0
        assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n))

    def tau(x, y, z):       # sum_j v_j(x) v_j(y) v_j(z) with v_j = 1 + e_j
        return Fr(n + 3 + (x == y) + (y == z) + (x == z) + (x == y == z))

    m = n + 1
    T = [[[None] * m for _ in range(m)] for _ in range(m)]
    for i, j, k in product(range(m), repeat=3):
        a = [t - 1 for t in (i, j, k) if t > 0]
        T[i][j][k] = (Fr(1) if not a else p * q if len(a) == 1 else p**2 * N[a[0]][a[1]] if len(a) == 2
                      else p**3 * tau(*a))
    for i, j, k in product(range(m), repeat=3):
        assert T[i][j][k] == T[j][i][k] == T[i][k][j] >= 0
    assert all(psd(T[k]) for k in range(m)), "a slice is not positive semidefinite"
    R = [[sum(T[i][j]) for j in range(m)] for i in range(m)]
    total = sum(map(sum, R))
    R = [[x / total for x in r] for r in R]
    law = [sum(r) for r in R]
    mean = sum(law[1:]) * q
    form = sum(M[x][y] * R[x + 1][y + 1] for x in range(n) for y in range(n))
    return mean**2 / form


def digits(e):
    """The number rounded down to four decimal places."""
    return "%d.%04d" % divmod(int(e * 10**4), 10**4)


# The pentagon. C joins neighbours, D points at distance two. The number 309/500 is just below (sqrt 5 - 1)/2.
C = [[int((i - j) % 5 in (1, 4)) for j in range(5)] for i in range(5)]
D = [[int((i - j) % 5 in (2, 3)) for j in range(5)] for i in range(5)]
M = [[Fr((i == j) + C[i][j], 15) for j in range(5)] for i in range(5)]
b = Fr(309, 500)
N = [[((i == j) + b * D[i][j]) / (5 * (1 + 2 * b)) for j in range(5)] for i in range(5)]
assert psd(N)
e = level_one_effect(M, N, Fr(1, 10**7))
assert e > Fr(134, 100) and e**2 < Fr(9, 5)
print("pentagon: beside a partner of level 1 with 6 outcomes the quotient is", digits(e), "> 1.34")

# The Schlaefli graph: the 27 lines a_i, b_i, c_ij of a cubic surface, joined if they meet.
L = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", s) for s in combinations(range(6), 2)]


def meet(u, v):
    if u == v:
        return 0
    (s, i), (t, j) = u, v
    if s == t:
        return int(s == "c" and not set(i) & set(j))
    if {s, t} == {"a", "b"}:
        return int(i != j)
    if s == "c":
        i, j = j, i
    return int(i in j)


n = 27
B = [[meet(u, v) for v in L] for u in L]
assert all(sum(r) == 10 for r in B)
for i, j in combinations(range(n), 2):
    assert sum(B[i][k] * B[j][k] for k in range(n)) == (1 if B[i][j] else 5)
M = [[Fr(2 * (i == j) + B[i][j], 12 * n) for j in range(n)] for i in range(n)]
N = [[(Fr(int(i == j)) + Fr(int(i != j and not B[i][j]), 2)) / 243 for j in range(n)] for i in range(n)]
assert psd(N)
e = level_one_effect(M, N, Fr(1, 10**10))
assert Fr(199, 100) < e < 2
print("Schlaefli walk: beside a partner of level 1 with 28 outcomes the quotient is", digits(e), "> 1.99")
print("all checks passed")
