#!/usr/bin/env python3
"""The exact inflation of the kernel with four outcomes, alone and beside its own copy.

M is the matrix of the kernel P in the theorem "Up to three outcomes inflations multiply", L = M/(pi pi).
1/S(P) is the least value of h^T L h over probability vectors h, and 1/S(P x P) is that of the matrix L x L.
A minimiser h with support D is interior to its face, so (L x L)_D h is constant. If every principal submatrix is
regular, h is a multiple of the solution z of (L x L)_D z = 1, and the quotient is the sum of the entries of z.
So the largest such sum over all D with z > 0 is the inflation. All arithmetic is exact, in fractions.

run: uv run --no-project --python 3.14 python check_two_copies.py
"""
from fractions import Fraction as F
from itertools import product

M = [[F(v, 120) for v in row] for row in ((24, 0, 0, 16), (0, 24, 16, 0), (0, 16, 3, 1), (16, 0, 1, 3))]
pi = [sum(row) for row in M]
assert sum(pi) == 1 and all(M[x][y] == M[y][x] for x in range(4) for y in range(4))
L = [[M[x][y] / (pi[x] * pi[y]) for y in range(4)] for x in range(4)]


def solve(A):
    """The vector z with A z = 1, or None if A is singular."""
    n = len(A)
    A = [list(row) + [F(1)] for row in A]
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c]), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for r in range(n):
            if r != c:
                A[r] = [a - A[r][c] * b for a, b in zip(A[r], A[c])]
    return [row[-1] for row in A]


def inflation(A, symmetries):
    """Largest sum of a positive solution over all supports, its support, and the number of classes of supports."""
    n = len(A)
    assert all(A[x][y] == A[s[x]][s[y]] for s in symmetries for x in range(n) for y in range(n))
    seen, classes, best = bytearray(1 << n), 0, (F(0), None)
    for mask in range(1, 1 << n):
        if seen[mask]:
            continue
        classes, todo = classes + 1, [mask]
        seen[mask] = 1
        while todo:
            m = todo.pop()
            for s in symmetries:
                image = sum(1 << s[x] for x in range(n) if m >> x & 1)
                if not seen[image]:
                    seen[image] = 1
                    todo.append(image)
        D = [x for x in range(n) if mask >> x & 1]
        z = solve([[A[x][y] for y in D] for x in D])
        assert z is not None, 'singular principal submatrix'
        if min(z) > 0:
            best = max(best, (sum(z), D))
    return best[0], best[1], classes


value, D, classes = inflation(L, [])
print(f'one copy: S(P) = {value}, {classes} supports')
assert value == F(5, 3)

f = {(0, 0): 5, (1, 1): 5, (2, 3): 72, (3, 2): 72}
mean = sum(pi[a] * pi[b] * v for (a, b), v in f.items())
form = sum(M[a][c] * M[b][d] * v * w for ((a, b), v), ((c, d), w) in product(f.items(), repeat=2))
print(f'two copies, the statistic of the proof: mean {mean}, form {form}, quotient {mean**2 / form}')
assert (mean, form) == (F(46, 9), F(46, 5))

# The exchange (1 2)(3 4) of outcomes in either copy, and the exchange of the copies.
flip = (1, 0, 3, 2)
symmetries = [[4 * flip[i // 4] + i % 4 for i in range(16)], [4 * (i // 4) + flip[i % 4] for i in range(16)],
              [4 * (i % 4) + i // 4 for i in range(16)]]
LL = [[L[a // 4][b // 4] * L[a % 4][b % 4] for b in range(16)] for a in range(16)]
value, D, classes = inflation(LL, symmetries)
print(f'two copies: S(P x P) = {value}, on the support {[(i // 4 + 1, i % 4 + 1) for i in D]}, {classes} classes of supports')
assert value == F(230, 81) == mean**2 / form
print('all checks passed')
