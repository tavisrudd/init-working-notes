"""Exact checks for the section on four points of a metric space. Standard library, rational arithmetic, a few seconds. No proof uses them.
  1. The determinant with zero diagonal and its factorisation, at all triples of integers 1..12 for (alpha, beta, gamma).
  2. Integer metrics on four points with distances 1..6: at the square bases q = 4, 9/4 and 25/16 the matrix (q^d) never has exactly one
     positive eigenvalue if the inequality of strong hyperbolicity fails. (Square bases keep q^(half sums) rational.)
  3. The four ends of paths of h edges at the diamond: for q = 39/10, 399/100 the least h with exactly one positive eigenvalue; none at q = 4.
Run: python3 -B check_four_points.py"""
from fractions import Fraction as F
from itertools import combinations, product


def positive(M):
    """number of positive eigenvalues of a symmetric rational matrix, by exact congruence"""
    M = [[F(x) for x in r] for r in M]
    p = 0
    while M:
        k = len(M)
        i = next((i for i in range(k) if M[i][i]), None)
        if i is None:
            pair = next(((i, j) for i in range(k) for j in range(i) if M[i][j]), None)
            if pair is None:
                return p
            i, j = pair
            for c in range(k):
                M[i][c] += M[j][c]
            for r in range(k):
                M[r][i] += M[r][j]
        v = M[i][i]
        p += v > 0
        rest = [r for r in range(k) if r != i]
        M = [[M[r][c] - M[r][i] * M[i][c] / v for c in rest] for r in rest]
    return p


def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)) if M[0][j])


for a, b, c in product(range(1, 13), repeat=3):
    # opposite entries 13,24 have product a^2, 12,34 product b^2, 14,23 product c^2
    N = [[0, b * b, a * a, c * c], [b * b, 0, 1, 1], [a * a, 1, 0, 1], [c * c, 1, 1, 0]]
    assert det(N) == -(a + b + c) * (-a + b + c) * (a - b + c) * (a + b - c)
print('1 determinant and factorisation agree at', 12 ** 3, 'triples')

pairs = list(combinations(range(4), 2))
metrics = []
for v in product(range(1, 7), repeat=6):
    d = dict(zip(pairs, v))
    g = lambda i, j: 0 if i == j else d[min(i, j), max(i, j)]
    if all(g(i, j) <= g(i, k) + g(k, j) for i, j in pairs for k in range(4)):
        metrics.append([[g(i, j) for j in range(4)] for i in range(4)])
for root in (F(2), F(3, 2), F(5, 4)):
    fails = bad = good = 0
    for d in metrics:
        s = sorted((d[0][1] + d[2][3], d[0][2] + d[1][3], d[0][3] + d[1][2]))
        strong = root ** s[2] < root ** s[1] + root ** s[0]
        one = positive([[root ** (2 * x) for x in r] for r in d]) == 1
        fails += not strong
        bad += one and not strong
        good += one
    assert bad == 0
    print('2 base', root ** 2, ':', len(metrics), 'metrics, one positive eigenvalue for', good, ', inequality fails for', fails, ', both for', bad)

D = [[0, 1, 2, 1], [1, 0, 1, 1], [2, 1, 0, 1], [1, 1, 1, 0]]
ends = lambda h: [[0 if i == j else D[i][j] + 2 * h for j in range(4)] for i in range(4)]
for q in (F(39, 10), F(399, 100)):
    h = next(h for h in range(40) if positive([[q ** x for x in r] for r in ends(h)]) == 1)
    print('3 base', q, ': least h', h)
assert all(positive([[F(4) ** x for x in r] for r in ends(h)]) > 1 for h in range(30))
print('3 base 4 : more than one positive eigenvalue for h = 0..29')
print('all checks passed')
