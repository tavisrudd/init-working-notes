"""Exact check of the example on the octahedron.

Kernel K(v) = 1000(1+v) + ((1+v)/2)^20 on the unit sphere in three dimensions. The competitor is
the set of six rational points of the example. All arithmetic is exact (Fraction).

The trace of the inverse kernel matrix is computed in two ways that share only the matrix:
  1. Gauss-Jordan elimination without row exchanges; positive pivots also prove that the
     matrix is positive definite;
  2. the characteristic polynomial by the Faddeev-LeVerrier recursion, tr K^-1 = -c1/c0.
For the octahedron the result is also compared with the closed form of its spectrum.

Command: python3 octahedron.py        Expected output: octahedron.txt
The script stops with an error if any stated inequality fails. Standard library only.
"""
from fractions import Fraction as F

WEIGHT, POWER = 1000, 20


def circle(s):
    """The rational point of the unit circle with half-angle tangent s."""
    return (1 - s * s) / (1 + s * s), 2 * s / (1 + s * s)


def kernel(v):
    return WEIGHT * (1 + v) + ((1 + v) / 2) ** POWER


def matrix(points):
    assert len(set(points)) == len(points)
    assert all(sum(t * t for t in x) == 1 for x in points)
    return [[kernel(sum(s * t for s, t in zip(x, y))) for y in points] for x in points]


def by_elimination(rows):
    n = len(rows)
    work = [row[:] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(rows)]
    for c in range(n):
        pivot = work[c][c]
        assert pivot > 0
        work[c] = [v / pivot for v in work[c]]
        for r in range(n):
            if r != c:
                q = work[r][c]
                work[r] = [x - q * y for x, y in zip(work[r], work[c])]
    return sum(work[i][n + i] for i in range(n))


def by_characteristic_polynomial(rows):
    n = len(rows)
    m, coefficients = [[F(0)] * n for _ in rows], [F(1)]
    for j in range(1, n + 1):
        product = [[sum(rows[i][l] * m[l][k] for l in range(n)) for k in range(n)] for i in range(n)]
        m = [[product[i][k] + (coefficients[-1] if i == k else 0) for k in range(n)] for i in range(n)]
        trace = sum(rows[i][l] * m[l][i] for i in range(n) for l in range(n))
        coefficients.append(-trace / j)
    return -coefficients[-2] / coefficients[-1]


def decimal(x, places=6):
    """Decimal expansion of a positive rational number, cut off, computed with integers."""
    whole = x.numerator * 10 ** places // x.denominator
    return f'{whole // 10 ** places}.{whole % 10 ** places:0{places}d}...'


def inverse_trace(points):
    rows = matrix(points)
    value = by_elimination(rows)
    assert value == by_characteristic_polynomial(rows)
    return value


zero = F(0)
c, b = circle(F(1, 20))
competitor = [(c, zero, b), (c, zero, -b)]
competitor += [(*circle(s), zero) for s in (F(8, 11), F(-8, 11), F(40, 13), F(-40, 13))]
octahedron = [tuple(F(sign) if i == j else zero for j in range(3)) for i in range(3) for sign in (1, -1)]

ours, theirs = inverse_trace(competitor), inverse_trace(octahedron)
top, odd, low = (kernel(F(1)) + 4 * kernel(zero) + kernel(F(-1)), kernel(F(1)) - kernel(F(-1)),
                 kernel(F(1)) + kernel(F(-1)) - 2 * kernel(zero))
assert theirs == 1 / top + 3 / odd + 2 / low
assert low < odd < top and 2 * low == 2 - F(1, 2 ** 18)
assert ours < F(1881, 1000) and theirs > 2 and 4 / ours > F(212, 100)

print('competitor: trace of the inverse', decimal(ours), '< 1.881')
print('octahedron: trace of the inverse', decimal(theirs), '> 2')
print('competitor: sum of the two smallest eigenvalues at least', decimal(4 / ours), '> 2.12')
print('octahedron: sum of the two smallest eigenvalues 2 - 2^-18 =', decimal(2 * low))
print('both methods agree exactly; all inequalities hold')
