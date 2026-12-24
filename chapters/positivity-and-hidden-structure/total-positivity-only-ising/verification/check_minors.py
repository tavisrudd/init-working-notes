"""Exact checks for the theorem on three by three minors, rows 0,1,2 and columns 5,4,3 on six points in cyclic order.
uv run --no-project --with sympy==1.14.0 python check_minors.py
1. Hexagon, all odds x: Z^3 det = q^6 x^8 (q-2)(q+x)^2(q+2x)^2, by enumeration of all edge sets and from the closed form for the entries.
   The numbers 33/64, 19/64, 15/64 and -9/65536 for percolation at 1/2, and 123/365, 45/365, 27/365 and 0 for the Ising model.
2. Hexagon with the chord 15: the coefficient of t01 t12^2 t23^2 t34 t45 t50 t15^2 in Z^3 det is -q^9 (q-2), and along t_e = s^(w_e)
   this monomial has a larger exponent than every other monomial that occurs. The exponents do not involve q.
3. One choice of odds for q = 3 with a negative determinant.
"""
from fractions import Fraction as F

import sympy as sp
from sympy import ZZ
from sympy.polys.rings import ring


def weights(edges, odds, q, one):
    """Z and the matrix of Z P(a_i, b_j)."""
    matrix, total = [[one * 0] * 3 for _ in range(3)], one * 0
    for mask in range(1 << len(edges)):
        part, w = list(range(6)), one
        for e, (u, v) in enumerate(edges):
            if mask >> e & 1:
                w *= odds[e]
                a, b = part[u], part[v]
                part = [a if c == b else c for c in part]
        w *= q ** len(set(part))
        total += w
        for i in range(3):
            for j in range(3):
                if part[i] == part[5 - j]:
                    matrix[i][j] += w
    return total, matrix


def det(m):
    return sum(m[0][i] * (m[1][(i + 1) % 3] * m[2][(i + 2) % 3] - m[1][(i + 2) % 3] * m[2][(i + 1) % 3]) for i in range(3))


hexagon = [(i, (i + 1) % 6) for i in range(6)]

R, q, x = ring('q,x', ZZ)
_, m = weights(hexagon, [x] * 6, q, R(1))
y = q + x
z = {d: x**d * y**(6 - d) + x**(6 - d) * y**d + (q - 2) * x**6 for d in (1, 2, 3)}
assert m == [[z[1], z[2], z[3]], [z[2], z[3], z[2]], [z[3], z[2], z[1]]]
assert det(m) == q**6 * x**8 * (q - 2) * (q + x)**2 * (q + 2 * x)**2
print('hexagon: Z^3 det =', sp.factor(det(m).as_expr()))

for value, entries, result in ((1, ['33/64', '19/64', '15/64'], F(-9, 65536)), (2, ['123/365', '45/365', '27/365'], F(0))):
    total, m = weights(hexagon, [F(1)] * 6, F(value), F(1))
    assert [c / total for c in m[0]] == [F(e) for e in entries] and det(m) / total**3 == result
    if value == 1:
        assert all(m[a][c] * m[b][d] > m[a][d] * m[b][c] for a in range(3) for b in range(a + 1, 3) for c in range(3) for d in range(c + 1, 3))
    print('hexagon, odds 1, q =', value, 'first row', entries, 'determinant', result)

R, q, *t = ring('q,t01,t12,t23,t34,t45,t50,t15', ZZ)
_, m = weights(hexagon + [(1, 5)], t, q, R(1))
coefficients = {}
for monomial, c in det(m).terms():
    coefficients.setdefault(monomial[1:], {})[monomial[0]] = int(c)
mu, w = (1, 2, 2, 1, 1, 1, 2), (-1, 20, -20, -20, -20, -20, 2)
assert coefficients[mu] == {10: -1, 9: 2}
exponent = {k: sum(a * b for a, b in zip(k, w)) for k in coefficients}
others = max(e for k, e in exponent.items() if k != mu)
assert others < exponent[mu]
print('chord 15:', len(coefficients), 'monomials, coefficient -q^10 + 2q^9, exponent', exponent[mu], 'largest other exponent', others)

total, m = weights(hexagon + [(1, 5)], [F(v) for v in (10, 10, 10, 1, 1, 1, 10)], F(3), F(1))
assert det(m) < 0
print('chord 15, q = 3, odds 10,10,10,1,1,1,10: Z^3 det =', det(m), 'determinant', float(det(m) / total**3))
