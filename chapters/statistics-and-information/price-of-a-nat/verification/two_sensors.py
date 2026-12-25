"""Exact check of the two-sensor example.

Signal: scalar Ornstein-Uhlenbeck, rate 1, variance 1. Sensors: dY_i = (-a_i Y_i + X) dt + sqrt(2 eps) dB_i, a = (1/2, 1), eps = 1/1000 or 1/40.
Verifies in rational arithmetic that the stated covariance of (X, Y_1, Y_2) solves the stationary equation A S + S A^T = 2 D and is positive
definite, and computes from it L = exp(2I) - 1 and the entropy flow sigma = sum_i (E(X - a_i Y_i)^2 / eps - a_i).
eps = 1/1000: L exceeds the larger rate 1 and stays below the sum 3/2.
eps = 1/40: L < 1, but sigma is below L (a + 1) / (a - L) at a = 1. With the sum, a = 3/2, the bound holds in both cases.
"""
from fractions import Fraction as F


def sensors(e):
    a, b = F(1, 2), F(1)
    c1, c2 = F(2, 3), F(1, 2)
    s11, s22, s12 = (c1 + e) / a, (c2 + e) / b, (c1 + c2) / (a + b)
    A = [[1, 0, 0], [-1, a, 0], [-1, 0, b]]
    D = [1, e, e]
    S = [[F(1), c1, c2], [c1, s11, s12], [c2, s12, s22]]
    R = range(3)
    assert all(sum(A[i][k] * S[k][j] + S[i][k] * A[j][k] for k in R) == (2 * D[i] if i == j else 0) for i in R for j in R)
    det = s11 * s22 - s12**2
    q = (c1**2 * s22 - 2 * c1 * c2 * s12 + c2**2 * s11) / det  # share of Var X explained by Y: 1 - exp(-2I)
    assert s11 > 0 and det > 0 and 0 < q < 1
    sigma = sum((1 - 2 * r * c + r**2 * s) / e - r for r, c, s in ((a, c1, s11), (b, c2, s22)))
    assert sigma == F(7, 6) / e
    return q / (1 - q), sigma


def bound(L, a):
    return L * (a + 1) / (a - L)


L, sigma = sensors(F(1, 1000))
assert L == F(1538250, 1056331) and 1 < L < F(3, 2) and sigma >= bound(L, F(3, 2))
print('eps = 1/1000: covariance verified, L =', L)
L, sigma = sensors(F(1, 40))
assert L == F(3930, 3931) and sigma == F(140, 3) and bound(L, 1) == 7860 and sigma >= bound(L, F(3, 2))
print('eps = 1/40: covariance verified, L =', L, ' sigma =', sigma, ' bound with a = 1:', bound(L, 1))
