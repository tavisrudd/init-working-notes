"""The table of the gap: m, 1/(m+1), the general lower bound m!/Sigma, the upper bound m!/(m+1)^(m+1), exact and rounded.

Sigma = sum over s = 1..m+1 of binom(m+1, s) s^(m+1). Run: python3 table.py
"""
from fractions import Fraction
from math import comb, factorial

for m in [*range(1, 9), 19, 99]:
    M = m + 1
    sigma = sum(comb(M, s) * s ** M for s in range(1, M + 1))
    low, high = Fraction(factorial(m), sigma), Fraction(factorial(m), M ** M)
    print(f'm={m}: spacing {1 / M:.3f}, lower bound {float(low):.2g}, upper bound {float(high):.2g}'
          + (f' = {high}, Sigma = {sigma}' if m < 9 else ''))
