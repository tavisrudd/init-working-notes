"""Checks the limit laws of the section "Reading the reported number" on finite ranges. No proof uses it.

1. Coin tosses, exact rational arithmetic, r = 1..80: for P_k = binom(r+k-1,k) 2^-(r+k) the modes of r+k are {1} for r = 1
   and {2r-2, 2r-1} for r >= 2, and the sum of P_k over k < r is 1/2.
2. Finitely many components. P_k = binom(m,k) sum_i (-1)^i binom(k,i) (m/(2m-k+i))^b, k = 0..m, the mixture of binomial laws.
   Exact for integers b = 1..8 and m = 1..14; with 80 digits for b = 1/20, 2/20, ..., 8 and the same m, without the
   integers. Tests: the P_k add up to 1, they increase and then decrease, and P_0 is the largest if and only if
   b <= log((m+1)/m)/log(2m/(2m-1)).
Standard library only.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
from math import comb

getcontext().prec = 80
TINY = Decimal(10)**-50


def coin():
    for r in range(1, 81):
        p = [Fraction(comb(r + k - 1, k), 2**(r + k)) for k in range(4*r + 5)]
        modes = {r + k for k, q in enumerate(p) if q == max(p)}
        assert modes == ({1} if r == 1 else {2*r - 2, 2*r - 1})
        assert sum(p[:r]) == Fraction(1, 2)
    print('coin tosses, r = 1..80: modes and median as stated')


def law(m, power):
    return [comb(m, k)*sum((-1)**i*comb(k, i)*power(m, 2*m - k + i) for i in range(k + 1)) for k in range(m + 1)]


def unimodal(p, tiny):
    steps = [b - a for a, b in zip(p, p[1:])]
    falling = False
    for step in steps:
        if falling and step > tiny:
            return False
        falling = falling or step < -tiny
    return True


def critical(m):
    return (Decimal(m + 1)/m).ln()/(Decimal(2*m)/(2*m - 1)).ln()


def finite():
    cases = 0
    for m in range(1, 15):
        for b in range(1, 9):
            p = law(m, lambda u, v: Fraction(u, v)**b)
            assert sum(p) == 1 and unimodal(p, 0)
            assert (p[0] == max(p)) == (Fraction(2*m, 2*m - 1)**b <= Fraction(m + 1, m))
            cases += 1
        for j in range(1, 161):
            if j % 20 == 0:
                continue
            b = Decimal(j)/20
            p = law(m, lambda u, v: (b*(Decimal(u)/v).ln()).exp())
            assert abs(sum(p) - 1) < TINY and unimodal(p, TINY)
            assert abs(b - critical(m)) > TINY
            assert (p[0] >= max(p) - TINY) == (b < critical(m))
            cases += 1
    print(f'finitely many components, m = 1..14: {cases} cases as stated')
    print('b_*(m) for m = 1, 2, 3, 5, 10, 100:', ' '.join(f'{critical(m):.4f}' for m in (1, 2, 3, 5, 10, 100)))


coin()
finite()
print('all checks passed')
