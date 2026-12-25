"""The table of levels. For m calibration points, k scores and a target alpha, each rule gives the largest j such that
calibrating every score at the level j/(m+1) keeps the miss probability after the choice at most alpha:
  Gamma mean        E max of k independent Gamma(j) variables <= alpha (m+1)
  closed form       j + sqrt(2 j log k) + log k <= alpha (m+1)
  integrated union  (m+1) * integral over [0,1] of min(1, k P(Beta(j, m+1-j) > b)) db <= alpha (m+1)
  union on level    k j <= alpha (m+1)
Both integrals are of nonincreasing functions, so the left and the right Riemann sums enclose them. The grid is refined
until the enclosure lies on one side of alpha (m+1). Floating point; the enclosures are far wider than its error.

python3 -B levels.py                      prints the table and the enclosures for the example of the text
python3 -B levels.py --check levels.txt   reads a table and tests only that j passes and j+1 fails, for each integral
"""
import sys
from fractions import Fraction
from math import exp, log, sqrt


def poisson_below(j, x):
    """P(Gamma(j) > x) = P(Poisson(x) < j)"""
    t = c = exp(-x)
    for i in range(1, j):
        t *= x/i
        c += t
    return min(c, 1.0)


def binomial_below(j, m, b):
    """P(Beta(j, m+1-j) > b) = P(Bin(m, b) < j)"""
    t = c = (1-b)**m
    r = b/(1-b)
    for i in range(1, j):
        t *= r*(m-i+1)/i
        c += t
    return min(c, 1.0)


def enclose(g, lo, hi, tail, n):
    """Bounds for the integral of a nonincreasing g <= 1 from 0 on; tail bounds the part above hi."""
    h = (hi-lo)/n
    values = [g(lo+h*i) for i in range(n+1)]
    s = sum(values)
    return lo*values[0]+h*(s-values[0]), lo+h*(s-values[-1])+tail


def gamma_mean(j, k, m, n):
    lo, hi = max(0.0, j-7*sqrt(j)), j+12*sqrt(j)+45
    # the integral of P(Gamma(j) > x) over x > hi is at most j P(Gamma(j+1) > hi)
    return enclose(lambda x: 1-(1-poisson_below(j, x))**k, lo, hi, k*j*poisson_below(j+1, hi), n)


def union_mean(j, k, m, n):
    p = j/(m+1)
    s = sqrt(p/(m+1))
    lo, hi = max(0.0, p-7*s), min(0.999, p+(12*s+45/(m+1)))
    g = lambda b: min(1.0, k*binomial_below(j, m, b))
    a, b = enclose(g, lo, hi, g(hi), n)
    return (m+1)*a, (m+1)*b


def fits(mean, j, k, m, limit):
    if j == 0:
        return True
    n = 250
    while True:
        a, b = mean(j, k, m, n)
        if b <= limit:
            return True
        if a > limit:
            return False
        n *= 4
        assert n < 10**7, 'too close to the limit'


def largest(test, limit):
    lo, hi = 0, int(limit)+1
    while hi-lo > 1:
        j = (lo+hi)//2
        lo, hi = (j, hi) if test(j) else (lo, j)
    return lo


def table():
    print('m    alpha  k   | uncorrected | Gamma mean | closed form | integrated union | union on level')
    for m, alpha in ((199, '1/10'), (999, '1/20'), (999, '1/10')):
        for k in (2, 5, 10, 50):
            c = Fraction(alpha)*(m+1)
            f = float(c)
            cells = [int(c), largest(lambda j: fits(gamma_mean, j, k, m, f), f),
                     largest(lambda j: j+sqrt(2*j*log(k))+log(k) <= f, f),
                     largest(lambda j: fits(union_mean, j, k, m, f), f), int(c/k)]
            print(f'{m:<4} {alpha:<6} {k:<3} | ' + ' | '.join(map(str, cells)))
    print('m = 999, k = 10, limit 100, enclosures:')
    for name, mean, j in (('Gamma mean', gamma_mean, 85), ('Gamma mean', gamma_mean, 86),
                          ('integrated union', union_mean, 84), ('integrated union', union_mean, 85)):
        a, b = mean(j, 10, 999, 64000)
        print(f'{name}, j = {j}: between {a:.3f} and {b:.3f}')


def check(path):
    rows = [line for line in open(path) if line[:1].isdigit()]
    for line in rows:
        head, *cells = line.split('|')
        m, alpha, k = head.split()
        m, k, c = int(m), int(k), Fraction(alpha)*(int(m)+1)
        full, race, closed, union, level = map(int, cells)
        assert full == int(c) and level == int(c/k)
        rule = lambda j: j+sqrt(2*j*log(k))+log(k)
        assert rule(closed) <= c < rule(closed+1)
        for mean, j in ((gamma_mean, race), (union_mean, union)):
            assert fits(mean, j, k, m, float(c)) and not fits(mean, j+1, k, m, float(c))
    assert len(rows) == 12
    print('all rows ok')


if sys.argv[1:2] == ['--check']:
    check(sys.argv[2])
else:
    table()
