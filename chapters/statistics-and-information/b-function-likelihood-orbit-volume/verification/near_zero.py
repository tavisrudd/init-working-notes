"""The law of the three-tangle near 0. Standard library only, about a second.
  python3 near_zero.py           prints the results
  python3 near_zero.py --check   compares them with runs/near_zero.txt

1. Exact: the constant (5/4) * 3 * (7/2) = 105/8.
2. Floating point: P(tau <= t)/t^2, where tau^2 = B1 B2 B3 with independent Beta(1,5/4), Beta(3/2,1), Beta(3/2,5/4), by two routes:
   a double integral over B2 and B3 of the distribution function of B1, and the Mellin integral of E tau^(2s) on a vertical line.
3. The quotient is nonincreasing on a grid and at most 105/8, and (1 - quotient/(105/8) - t log(1/t))/t stays bounded.
"""
import cmath
import math
import sys
from fractions import Fraction as F


def nodes(n=160, width=3.4):
    """Double exponential rule on (0,1): (x, 1-x, weight)."""
    h, out = 2 * width / n, []
    for k in range(n + 1):
        u = -width + k * h
        q = math.pi * math.sinh(u)
        x, y = 1 / (1 + math.exp(-q)), 1 / (1 + math.exp(q))
        out.append((x, y, h * math.pi * math.cosh(u) * x * y))
    return out


RULE = nodes()


def direct(t):
    """E of P(B1 <= t^2/(B2 B3)) with P(B1 <= z) = 1 - (1-z)^(5/4); B2 = u^(2/3) with u uniform."""
    e, total = t * t, 0
    beta = math.gamma(1.5) * math.gamma(1.25) / math.gamma(2.75)
    for x, y, w in RULE:                       # x = B3, density x^(1/2) (1-x)^(1/4) / beta
        cut = min(1, (e / x) ** 1.5)           # for u < cut the probability is 1
        inner = cut
        if cut < 1:
            for p, q, v in RULE:
                u = cut + (1 - cut) * p
                z = min(1, e / (x * u ** (2 / 3)))
                inner += (1 - cut) * v * -math.expm1(1.25 * math.log1p(-z) if z < 1 else -math.inf)
        total += w * math.sqrt(x) * y ** .25 / beta * inner
    return total


def loggamma(z):
    shift = 0
    while z.real < 15:
        shift += cmath.log(z)
        z += 1
    r = 1 / (z * z)
    return (z - .5) * cmath.log(z) - z + .5 * math.log(2 * math.pi) + (1 / 12 - r * (1 / 360 - r * (1 / 1260 - r / 1680))) / z - shift


def mellin(t, c=-.5, height=400, n=40000):
    """(1/2 pi i) int E tau^(2s) t^(-2s) ds/(-s) over Re s = c, by symmetry twice the upper half; trapezoidal rule."""
    e, h, total = 2 * math.log(1 / t), height / n, 0
    top, low = (1, 1.5, 1.5), (2.25, 2.5, 2.75)
    k0 = sum(math.lgamma(b) for b in low) - sum(math.lgamma(a) for a in top)
    for k in range(n + 1):
        s = complex(c, k * h)
        g = sum(loggamma(s + a) for a in top) - sum(loggamma(s + b) for b in low) + k0
        total += (.5 if k in (0, n) else 1) * (cmath.exp(g + s * e) / -s).real
    return total * h / math.pi


def report():
    limit = F(5, 4) * (F(5, 2) - 1) / (F(3, 2) - 1) * (F(11, 4) - 1) / (F(3, 2) - 1)
    assert limit == F(105, 8)
    lines = [f'1. constant {limit} = {float(limit)}; the bound is below 1 for t < {math.sqrt(8 / 105):.4f}']
    for t in (.1, .01, .001):
        a, b = direct(t) / t ** 2, mellin(t) / t ** 2
        assert abs(a / b - 1) < 2e-4, (t, a, b)
        lines.append(f'2. t = {t}: P(tau <= t)/t^2 = {a:.3f}')
    grid = [10 ** (-k / 8) for k in range(33)]
    values = [direct(t) / t ** 2 for t in grid]
    assert abs(values[0] - 1) < 1e-9
    assert all(x < y for x, y in zip(values, values[1:])) and values[-1] < 13.125
    rest = [(1 - v / 13.125 - t * math.log(1 / t)) / t for t, v in zip(grid, values) if t <= .1]
    lines.append(f'3. nonincreasing on 33 points from 1e-4 to 1 and below 105/8; remainder between {min(rest):.2f} t and {max(rest):.2f} t for t <= 0.1')
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    text = report()
    if sys.argv[1:] == ['--check']:
        if open('runs/near_zero.txt').read() != text:
            sys.exit('the stored output differs')
        print('stored output reproduced; both routes agree')
    else:
        print(text, end='')
