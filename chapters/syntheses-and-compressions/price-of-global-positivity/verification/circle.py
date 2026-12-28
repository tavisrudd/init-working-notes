"""Exact check of the planar bounds. Run with python3 verification/circle.py."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path


def atan_sum(n, terms):
    """Partial sum for arctan(1/n)."""
    return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(terms))


def g(x, terms):
    """Partial sum for 1-cos(x). Odd counts bound above, even below on [0,pi]."""
    return sum((-1)**(j+1)*x**(2*j)/factorial(2*j) for j in range(1, terms+1))


def check():
    # Machin's formula and alternating remainders.
    lo = F(3141592653589793, 10**15)
    hi = F(3141592653589794, 10**15)
    assert lo < 16*atan_sum(5, 12) - 4*atan_sum(239, 5)
    assert hi > 16*atan_sum(5, 13) - 4*atan_sum(239, 4)
    assert F(7, 6)/(1 + g(hi/7, 13)) > F(106154, 100000)

    raw = Path(__file__).with_name('circle_profile.txt').read_bytes()
    assert sha256(raw).hexdigest() == '7c1306ebfaf4fef496e9a5019226a9ace9e85209a82f88213c726036b698f801'
    f = list(map(int, raw.split()))
    m = len(f)
    assert m == 800 and min(f) >= 0 and sum(f) > 0
    f += [0]*m
    # Cyclic shifts by m-r slots at separation pi-r*h.
    correlation = [sum(x*y for x, y in zip(f, f[m-r:] + f[:m-r]))
                   for r in range(m+1)]
    assert correlation[:3] == [0, 0, 0]
    bound = F(10669, 10000)
    # Divide the rotated second moment by the squared mean.
    gap = [bound*g(lo*r/m, 12) - F(2*m*c, sum(f)**2)
           for r, c in enumerate(correlation)]
    for r in range(2, m):
        left, right = gap[r:r+2]
        assert min(left, right) > 0, r
        if 2*r < m:
            b = bound*(hi/m)**2/2
            t = (left-right+b)/(2*b)
            if 0 < t < 1:
                assert (1-t)*left + t*right - b*t*(1-t) > 0, r
    print('PASS 1.06154 < A_2 <= 1.06690')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions to run this check.')
    check()
