"""Exact check of the table for derangements, for the full list and for fresh random draws. Standard library, fractions only.

usage: python3 -B check_table.py

Every upper bound is the two-sided spectral bound at one cut x, which is stored below, so that nothing is optimised here. Every
lower bound is the bound from J places of one unit, with J stored below. Parts:
A. Degrees of the irreducible characters of S_14 and S_15 by the hook formula: the start of the induction for the degrees.
B. The table: lower number <= bound from J places, and bound at x <= upper number.
C. Fresh draws: a line with slope s through (level, upper number) lies above the bound on [0,1]. As both increase, it is enough on a
   cell [a,b] that the bound at b is at most the line at a. The cells are halved where needed. Cuts x are proposed in floating
   point and then used in exact arithmetic.
D. Balanced relabellings of two samples of m, m = 10, 20, 50, 100, 200: bound at x <= stated number.
"""
from fractions import Fraction as F
from math import comb, factorial

LEVELS = (F(1, 100), F(5, 100), F(10, 100))
# n: for each level (lower number, upper number, J, cut x, slope s); no cut: the bound 1/n + 2q(1-1/n), which is linear in q
TABLE = {
    20: (('5.00', '6.90', 1, None, None), ('9.49', '12.38', 2, '0.09401', '1.245'), ('14.24', '18.30', 3, '0.15080', '1.141')),
    30: (('3.33', '5.11', 1, '0.03310', '1.49'), ('7.24', '10.32', 3, '0.08236', '1.205'), ('12.88', '16.09', 4, '0.13786', '1.118')),
    50: (('2.00', '3.63', 1, '0.02523', '1.41'), ('6.53', '8.59', 4, '0.07232', '1.159'), ('11.75', '14.19', 6, '0.12645', '1.092')),
    100: (('1.97', '2.49', 2, '0.01894', '1.30'), ('5.93', '7.16', 6, '0.06371', '1.109'), ('10.88', '12.56', 11, '0.11646', '1.062')),
    200: (('1.49', '1.87', 3, '0.01538', '1.21'), ('5.47', '6.32', 11, '0.05851', '1.072'), ('10.44', '11.59', 21, '0.11032', '1.041')),
}
BALANCED = {
    10: (('7.16', None), ('13.48', '0.10031'), ('19.50', '0.15799')),
    20: (('4.41', '0.02942'), ('9.52', '0.07780'), ('15.22', '0.13277')),
    50: (('2.52', '0.01915'), ('7.21', '0.06401'), ('12.62', '0.11683')),
    100: (('1.88', '0.01544'), ('6.34', '0.05860'), ('11.61', '0.11043')),
    200: (('1.53', '0.01331'), ('5.82', '0.05535'), ('11.00', '0.10652')),
}


def derangements(n):
    a, b = 1, 0
    for k in range(2, n + 1):
        a, b = b, (k - 1) * (a + b)
    return b


def round_up(r, digits=15):
    """A short fraction that is at least r."""
    return F(-((-r.numerator * 10 ** digits) // r.denominator), 10 ** digits)


def cut(x, q, lo, hi):
    """The two-sided spectral bound; the eigenvalues on functions of sum 0 lie in [-lo, hi]."""
    u = x - q + (lo - hi) * x / 2
    v = ((lo + hi) / 2) ** 2 * x * (1 - x)
    return x + v / (u * u + v) if u > 0 and 0 < x < 1 else F(1)


def linear(q, lo):
    return (2 * q + lo) / (1 + lo)


def degrees(n):
    """Degrees of the partitions of n with n - mu_1 >= 3 and n - mu'_1 >= 3."""
    def partitions(rest, largest):
        if not rest:
            yield ()
        for part in range(min(rest, largest), 0, -1):
            for tail in partitions(rest - part, part):
                yield (part,) + tail
    for mu in partitions(n, n):
        if n - mu[0] >= 3 and n - len(mu) >= 3:
            columns = [sum(part > j for part in mu) for j in range(mu[0])]
            hooks = 1
            for i, part in enumerate(mu):
                for j in range(part):
                    hooks *= part - j + columns[j] - i - 1
            yield factorial(n) // hooks


def spectrum(n):
    """Bounds for the least and the largest eigenvalue of the derangements on functions of mean 0, n >= 14."""
    e = F(comb(n, 2) * derangements(n - 2), derangements(n))
    return F(1, n - 1), round_up(max(2 * e / (n * (n - 3)), 2 * (1 - e) / ((n - 1) * (n - 2))))


# Multiples of 1/GRID are multiples of 1/n! for n >= 20.
GRID = 2 ** 8 * 5 ** 4
assert factorial(20) % GRID == 0


def on_grid(x):
    return F(round(float(x) * GRID), GRID)


def line_above(claim, level, slope, lo, hi):
    lo_, hi_ = float(lo), float(hi)
    cells = 0

    def proposal(q):
        def f(x):
            u = x - q + (lo_ - hi_) * x / 2
            v = ((lo_ + hi_) / 2) ** 2 * x * (1 - x)
            return x + v / (u * u + v) if u > 0 else 2.
        a, b = q, 1.
        for _ in range(4):
            step = (b - a) / 40
            best = min((a + step * i for i in range(1, 40)), key=f)
            a, b = max(q, best - step), min(1., best + step)
        return best

    def holds(a, b, depth):
        nonlocal cells
        line = claim + slope * (a - level)
        if line >= 1:
            cells += 1
            return True
        if linear(b, lo) <= line or (b < 1 and cut(on_grid(proposal(float(b))), b, lo, hi) <= line):
            cells += 1
            return True
        middle = (a + b) / 2
        return depth > 0 and holds(a, middle, depth - 1) and holds(middle, b, depth - 1)

    ok = slope >= 0 and all(holds(F(i, 64), F(i + 1, 64), 20) for i in range(64))
    return ok, cells


def main():
    for n in (14, 15):
        least, bound = min(degrees(n)), n * (n - 1) * (n - 5) // 6
        assert least >= bound
        print(f'A. S_{n}: least degree {least} >= {bound}')
    for n, row in TABLE.items():
        d = derangements(n)
        lo, hi = spectrum(n)
        for level, (lower, upper, places, x, slope) in zip(LEVELS, row):
            k = (level.numerator * (d + 1)) // level.denominator
            below = F(places, n) * min(F(1), F(k) / (1 + F(d * (places - 1), n - 1)))
            above = linear(level, lo) if x is None else cut(on_grid(x), level, lo, hi)
            assert F(lower) / 100 <= below <= above <= F(upper) / 100
            text = f'B. n = {n}, level {int(level * 100)}%: {lower} to {upper} percent'
            if slope is None:
                print(text + '; C. linear bound, any number of fresh draws')
                continue
            ok, cells = line_above(F(upper) / 100, level, F(slope), lo, hi)
            assert ok, (n, level)
            print(text + f'; C. line with slope {slope}, any number of fresh draws, {cells} cells')
    for m, row in BALANCED.items():
        a, size = m // 2, comb(2 * m, m)
        values = [F((-1) ** i * comb(2 * i, i) * comb(m - 2 * i, a - i), comb(m, a) * comb(m, i)) for i in range(1, a + 1)]
        lo, hi = -min(values), round_up(max(values))
        assert lo == F(1, 2 * (m - 1)) and max(values) == values[1]
        for level, (upper, x) in zip(LEVELS, row):
            above = linear(level, lo) if x is None else cut(F(-((-F(x) * size) // 1), size), level, lo, hi)
            assert above <= F(upper) / 100
        print(f'D. balanced, two samples of {m}: at most ' + ', '.join(upper for upper, _ in row) + ' percent at 1%, 5%, 10%')
    print('all checks passed')


if __name__ == '__main__':
    main()
