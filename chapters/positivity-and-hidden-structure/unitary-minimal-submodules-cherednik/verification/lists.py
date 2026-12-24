"""Finite checks with degrees, in exact arithmetic.

1. For the exceptional groups: the m >= 2 that divide a degree of W, and for each that is not in the table of the chapter a parabolic
   subgroup W' with h(W') >= m of which m divides no degree.
2. The scalar of the sum of the reflections on S^2 V minus the invariant, and the m for which that module is singular in degree two.
3. The fractions a/m, 2 <= a, in lowest terms, m dividing a degree of W, below 1/(k+1), where A_k is the largest parabolic subgroup of type A.
4. For types A, B, D up to rank 40 the lower bounds of the chapter for the lowest degree against K/m - r/2.
5. The m in the table for which m is neither >= h(W') nor a degree of W' for some irreducible parabolic subgroup W'."""
from fractions import Fraction as F
from math import comb, gcd

from hyperplanes import DEGREES, LOW, degrees

PARABOLIC = {'E6': 'A1 A2 A3 A4 A5 D4 D5 E6', 'E7': 'A1 A2 A3 A4 A5 A6 D4 D5 D6 E6 E7', 'E8': 'A1 A2 A3 A4 A5 A6 A7 D4 D5 D6 D7 E6 E7 E8',
             'F4': 'A1 A2 B2 B3 F4', 'H3': 'A1 A2 H2 H3', 'H4': 'A1 A2 A3 H2 H3 H4'}
TABLE = {'E6': [2, 3, 4, 6, 8, 9, 12], 'E7': [2, 3, 4, 6, 8, 12, 14, 18], 'E8': [2, 3, 4, 6, 8, 12, 14, 18, 20, 24, 30],
         'F4': [2, 4, 6, 8, 12], 'H3': [2, 5, 6, 10], 'H4': [2, 5, 6, 10, 12, 15, 20, 30]}
divides = lambda m, t: any(d % m == 0 for d in degrees(t))

for t, table in TABLE.items():
    par = PARABOLIC[t].split(); good = []; out = []
    for m in range(2, max(degrees(t)) + 1):
        bad = [p for p in par if max(degrees(p)) >= m and not divides(m, p)]
        if not bad: good.append(m)
        elif divides(m, t): out.append(f'{m} ({bad[0]})')
    assert good == table
    print(t, 'table', good, '| divisors excluded', ', '.join(out))

for t in TABLE:
    r = int(t[1]); k = sum(degrees(t)) - r
    scalar = F(k * (((r - 2) ** 2 + r) // 2 - 1), r * (r + 1) // 2 - 1); m = (k - scalar) / 2
    assert m == LOW[t]
    print(t, 'scalar on S^2V minus the invariant', scalar, '| singular in degree two for m =', m)

for t in TABLE:
    k = max(int(p[1]) for p in PARABOLIC[t].split() if p[0] == 'A')
    left = sorted({F(a, m) for m in range(3, max(degrees(t)) + 1) if divides(m, t) for a in range(2, m) if gcd(a, m) == 1 and F(a, m) < F(1, k + 1)})
    print(t, f'fractions below 1/{k + 1}:', ', '.join(map(str, left)) or 'none')


def bound_a(n, m): q, s = divmod(n, m - 1); return (m - 1) * comb(q, 2) + q * s
def bound_b(n, m): p = m // 2; q, s = divmod(n, m - 1); return q * (q - 1) * (m - 1) + 2 * q * s + q * p + max(0, s - p + 1)
def bound_d(n, m):
    if m == 3: return 2 * (n // 2) * (n // 2 - 1) + 2 * (n // 2) * (n % 2)
    p = m // 2; q, s = divmod(n, m - 1); return q * (q - 1) * (m - 1) + 2 * q * s + q * (p - 1) + max(0, s - p)


cases = 0
for n in range(3, 42):
    for m in range(3, n + 1): assert bound_a(n, m) > F(n * (n - 1), 2 * m) - F(n - 1, 2); cases += 1
    for m in range(4, 2 * n + 1, 2): assert bound_b(n, m) > F(n * n, m) - F(n, 2); cases += 1
    if n >= 4:
        for m in [3] + list(range(4, 2 * n - 1, 2)): assert bound_d(n, m) > F(n * (n - 1), m) - F(n, 2); cases += 1
print('types A, B, D:', cases, 'cases, the bound is always larger')

for t, table in TABLE.items():
    print(t, 'in the table, but not >= h or a degree for some parabolic subgroup:',
          [m for m in table if any(m < max(degrees(p)) and m not in degrees(p) for p in PARABOLIC[t].split())])
