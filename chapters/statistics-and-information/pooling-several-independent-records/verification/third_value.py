#!/usr/bin/env python3
"""Check the certificate for the proposition on the third largest probability (label prop:third-value).

  python3 -B third_value.py --check third_value_cert.json

Q has the probabilities 1/2, 3/10, 1/5 and the record A has 1/2, 1/3, 1/6. A second record F is independent of (A, Q).
The program proves two bounds, in bits, for the largest information when every smaller pool is independent of Q:
  upper  F = (1/3, 1/3, 1/3): below 1.17680. The certificate holds dual tables u_x(a, c). The sum of u over a balanced
         family is at least its information for every ray listed in rays_3x3x3.txt. That this list is complete is
         checked by rays.py.
  lower  F = (1/3, 1/3, 1/6, 1/6): above 1.17720. The certificate holds balanced families with rational weights whose
         mean is the product law for each answer.
Tables, weights and dual tables are exact fractions. Logarithms are computed to 50 digits; the least slack is far larger.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
import json
import sys

getcontext().prec = 50
HERE = Path(__file__).resolve().parent
R3 = range(3)


def dec(y):
    y = Fraction(y)
    return Decimal(y.numerator) / Decimal(y.denominator)


def load_rays():
    """Each line holds the table for answer 0 (9 entries) and, for answers 1 and 2, four coordinates of the difference."""
    families = []
    for line in (HERE / 'rays_3x3x3.txt').read_text().splitlines():
        t = line.split()
        if len(t) != 18 or t[0] != '0':
            continue
        v = list(map(int, t[1:]))
        family = []
        for x in R3:
            m = [v[3 * i:3 * i + 3] for i in R3]
            if x:
                w = v[9 + 4 * (x - 1):13 + 4 * (x - 1)]
                for a in range(2):
                    for b in range(2):
                        e = w[2 * a + b]
                        m[a][b] += e
                        m[2][b] -= e
                        m[a][2] -= e
                        m[2][2] += e
            family.append(m)
        families.append(family)
    return families


def information(family, p):
    total = Decimal(0)
    for i in range(len(family[0])):
        for j in range(len(family[0][0])):
            mean = sum(p[x] * family[x][i][j] for x in R3)
            for x in R3:
                if family[x][i][j]:
                    total += dec(p[x] * family[x][i][j]) * dec(Fraction(family[x][i][j]) / mean).ln()
    return total / Decimal(2).ln()


def balanced(family):
    lines = [([sum(row) for row in m], [sum(col) for col in zip(*m)]) for m in family]
    return all(e >= 0 for m in family for row in m for e in row) and all(line == lines[0] for line in lines)


def main(name):
    data = json.loads((HERE / name).read_text())
    p = list(map(Fraction, data['p']))
    alpha = list(map(Fraction, data['A']))
    assert p == [Fraction(1, 2), Fraction(3, 10), Fraction(1, 5)]
    assert alpha == [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)]

    upper = data['upper']
    law = list(map(Fraction, upper['F']))
    assert law == [Fraction(1, 3)] * 3
    u = [[[Fraction(e) for e in row] for row in m] for m in upper['u']]
    rays = load_rays()
    assert len(rays) == 561 and all(balanced(f) for f in rays)
    slack = min(dec(sum(u[x][i][j] * f[x][i][j] for x in R3 for i in R3 for j in R3)) - information(f, p) for f in rays)
    assert slack > Decimal('1e-12')
    bound = sum(u[x][i][j] * alpha[i] * law[j] for x in R3 for i in R3 for j in R3)
    assert bound < Fraction(11768, 10000)
    print(f'upper bound for F = {" ".join(upper["F"])}: {float(bound):.6f} bits, on {len(rays)} rays, least slack {slack:.1e}')

    lower = data['lower']
    law = list(map(Fraction, lower['F']))
    assert law == [Fraction(1, 3), Fraction(1, 3), Fraction(1, 6), Fraction(1, 6)]
    families = [(Fraction(w), f) for w, f in lower['families']]
    assert all(w > 0 and balanced(f) for w, f in families)
    for x in R3:
        for i in R3:
            for j in range(4):
                assert sum(w * f[x][i][j] for w, f in families) == alpha[i] * law[j]
    value = sum(dec(w) * information(f, p) for w, f in families)
    assert value > Decimal('1.1772')
    print(f'lower bound for F = {" ".join(lower["F"])}: {value:.6f} bits, from {len(families)} families')
    print('OK')


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] != '--check':
        sys.exit(__doc__)
    main(sys.argv[2])
