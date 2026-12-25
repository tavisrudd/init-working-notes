"""Checks the table of simulated misses and the constants of the chapter in well under a second, without simulating.

usage: python3 -B check_table.py stopsim.txt

1. Recomputes the constant beta, the root of beta phi(beta) = (1 - beta^2) Phi(beta), and 2 phi(beta), and from them the two
   corrected levels for alpha = 0.1. They must agree with the levels that the simulation used.
2. Reads the output of the simulation. In each run the mean miss at the size n0 is known exactly, k/(n0+1), so the simulated
   mean must lie within four standard errors of it. This tests the simulation at one point only.
3. Recomputes the rows of the table: the nominal miss, rule A with c = 0.84, and the largest of the 21 means.
The means of the rules are Monte Carlo estimates. No certificate exists for them, and no proof uses them.
"""
import math
import re
import sys

# n0, level used, nominal miss at n0, rule A with c = 0.84, best of the 21 rules: as printed in the chapter
TABLE = [
    (100, 0.1, '0.0990', '0.1146', '0.1170'),
    (100, 0.083178, '0.0792', '0.0957', '0.0982'),
    (1000, 0.1, '0.0999', '0.1050', '0.1053'),
    (1000, 0.0946806, '0.0939', '0.0994', '0.0998'),
]
ALPHA = 0.1


def phi(x):
    return math.exp(-x * x / 2) / math.sqrt(2 * math.pi)


def Phi(x):
    return math.erfc(-x / math.sqrt(2)) / 2


def root():
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if mid * phi(mid) < (1 - mid * mid) * Phi(mid):
            lo = mid
        else:
            hi = mid
    return lo


def need(ok, text):
    if not ok:
        sys.exit('FAILED: ' + text)


beta = root()
kappa = 2 * phi(beta)
print(f'beta = {beta:.6f}, 2 phi(beta) = {kappa:.6f}')
need(0.8399 < beta < 0.8400 and 0.5607 < kappa < 0.5608, 'constants')

runs = []
for line in open(sys.argv[1]):
    if head := re.match(r'n0=(\d+) nominal level=([\d.]+) k\(n0\)/\(n0\+1\)=([\d.]+)', line):
        runs.append((int(head[1]), float(head[2]), {}))
    elif row := re.match(r'  (D at n0|[ABC] c=[\d.]+) +mean ([\d.]+) se ([\d.]+)', line):
        runs[-1][2][row[1]] = float(row[2]), float(row[3])
need(len(runs) == len(TABLE), 'number of runs')
for (n0, level, rows), (n0_, level_, nominal, first, best) in zip(runs, TABLE):
    need((n0, level) == (n0_, level_) and len(rows) == 22, f'run {n0} {level}')
    if level != ALPHA:
        need(abs(level - (ALPHA - kappa * math.sqrt(ALPHA * (1 - ALPHA) / n0))) < 1e-6, 'corrected level')
    exact = math.floor(level * (n0 + 1) + 1e-9) / (n0 + 1)
    mean, se = rows.pop('D at n0')
    need(abs(mean - exact) < 4 * se + 1e-5, f'mean at n0 = {n0}: {mean} against {exact}')
    need(f'{exact:.4f}' == nominal and f"{rows['A c=0.84'][0]:.4f}" == first, 'nominal miss or rule A')
    name = max(rows, key=lambda r: rows[r][0])
    need(f'{rows[name][0]:.4f}' == best, f'best rule {rows[name][0]}')
    need(max(s for _, s in rows.values()) <= 0.00003 + 1e-9, 'standard errors')
    print(f'n0 = {n0}, level {level}: nominal {nominal}, rule A {first}, best {best} by {name}')
print('all rows ok')
