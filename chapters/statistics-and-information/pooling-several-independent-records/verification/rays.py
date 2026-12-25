#!/usr/bin/env python3
"""All extreme rays of the cone of balanced families of 3 x 3 tables for a question with three answers.

  python3 -B rays.py rays_3x3x3.txt

A family (M_0, M_1, M_2) of nonnegative 3 x 3 tables is balanced if the three tables have the same row sums and the same
column sums. These families form a pointed cone in dimension 17 with 27 inequalities. The program finds all its extreme rays
by the double description method in integers, with the combinatorial test of adjacency, and compares them with the list in the
file, which was made by the program lrs (lrslib 7.3). Both are reduced to primitive integer vectors. The two sets must be equal.
"""
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd, lcm
import sys


def primitive(v):
    g = reduce(gcd, v, 0)
    return tuple(x // g for x in v)


def inequalities():
    """One row for each entry of each table, in the coordinates: table for answer 0, then the differences for 1 and 2."""
    cells, core = list(product(range(3), repeat=2)), list(product(range(2), repeat=2))
    rows = []
    for x in range(3):
        for k, (i, j) in enumerate(cells):
            v = [0] * 17
            v[k] = 1
            if x:
                for n, (a, b) in enumerate(core):
                    v[9 + 4 * (x - 1) + n] = ((i == a) - (i == 2)) * ((j == b) - (j == 2))
            rows.append(v)
    return rows


def inverse(m):
    n = len(m)
    t = [[Fraction(e) for e in row] + [Fraction(i == j) for j in range(n)] for i, row in enumerate(m)]
    for c in range(n):
        pivot = next(r for r in range(c, n) if t[r][c])
        t[c], t[pivot] = t[pivot], t[c]
        t[c] = [e / t[c][c] for e in t[c]]
        for r in range(n):
            if r != c and t[r][c]:
                t[r] = [a - t[r][c] * b for a, b in zip(t[r], t[c])]
    return [row[n:] for row in t]


def independent(rows):
    """Indices of a maximal set of independent rows, chosen greedily."""
    chosen, reduced = [], []
    for i, row in enumerate(rows):
        v = [Fraction(e) for e in row]
        for pivot, w in reduced:
            v = [a - v[pivot] * b for a, b in zip(v, w)]
        lead = next((j for j, e in enumerate(v) if e), None)
        if lead is not None:
            reduced.append((lead, [e / v[lead] for e in v]))
            chosen.append(i)
    return chosen


def extreme_rays(rows):
    """Extreme rays of {y : rows y >= 0}, each as the vector of its values on all rows."""
    n, start = len(rows[0]), independent(rows)
    assert len(start) == n
    inv = inverse([rows[i] for i in start])
    rays = []
    for j in range(n):
        column = [inv[i][j] for i in range(n)]
        scale = lcm(*(e.denominator for e in column))
        y = [int(e * scale) for e in column]
        rays.append(primitive([sum(a * b for a, b in zip(r, y)) for r in rows]))
    done = list(start)
    for i in (i for i in range(len(rows)) if i not in start):
        zeros = [sum(1 << k for k in done if r[k] == 0) for r in rays]
        plus = [a for a, r in enumerate(rays) if r[i] > 0]
        minus = [a for a, r in enumerate(rays) if r[i] < 0]
        new = [r for r in rays if r[i] >= 0]
        for a in plus:
            for b in minus:
                common = zeros[a] & zeros[b]
                if common.bit_count() >= n - 2 and sum(z & common == common for z in zeros) == 2:
                    new.append(primitive([rays[a][i] * t - rays[b][i] * s for s, t in zip(rays[a], rays[b])]))
        rays = new
        done.append(i)
    assert len(set(rays)) == len(rays) and all(min(r) >= 0 for r in rays)
    return set(rays)


def main(name):
    rows = inequalities()
    found, listed = extreme_rays(rows), set()
    with open(name) as lines:
        for line in lines:
            t = line.split()
            if len(t) == 18 and t[0] == '0':
                y = list(map(int, t[1:]))
                listed.add(primitive([sum(a * b for a, b in zip(r, y)) for r in rows]))
    print(f'double description: {len(found)} extreme rays; list of lrs: {len(listed)}; equal sets: {found == listed}')
    assert found == listed
    print('OK')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
