"""The sample size m = 14, type (1,14): only one sequence other than 1,1,1,... passes on every number of points.
Usage: check_fourteen.py certificates/one-14-107.txt.xz        (about half a minute)

1. check_windows.check walks the certified search tree: exactly three sequences k_0..k_93 other than 1,1,1,... pass on 107 points.
2. A sequence that passes at every size is k_i = sum_l a_l C(l+i,i), l = 0..13, with sum_l a_l C(13,l) u^l >= 0 for u >= 0. So its
   coefficients follow from k_0..k_13. They are computed here with integers: with B(z) = (1-z)^14 sum k_i z^i = sum_l a_l (1-z)^(13-l)
   the number a_l is a coefficient of B in powers of w = 1-z.
3. For two of the three an integer point (x,y) shows that the polynomial is negative at u = x/y. The third is the sequence of the
   chapter; that its polynomial is positive is part of a theorem quoted there.
Exact integers, standard library."""
import sys
from math import comb
from check_windows import check

M = 14
STATED = (3, -7, 14, -22, 26, -22, 13, -5, 1, 0, 0, 0, 0, 0)

def coefficients(k):
    b = [sum((-1) ** (i - l) * comb(M, i - l) * k[l] for l in range(i + 1)) for i in range(M)]
    # z^i = (1-w)^i; the coefficient of w^(13-l) is a_l
    a = tuple(sum(b[i] * (-1) ** (M - 1 - l) * comb(i, M - 1 - l) for i in range(M)) for l in range(M))
    assert all(sum(a[l] * comb(l + i, i) for l in range(M)) == k[i] for i in range(M))
    return a

def value(a, x, y): return sum(a[l] * comb(M - 1, l) * x ** l * y ** (M - 1 - l) for l in range(M))

found = {coefficients(k): k for k in check(sys.argv[1])}
assert len(found) == 3
whole = found.pop(STATED)
assert all(sum(STATED[l] * comb(l + i, i) for l in range(M)) == whole[i] for i in range(94))
for a in sorted(found):
    point = next(p for p in ((1, 3), (5, 1)) if value(a, *p) < 0)
    print('a =', a, 'k =', found[a][:7], f'polynomial negative at u = {point[0]}/{point[1]}:', value(a, *point), f'/ {point[1]}^13')
print('a =', STATED, 'k =', whole[:7], 'is the third')
print('ok')
