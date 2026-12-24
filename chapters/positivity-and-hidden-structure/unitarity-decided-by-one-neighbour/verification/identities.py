"""Tests character_tables.txt by identities that hold for the full list of irreducible characters. With the trivial character added:
 1  sum deg^2 = |W|                         2  sum deg^2 N = 0
 3  sum deg^2 N^2 = |W| K                   4  sum deg^2 N^3 = 0, as no product of three reflections is 1
 5  sum deg^2 e = 0 if -1 is in W, and e = 0 otherwise
 6  |N| <= K, and the largest N(sigma) is at least the weighted mean (r-2)N/r over V*tau
Here N is the scalar of the sum of the K reflections and e that of -1. The largest N(sigma) has only the one-sided test 6."""
import sys
from math import prod
DEGREES = {'H3': [2, 6, 10], 'F4': [2, 6, 8, 12], 'H4': [2, 12, 20, 30], 'E6': [2, 5, 6, 8, 9, 12],
           'E7': [2, 6, 8, 10, 12, 14, 18], 'E8': [2, 8, 12, 14, 18, 20, 24, 30]}
rows, g = {}, None
for line in open('character_tables.txt'):
    w = line.split()
    if w and w[0] in DEGREES: g = w[0]; rows[g] = []
    if w and w[0] == 'tau': rows[g].append(tuple(map(int, w[1:])))
good = rows.keys() == DEGREES.keys()
for g, R in rows.items():
    d = DEGREES[g]; order, K, r = prod(d), sum(d)-len(d), len(d)
    full = [(1, K, None, 1)]+R
    tests = [sum(a*a for a, *_ in full) == order,
             sum(a*a*N for a, N, *_ in full) == 0,
             sum(a*a*N*N for a, N, *_ in full) == order*K,
             sum(a*a*N**3 for a, N, *_ in full) == 0,
             sum(a*a*e for a, _, _, e in full) == 0 if all(x % 2 == 0 for x in d) else all(e == 0 for *_, e in R),
             all(M*r >= (r-2)*N and abs(N) <= K for _, N, M, _ in R)]
    good &= all(tests); print(g, 'characters', len(full), 'tests', *tests)
print('all tests passed' if good else 'SOME TEST FAILED')
sys.exit(not good)
