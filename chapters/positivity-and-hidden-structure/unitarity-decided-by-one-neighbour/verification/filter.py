"""Reads character_tables.txt. Goes through every nontrivial tau and every c = mu/(K-N) in (0,1/2) and counts what is left after each
of the four conditions in the proof of sufficiency for the six exceptional groups:
 i    mu a positive integer, energy r/2 - cN <= 0, c(N - N(sigma)) >= 1 for every constituent sigma of V*tau
 ii   the energy is not an integer
 iii  (-1)^mu is the scalar of -1 on tau, if -1 is in the group
 iv   dc is an integer for a degree d of W, and every proper irreducible parabolic subgroup W' has c < 1/h(W') or the same
      property with its own degrees; c is no integer since 0 < c < 1/2
The proof needs that nothing is left after iv. Integers and fractions, no rounding."""
import sys
from fractions import Fraction as Q
A = lambda n: list(range(2, n+2))
B = lambda n: [2*i for i in range(1, n+1)]
D = lambda n: [2*i for i in range(1, n)]+[n]
E6, E7, E8, H3 = [2, 5, 6, 8, 9, 12], [2, 6, 8, 10, 12, 14, 18], [2, 8, 12, 14, 18, 20, 24, 30], [2, 6, 10]
# degrees of the group, then the degrees of its proper irreducible parabolic subgroups; [2, 5] is the dihedral group of order 10
P = {'H3': (H3, [A(1), A(2), [2, 5]]),
     'F4': ([2, 6, 8, 12], [A(1), A(2), B(2), B(3)]),
     'H4': ([2, 12, 20, 30], [A(1), A(2), A(3), [2, 5], H3]),
     'E6': (E6, [A(k) for k in range(1, 6)]+[D(4), D(5)]),
     'E7': (E7, [A(k) for k in range(1, 7)]+[D(4), D(5), D(6), E6]),
     'E8': (E8, [A(k) for k in range(1, 8)]+[D(k) for k in range(4, 8)]+[E6, E7])}
IRREDUCIBLES = {'H3': 10, 'F4': 25, 'H4': 34, 'E6': 25, 'E7': 60, 'E8': 112}
singular = lambda degrees, c: any((d*c).denominator == 1 for d in degrees)
seen, left, g = {}, {}, None
for line in open('character_tables.txt'):
    w = line.split()
    if w and w[0] in P:
        g = w[0]; K = int(w[1][2:]); r = len(P[g][0]); seen[g] = 1; left[g] = [0]*4
        assert K == sum(d-1 for d in P[g][0])
    if not w or w[0] != 'tau':
        continue
    deg, N, M, e = map(int, w[1:]); seen[g] += 1
    for mu in range(1, K-N):
        c = Q(mu, K-N); energy = Q(r, 2)-c*N
        if c >= Q(1, 2): break
        if energy > 0 or c*(N-M) < 1: continue
        left[g][0] += 1
        if energy.denominator == 1: continue
        left[g][1] += 1
        if e and (-1)**mu != e: continue
        left[g][2] += 1
        if singular(P[g][0], c) and all(c < Q(1, max(d)) or singular(d, c) for d in P[g][1]):
            left[g][3] += 1; print('LEFT', g, deg, N, c)
for g in seen:
    print(g, 'irreducible characters', seen[g], 'pairs (tau, c) left after i, ii, iii, iv:', *left[g])
total = [sum(x) for x in zip(*left.values())]
print('all six groups:', *total)
sys.exit(1 if total[3] or seen != IRREDUCIBLES else 0)
