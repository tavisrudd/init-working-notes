#!/usr/bin/env python3
"""Exact checks for three variables and sets of strings.  Rational arithmetic, standard library only; nothing is searched or solved.

1. Three letters each.  For every class of extreme points of Q in extreme_points.json that is not a set, and for w and 1 - w, the
   file mixtures.json gives at most two sets S_i whose indicator functions are sums of three functions of two variables,
   weights l_i >= 0 with sum 1, and nonnegative coefficients of view cells.  The program verifies
   w = sum l_i 1_{S_i} + sum of the cell functions.
2. Alphabets with 3, 4 and 4 letters.  The function w and the signed function rho of the text: w is a sum of three functions of two
   variables, the functions of this space that vanish where w does are the multiples of w, all pair sums of mu = 2*1_{w=0} + rho
   are nonnegative, and <w, mu> = -2.
"""
import itertools as I, json
from fractions import Fraction as F
VIEW = [(0, 1), (0, 2), (1, 2)]

def pair_sum(w, sizes):
    """w is a sum of three functions of two variables if and only if all third mixed differences against the letter 0 vanish."""
    return all(sum((-1) ** sum(s) * w[tuple(a * b for a, b in zip(t, s))] for s in I.product((0, 1), repeat=3)) == 0
               for t in I.product(*(range(1, k) for k in sizes)))

def rank(M):
    M = [list(map(F, r)) for r in M]; k = 0
    for c in range(len(M[0])):
        p = next((r for r in range(k, len(M)) if M[r][c]), None)
        if p is None: continue
        M[k], M[p] = M[p], M[k]
        for r in range(k + 1, len(M)):
            if M[r][c]: f = M[r][c] / M[k][c]; M[r] = [a - f * b for a, b in zip(M[r], M[k])]
        k += 1
    return k

def three_letters():
    P = list(I.product(range(3), repeat=3)); L = json.load(open('extreme_points.json')); M = {(d['orbit'], d['flip']): d for d in json.load(open('mixtures.json'))}
    n = most = 0
    for k, e in enumerate(L):
        if e['den'] == 1: assert set(e['w']) <= {0, 1}; continue
        for flip in (0, 1):
            d = M[k, flip]; t = dict.fromkeys(P, F(0)); assert sum(F(l) for l, _ in d['sets']) == 1; most = max(most, len(d['sets']))
            for l, s in d['sets']:
                s = dict(zip(P, map(int, s))); assert F(l) >= 0 and set(s.values()) <= {0, 1} and pair_sum(s, (3, 3, 3))
                for x in P: t[x] += F(l) * s[x]
            for b, (v, c) in d['cells']:
                assert F(b) >= 0
                for x in P: t[x] += F(b) * ([x[i] for i in VIEW[v]] == c)
            for x, a in zip(P, e['w']): assert t[x] == (1 - F(a, e['den']) if flip else F(a, e['den']))
            n += 1
    print(f'three letters: {n} identities hold, with at most {most} sets each')

def letters_3_4_4():
    rows = ['1001 0101 0000 1101', '0000 0211 0110 0100', '2011 0000 1010 1000']
    w = {(x, y, z): int(c) for x, r in enumerate(rows) for y, q in enumerate(r.split()) for z, c in enumerate(q)}; X = sorted(w); size = (3, 4, 4)
    assert pair_sum(w, size)
    C = [(v, a, b) for v in range(3) for a in range(size[VIEW[v][0]]) for b in range(size[VIEW[v][1]])]
    on = lambda c, x: (x[VIEW[c[0]][0]], x[VIEW[c[0]][1]]) == c[1:]
    G = [[int(on(c, x)) for c in C] for x in X]; Z = [i for i, x in enumerate(X) if w[x] == 0]
    dim = rank(G); kernel = dim - rank([G[i] for i in Z]); assert kernel == 1
    rho = {(1, 0, 0): 1, (2, 0, 1): 1, (2, 1, 0): 1, (2, 0, 0): -1}; mu = {x: 2 * (w[x] == 0) + rho.get(x, 0) for x in X}
    assert min(sum(mu[x] for x in X if on(c, x)) for c in C) >= 0 and min(sum(rho.get(x, 0) for x in X if on(c, x)) for c in C) >= 0
    value = sum(w[x] * mu[x] for x in X); assert value == -2 and sum(mu.values()) == 60
    print(f'3, 4, 4 letters: dimension of the space {dim}, of its functions that vanish where w does {kernel}; total mass {sum(mu.values())}, <w,mu> = {value}')

three_letters(); letters_3_4_4(); print('failures 0')
