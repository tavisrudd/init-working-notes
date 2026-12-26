#!/usr/bin/env python3
"""Extreme points of the polytope Q for three variables with three letters each.

Q is the set of the functions w on {0,1,2}^3 with 0 <= w <= 1 that are sums of three functions of two variables each.
Exact integer and rational arithmetic, standard library only.  Starting from w = 0, all neighbours (along edges of Q) of one
member of every class are computed, until no new class appears.  The graph of a polytope is connected, so the list is complete.
Classes: orbits under renaming the letters of each variable, permuting the variables, and w -> 1 - w.
The list found is compared with extreme_points.json, whose entries are then tested directly: membership, extremality by rank,
and that no two are in the same class.
"""
import itertools, json
from fractions import Fraction as Fr
from math import gcd

def setup(d):
    P = list(itertools.product(range(d), repeat=3)); ix = {x: i for i, x in enumerate(P)}
    R = []
    for t in itertools.product(range(1, d), repeat=3):
        r = [0] * len(P)
        for s in itertools.product((0, 1), repeat=3): r[ix[tuple(a * b for a, b in zip(t, s))]] += (-1) ** sum(s)
        R.append(r)
    S = list(itertools.permutations(range(d)))
    G = [[ix[tuple(s[i][x[q[i]]] for i in range(3))] for x in P] for q in itertools.permutations(range(3)) for s in itertools.product(S, repeat=3)]
    return P, R, G

def canon(w, G, den):          # w: integers, w/den is the function
    c = [den - a for a in w]
    return min(min(tuple(w[i] for i in g), tuple(c[i] for i in g)) for g in G)

def rays(A, m):
    """Extreme rays of {z >= 0, A z = 0} in m variables, by the double description method; supports as bit masks."""
    R = [tuple(int(i == j) for j in range(m)) for i in range(m)]
    for a in A:
        val = [sum(x * y for x, y in zip(a, r) if x and y) for r in R]
        Z = [r for r, v in zip(R, val) if v == 0]; Pz = [(r, v) for r, v in zip(R, val) if v > 0]; N = [(r, v) for r, v in zip(R, val) if v < 0]
        sup = [sum(1 << i for i, x in enumerate(r) if x) for r in R]; new = []
        for r, v in Pz:
            sr = sum(1 << i for i, x in enumerate(r) if x)
            for q, u in N:
                sq = sum(1 << i for i, x in enumerate(q) if x); un = sr | sq
                if sum(1 for s in sup if s & ~un == 0) != 2: continue      # adjacent rays: no third ray inside the union
                z = [x * -u + y * v for x, y in zip(r, q)]; g = 0
                for x in z: g = gcd(g, x)
                new.append(tuple(x // g for x in z))
        R = Z + new
    return R

def neighbours(w, den, R):
    """All vertices joined to w/den by an edge."""
    m = len(w); free = [i for i in range(m) if 0 < w[i] < den]; tight = [i for i in range(m) if w[i] in (0, den)]
    sgn = {i: 1 if w[i] == 0 else -1 for i in tight}
    # solve the equations for the free coordinates (their columns are independent at a vertex); the rest are equations on the tight ones
    E = [[Fr(x) for x in r] for r in R]; k = 0
    for c in free:
        p = next(r for r in range(k, len(E)) if E[r][c]); E[k], E[p] = E[p], E[k]; f = E[k][c]; E[k] = [x / f for x in E[k]]
        for r in range(len(E)):
            if r != k and E[r][c]: f = E[r][c]; E[r] = [x - f * y for x, y in zip(E[r], E[k])]
        k += 1
    A = []
    for r in E[k:]:
        l = 1
        for x in r: l = l * x.denominator // gcd(l, x.denominator)
        A.append([int(r[i] * l) * sgn[i] for i in tight])
    out = []
    for z in rays(A, len(tight)):
        y = [Fr(0)] * m
        for i, v in zip(tight, z): y[i] = Fr(sgn[i] * v)
        for j, c in enumerate(free): y[c] = -sum(E[j][i] * y[i] for i in tight)
        t = min(Fr(den - a, 1) / b if b > 0 else Fr(a, 1) / -b for a, b in zip(w, y) if b)     # step in units of 1/den
        assert t > 0
        v = [a + t * b for a, b in zip(w, y)]; l = 1
        for a in v: l = l * a.denominator // gcd(l, a.denominator)
        v = [int(a * l) for a in v]; D = den * l; g = D
        for a in v: g = gcd(g, a)
        out.append((tuple(a // g for a in v), D // g))
    return out

def rank(M):
    M = [[Fr(x) for x in r] for r in M]; k = 0
    for c in range(len(M[0]) if M else 0):
        p = next((r for r in range(k, len(M)) if M[r][c]), None)
        if p is None: continue
        M[k], M[p] = M[p], M[k]
        for r in range(k + 1, len(M)):
            if M[r][c]: f = M[r][c] / M[k][c]; M[r] = [x - f * y for x, y in zip(M[r], M[k])]
        k += 1
    return k

if __name__ == '__main__':
    P, R, G = setup(3); m = len(P); start = ((0,) * m, 1); seen = {start}; todo = [start]; at_zero = len(set(neighbours(*start, R)))
    while todo:
        for v, D in set(neighbours(*todo.pop(), R)):
            c = (canon(v, G, D), D)
            if c not in seen: seen.add(c); todo.append(c)
    L = [(tuple(e['w']), e['den']) for e in json.load(open('extreme_points.json'))]
    assert set(L) == seen and len(L) == len(seen)
    total = {1: 0, 2: 0}
    for w, D in L:
        assert all(0 <= a <= D for a in w) and all(sum(a * b for a, b in zip(r, w)) == 0 for r in R)
        fr = [i for i in range(m) if 0 < w[i] < D]; assert rank([[r[i] for i in fr] for r in R]) == len(fr); assert canon(w, G, D) == w
        total[D] += len({tuple(v[i] for i in g) for g in G for v in (w, tuple(D - a for a in w))})
    print(f'{len(L)} classes of extreme points, closed under neighbours')
    print(f'values 0 and 1: {sum(D == 1 for _, D in L)} classes, {total[1]} points')
    print(f'values 0, 1/2 and 1: {sum(D == 2 for _, D in L)} classes, {total[2]} points')
    print(f'neighbours of w = 0: {at_zero}')
    print('failures 0')
