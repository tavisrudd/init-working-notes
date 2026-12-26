#!/usr/bin/env python3
"""The lists of switching classes in pairs_bits.json are complete, n = 3 to 9. Standard library only.
  python3 -B classes.py
1. The number of switching classes of signed complete graphs on n vertices, by the orbit-counting lemma: for one permutation of each cycle
   type the number of fixed classes is 2^dim ker(g - 1) on the space of classes over the field with two elements, found by elimination.
2. The classes in the file are pairwise inequivalent: classes with equal invariants are followed by a complete search for an equivalence.
A list of pairwise inequivalent classes whose length is the number of all classes is complete.
"""
import itertools, json
from collections import defaultdict
from math import factorial

def cycle_types(n, top=None):
    top = top or n
    if n == 0: yield (); return
    for a in range(min(n, top), 0, -1):
        for r in cycle_types(n - a, a): yield (a,) + r

def count(n):
    # a class is represented by its one member in which all edges at vertex 0 are positive: a bit for each pair in 1..n-1
    E = list(itertools.combinations(range(1, n), 2)); pos = {e: i for i, e in enumerate(E)}; total = 0
    for t in cycle_types(n):
        g = []; s = 0
        for a in t: g += [s + (i + 1) % a for i in range(a)]; s += a
        z = 1; mult = defaultdict(int)
        for a in t: z *= a; mult[a] += 1
        for m in mult.values(): z *= factorial(m)
        rows = []
        for (u, v) in E:                         # image of the class with the one negative edge uv, normalised at vertex 0
            a, b = g[u], g[v]; neg = {frozenset((a, b))}; flip = {w for w in range(1, n) if frozenset((0, w)) in neg}
            r = 0
            for (x, y) in E:
                if (frozenset((x, y)) in neg) ^ (x in flip) ^ (y in flip): r |= 1 << pos[x, y]
            rows.append(r ^ (1 << pos[u, v]))    # g - 1
        rank = 0
        while rows:
            p = rows.pop()
            if p:
                rank += 1; low = p & -p; rows = [q ^ p if q & low else q for q in rows]
        total += factorial(n) // z * 2 ** (len(E) - rank)
    assert total % factorial(n) == 0
    return total // factorial(n)

def triples(n, neg):                             # the two-graph: triples with an odd number of negative edges
    return {t for t in itertools.combinations(range(n), 3) if sum(e in neg for e in itertools.combinations(t, 2)) % 2}

def invariant(n, T):
    pair = defaultdict(int)
    for t in T:
        for e in itertools.combinations(t, 2): pair[e] += 1
    return tuple(sorted(tuple(sorted(pair[min(u, v), max(u, v)] for v in range(n) if v != u)) for u in range(n)))

def equivalent(n, S, T):
    def go(m):
        i = len(m)
        if i == n: return True
        for v in range(n):
            if v not in m and all(((a, b, i) in S) == (tuple(sorted((m[a], m[b], v))) in T) for a, b in itertools.combinations(range(i), 2)) and go(m + [v]): return True
        return False
    return go([])

data = json.load(open('pairs_bits.json'))
for n in range(3, 10):
    c = count(n); B = defaultdict(list); tests = 0
    for r in data[str(n)]:
        T = triples(n, {tuple(e) for e in r['neg']}); B[invariant(n, T)].append(T)
    for L in B.values():
        for S, T in itertools.combinations(L, 2): tests += 1; assert not equivalent(n, S, T)
    assert len(data[str(n)]) == c
    print(f'n={n}: orbit count {c}, classes in the file {len(data[str(n)])}, pairwise inequivalent ({tests} pairs with equal invariants searched)', flush=True)
