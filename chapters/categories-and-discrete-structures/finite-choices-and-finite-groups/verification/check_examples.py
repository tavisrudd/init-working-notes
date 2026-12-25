#!/usr/bin/env python3
"""Exact check of the corollary on one prime and of the examples on six and on three, five and thirteen.
Integers n >= 2 that are sums of indices of proper subgroups are the sizes of fixed-point-free actions.
1. Order 56: lists every subgroup of the maps x -> ux+v of the field with 8 elements.
2. C_6: sizes n <= 300 that no group of order prime to 6 reaches (cyclic orbits m >= 5, gcd(m,6)=1).
3. C_p: for p in 2..23 and n <= 300 looks for a fixed-point-free action of Z/m or Z/2 x Z/q as in the text.
Run: python3 -B check_examples.py      (standard library, a few seconds)
"""
from itertools import combinations
from math import gcd

def sums(sizes, top):
    ok = [True] + [False] * top
    for n in range(1, top + 1):
        ok[n] = any(s <= n and ok[n - s] for s in sizes)
    return {n for n in range(1, top + 1) if ok[n]}

# --- 1
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1
        if a & 8: a ^= 11
        b >>= 1
    return r
G = [(u, v) for u in range(1, 8) for v in range(8)]
op = lambda g, h: (mul(g[0], h[0]), mul(g[0], h[1]) ^ g[1])
def gen(S):
    H = {(1, 0)}; new = list(H)
    while new:
        new2 = []
        for x in new:
            for s in S:
                y = op(x, s)
                if y not in H: H.add(y); new2.append(y)
        new = new2
    return frozenset(H)
subs = {gen(c) for r in (0, 1, 2, 3) for c in combinations(G, r)}
orders = sorted(len(H) for H in subs)
print("subgroups of the group of order 56, order:count", {o: orders.count(o) for o in sorted(set(orders))})
for H in subs:
    s = sums({len(H) // len(K) for K in subs if K < H}, 60)
    assert not s & {3, 5, 13}
    if len(H) == 56: assert 15 in s; top = s
print("order 56, sizes up to 30:", sorted(n for n in top if n <= 30))
# --- 2
s6 = sums([m for m in range(5, 301) if gcd(m, 6) == 1], 300)
print("C_6 implies C_n for n =", [n for n in range(2, 301) if n not in s6])
# --- 3
primes = [p for p in range(2, 610) if all(p % d for d in range(2, p))]
for p in primes[:9]:
    left = []
    for n in range(2, 301):
        hit = any(q != p and n % q == 0 for q in primes)
        if not hit and p > 2:
            hit = any(p < q < 2 * p and n - q >= 2 and (n - q) % 2 == 0 for q in primes)
        if p == 2: hit = n % 2 == 1 or n >= 6      # Z/n, or Z/3 x Z/(n-3)
        if not hit: left.append(n)
    assert left == ([2, 4] if p == 2 else [p]), (p, left)
print("C_p: no counterexample group exactly for n = p, and 4 when p = 2")
