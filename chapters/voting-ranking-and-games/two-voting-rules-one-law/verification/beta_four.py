"""Which laws of passage for four independent Beta(a,a) voters are told apart by moments, for all a > 0 at once?  Integers and polynomials.

1. The classes of rules for four voters: complete orbits of all 65536 masks, as in four_voters.py.
2. The mean of the chance of passage is the number of yes votes divided by 16. For each class the moments of orders 2..5 as polynomials in a
   with integer coefficients: the moment of order r is multiplied by D_r(a)^4 with D_r(a) = product of (2a + i) for i < r, which is positive.
3. For any two classes with equal means: the greatest common divisor of the four differences. If it is a nonzero polynomial, then at each
   a > 0 that is not a zero of it the two laws are different. The program collects the positive zeros.

Replay: uv run --no-project --with numpy==2.5.5 --with sympy==1.14.0 python beta_four.py      (about ten seconds)
"""
from itertools import permutations, product

import numpy as np
import sympy as sp

a = sp.symbols("a")
ORDERS = (2, 3, 4, 5)


def classes():
    group = [[sum((k >> p[i] & 1) << i for i in range(4)) ^ r for k in range(16)] for p in permutations(range(4)) for r in range(16)]
    seen, reps = bytearray(1 << 16), []
    for f in range(1 << 16):
        if not seen[f]:
            reps.append(f)
            for g in group:
                seen[sum(1 << g[k] for k in range(16) if f >> k & 1)] = 1
    return reps


def extension(f):
    """Coefficients of the multilinear extension; the index is the vector of exponents 0, 1."""
    c = np.array([f >> k & 1 for k in range(16)], dtype=object).reshape((2,) * 4)
    for axis in range(4):
        low, high = c.take(0, axis), c.take(1, axis)
        c = np.stack([low, high - low], axis)
    return c


def times(p, q):
    out = np.zeros(tuple(s + 1 for s in p.shape), dtype=object)
    for i in product((0, 1), repeat=4):
        if q[i]:
            out[tuple(slice(k, k + s) for k, s in zip(i, p.shape))] += q[i] * p
    return out


def convolve(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def monomials(r):
    """D_r(a)^4 E u^k for sorted exponent vectors k, low degree first; E u_i^k = product of (a + i)/(2a + i) for i < k."""
    single = []
    for k in range(r + 1):
        p = [1]
        for i in range(r):
            p = convolve(p, [i, 1] if i < k else [i, 2])
        single.append(p)
    table = {}
    for k in product(range(r + 1), repeat=4):
        if list(k) == sorted(k):
            p = [1]
            for i in k:
                p = convolve(p, single[i])
            table[k] = np.array(p, dtype=object)
    return table


reps = classes()
base = {f: extension(f) for f in reps}
power, moment = dict(base), {}
for r in ORDERS:
    table = monomials(r)
    for f in reps:
        power[f] = times(power[f], base[f])
        moment[f, r] = sum((power[f][tuple(k)] * table[tuple(sorted(k))] for k in np.argwhere(power[f] != 0)), np.zeros(4 * r + 1, dtype=object))
zeros, pairs, always, special = {}, 0, [], set()
for i, f in enumerate(reps):
    for g in reps[:i]:
        if bin(f).count("1") != bin(g).count("1"):
            continue
        pairs += 1
        common = sp.Poly(0, a)
        for r in ORDERS:
            common = sp.gcd(common, sp.Poly([int(v) for v in (moment[f, r] - moment[g, r])[::-1]], a))
        if common.is_zero:
            always.append((g, f))
        elif common.degree() > 0:
            key = tuple(common.all_coeffs())
            if key not in zeros:
                zeros[key] = {z for z in sp.real_roots(sp.Poly(sp.sqf_part(common.as_expr()), a)) if z > 0}
            special |= zeros[key]
left = {f: f for f in reps}
for g, f in always:
    left[f] = left[g]
print("classes", len(reps), "pairs with equal means", pairs)
print("pairs with equal moments of orders 1..5 for every a:", len(always))
print("sets of classes that remain:", len(set(left.values())))
print("two of these sets are told apart by the moments of orders 1..5 for every a > 0 except possibly a =", ", ".join(map(str, sorted(special))))
