"""Exact checks for the chapter on oscillator memories in pieces; the last line alone is floating point.
(a) all 924 sets of six rows of the Paley matrix of order 12: sizes of the uncoupled blocks and of the largest locked class.
(b) the 30 Steiner quadruple systems S(3,4,8) as partitions of eight labels, and for each of the 120 pairs without a
    common block the 21 other partitions with three all-one columns: eight orthogonal patterns in 24 oscillators, and the
    rank modulo 2^31 - 1 of the all-one vector and the products of two patterns. A rank modulo a prime is a lower bound for
    the rank over Q, and 21 oscillators are an upper bound, so rank 21 proves that the system is free.
    This is the only computation that a proof uses.
(c) all partitions into halves for m = 4, 6, 8, 10: rank of the products against (m-1)(m-2)/2, and the number of further oscillators.
(d) the mean wait of a hexad, with the density at zero of the skewness of six normal observations from its Gamma product.
usage: python -B check_pieces.py"""
import itertools as it, math
from collections import Counter
from fractions import Fraction


def coupling(cols):
    return [[sum(a * b for a, b in zip(x, y)) for y in cols] for x in cols]


def blocks(cols):
    K, left, sizes = coupling(cols), set(range(len(cols))), []
    while left:
        stack, size = [left.pop()], 0
        while stack:
            r = stack.pop(); size += 1
            new = {s for s in left if K[r][s]}
            left -= new; stack += new
        sizes.append(size)
    return tuple(sorted(sizes))


def rank(rows, p=2 ** 31 - 1):
    rows, k = [[x % p for x in r] for r in rows], 0
    for c in range(len(rows[0])):
        i = next((i for i in range(k, len(rows)) if rows[i][c]), None)
        if i is None: continue
        rows[k], rows[i] = rows[i], rows[k]
        inv = pow(rows[k][c], -1, p)
        for j in range(k + 1, len(rows)):
            f = rows[j][c] * inv % p
            if f: rows[j] = [(x - f * y) % p for x, y in zip(rows[j], rows[k])]
        k += 1
    return k


def products(cols):
    return [[1] + [c[i] * c[j] for i, j in it.combinations(range(len(c)), 2)] for c in cols]


def orthogonal(cols):
    m, n = len(cols[0]), len(cols)
    return all(sum(c[i] * c[j] for c in cols) == n * (i == j) for i in range(m) for j in range(m))


squares = {x * x % 11 for x in range(1, 11)}
H = [[1] * 12] + [[-1] + [1 if i == j or (j - i) % 11 in squares else -1 for j in range(11)] for i in range(11)]
assert orthogonal(H)
count = Counter()
for rows in it.combinations(range(12), 6):
    cols = [tuple(H[i][r] for i in rows) for r in range(12)]
    count[blocks(cols), max(sum(abs(x) == 6 for x in row) for row in coupling(cols))] += 1
for (sizes, locked), number in sorted(count.items()):
    print(f"(a) {number} sets of six rows: blocks {sizes}, largest locked class {locked}")

base = [frozenset((s % 7, (1 + s) % 7, (3 + s) % 7)) for s in range(7)]
planes = {frozenset(frozenset(p[x] for x in line) for line in base) for p in it.permutations(range(7))}
# A partition of 0..7 into halves is given by its side with the label 7, less this label: a triple in 0..6.
triples = [frozenset(t) for t in it.combinations(range(7), 3)]
column = lambda t: tuple(1 if i in t or i == 7 else -1 for i in range(8))
for plane in planes:      # each system covers every triple of the eight labels exactly once
    cover = Counter(q for t in plane for side in (set(t) | {7}, set(range(7)) - t) for q in it.combinations(sorted(side), 3))
    assert len(cover) == 56 and set(cover.values()) == {1}
found = Counter()
for X, Y in it.combinations(planes, 2):
    if X & Y: continue
    cols = [column(t) for t in triples if t not in X and t not in Y]
    whole = cols + [(1,) * 8] * 3
    assert len(cols) == 21 and orthogonal(whole)
    found[rank(products(cols)), blocks(whole)] += 1
print(f"(b) quadruple systems {len(planes)}")
for (r, sizes), number in sorted(found.items()):
    print(f"(b) {number} pairs without a common block: orthogonal, rank of products {r}, blocks {sizes}")

for m in (4, 6, 8, 10):
    cols = [tuple(1 if i in A or i == 0 else -1 for i in range(m)) for A in it.combinations(range(1, m), m // 2 - 1)]
    more = Fraction(math.comb(m, m // 2), 2 * (m - 1))
    assert more == Fraction(2 * math.comb(m - 2, m // 2 - 1), m) and more.denominator == 1
    assert orthogonal(cols + [(1,) * m] * int(more))
    print(f"(c) m = {m}: {len(cols)} partitions, {more} further oscillators, rank {rank(products(cols))}, needed {(m - 1) * (m - 2) // 2}")


def kronecker(a):
    """The Kronecker symbol (-120/a) for 0 < a < 120."""
    if math.gcd(a, 120) > 1: return 0
    r, p = 1, 7
    while a > 1:
        while a % p == 0:
            r *= 1 if pow(-120, (p - 1) // 2, p) == 1 else -1; a //= p
        p += 2
    return r


density = math.exp(sum(kronecker(a) * math.lgamma(a / 120) for a in range(1, 120)) / 4) / math.sqrt(640)
print(f"(d) density at zero {density:.6f}, wait of ten {1.28 * math.sqrt(2 * math.pi) * density:.6f}, wait of a hexad {1.28 * math.sqrt(math.pi / 3) * density:.6f}")
