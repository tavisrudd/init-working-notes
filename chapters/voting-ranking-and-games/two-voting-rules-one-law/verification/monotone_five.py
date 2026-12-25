"""Laws of the chance of passage of the monotone rules for five voters with independent uniform probabilities. Standard library only.

A rule is a mask: the bit x_1 + 2 x_2 + 4 x_3 + 8 x_4 + 16 x_5 is f(x).
1. All monotone rules, constants included, and their classes under permutations of the voters.
2. The moments 1..7 of the chance of passage of each class modulo p = 2^31 - 1, by the rule on the nodes 0..7 in four coordinates, which is
   exact to degree 7, and E (v H + (1-v) G)^r = sum_{i+j=r} E G^i H^j / (r+1) in the last one. Different residues prove different laws.
3. The classes with equal residues are the pairs of monotone rules that the chapter joins: the rules g, g' of its first theorem, their duals,
   and the two rules of the section on time reversal, which are dual to each other.

Replay: python3 monotone_five.py > monotone_five.txt      (about ten seconds)
"""
from itertools import permutations, product

P = 2**31 - 1


def monotone(n):
    if n == 0:
        return [0, 1]
    half = monotone(n - 1)
    return [g | h << (1 << n - 1) for g in half for h in half if not g & ~h]


def weights():
    out = []
    for i in range(8):
        c, den = [1], 1
        for j in range(8):
            if j != i:
                c = [(a - j * b) % P for a, b in zip([0] + c, c + [0])]
                den = den * (i - j) % P
        out.append(sum(a * pow(k + 1, -1, P) for k, a in enumerate(c)) * pow(den, -1, P) % P)
    assert all(sum(w * i**k for i, w in enumerate(out)) * (k + 1) % P == 1 for k in range(8))
    return out


group = [[sum((x >> q[i] & 1) << i for i in range(5)) for x in range(32)] for q in permutations(range(5))]


def least(f):
    points = [x for x in range(32) if f >> x & 1]
    return min(sum(1 << g[x] for x in points) for g in group)


W, nodes = weights(), list(product(range(8), repeat=4))
weight = []
for u in nodes:
    w = 1
    for i in u:
        w = w * W[i] % P
    weight.append(w)
cell = []
for x in range(16):
    column = []
    for u in nodes:
        v = 1
        for j in range(4):
            v *= u[j] if x >> j & 1 else 1 - u[j]
        column.append(v)
    cell.append(column)
values = {}


def half(g):
    if g not in values:
        values[g] = [sum(v) % P for v in zip(*(cell[x] for x in range(16) if g >> x & 1))] or [0] * len(nodes)
    return values[g]


def moments(f):
    total = [0] * 7
    for g, h, w in zip(half(f & 65535), half(f >> 16), weight):
        c = power = 1
        for r in range(7):
            power = power * h % P
            c = (c * g + power) % P
            total[r] += c * w
    return tuple(t * pow(r + 2, -1, P) % P for r, t in enumerate(total))


def mask(rule):
    return sum(1 << x for x in range(32) if rule(*(x >> i & 1 for i in range(5))))


def dual(f):
    return sum(1 << x for x in range(32) if not f >> (31 - x) & 1)


rules = monotone(5)
reps = sorted({least(f) for f in rules})
print("monotone rules", len(rules), "classes", len(reps))
groups = {}
for f in reps:
    groups.setdefault(moments(f), []).append(f)
print("different vectors of moments 1..7:", len(groups))
g = mask(lambda a, b, c, d, e: (a | b) & (d | c & e))
g1 = mask(lambda a, b, c, d, e: a & b | c & d | b & d & e)
f = mask(lambda a, b, c, d, e: a & b & c | a & b & d | b & c & d | c & e | d & e)
f1 = mask(lambda a, b, c, d, e: b & c | a & b & e | a & c & e | d & e)
known = {frozenset((least(g), least(g1))), frozenset((least(dual(g)), least(dual(g1)))), frozenset((least(f), least(f1)))}
assert len(known) == 3 and all(len(k) == 2 for k in known) and least(dual(f)) == least(f1)
assert {frozenset(c) for c in groups.values() if len(c) > 1} == known
print("classes with equal residues: the three pairs of the chapter, and no others")
