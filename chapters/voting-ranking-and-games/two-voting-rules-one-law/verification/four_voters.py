"""Counts of voting rules and of laws of the chance of passage, for one to four voters. Standard library only, no floating point.

A rule for d voters is a function f on {0,1}^d, written as a mask: the bit x_1 + 2 x_2 + 4 x_3 + ... is f(x).
1. Classes under permutations of the voters and exchange of yes and no for single voters: complete orbits of all 2^(2^d) masks.
2. Moments 1..7 of the chance of passage, reduced modulo p = 2^31 - 1. The rule with nodes 0..7 in each coordinate integrates
   polynomials of degree at most 7 in each coordinate exactly, and all denominators are prime to p. Different residues prove
   different laws. The vectors are compared directly, not by a hash.
3. Monotone rules up to permutations of the voters: the same comparison.
4. For d = 4, classes with equal laws by the three identities of the chapter are joined: the swap of the labels 1 and 2 of the
   labelling A, the two vectors V and W, and the pair F, G. The number of sets that remain is an upper bound for the number of laws.
   Then the fifteen laws that belong to more than one class are listed, with the identities that join their classes.

Replay: python3 four_voters.py > four_voters.txt
"""
import itertools as it

P = 2**31 - 1


def rule():
    """Weights w_i with sum of w_i q(i) = integral of q over [0,1] for polynomials q of degree at most 7, modulo P."""
    out = []
    for i in range(8):
        c, den = [1], 1
        for j in range(8):
            if j != i:
                c = [(a - j * b) % P for a, b in zip([0] + c, c + [0])]
                den = den * (i - j) % P
        out.append(sum(a * pow(k + 1, -1, P) for k, a in enumerate(c)) * pow(den, -1, P) % P)
    return out


W = rule()
assert all(sum(w * i**k for i, w in enumerate(W)) * (k + 1) % P == 1 for k in range(8))


def grid(d):
    nodes = list(it.product(range(8), repeat=d))
    weight, cell = [], [[] for _ in range(1 << d)]
    for u in nodes:
        w = 1
        for i in u:
            w = w * W[i] % P
        weight.append(w)
        for x in range(1 << d):
            v = 1
            for j in range(d):
                v *= u[j] if x >> j & 1 else 1 - u[j]
            cell[x].append(v)
    return weight, cell


def moments(f, weight, cell):
    values = [sum(v) for v in zip(*(cell[x] for x in range(len(cell)) if f >> x & 1))] or [0] * len(weight)
    out, power = [], weight
    for _ in range(7):
        power = [a * b % P for a, b in zip(power, values)]
        out.append(sum(power) % P)
    return tuple(out)


def symmetries(d, flips=True):
    return [[sum((x >> q[i] & 1) << i for i in range(d)) ^ r for x in range(1 << d)]
            for q in it.permutations(range(d)) for r in (range(1 << d) if flips else (0,))]


def classes(d, masks, flips):
    """Maps each mask to the least mask of its orbit."""
    group, cls = symmetries(d, flips), {}
    for f in masks:
        if f not in cls:
            for g in group:
                cls[sum(1 << i for i in range(1 << d) if f >> g[i] & 1)] = f
    return cls


def monotone(f, d):
    return not any(f >> x & 1 and not f >> (x | 1 << i) & 1 for x in range(1 << d) for i in range(d))


for d in range(1, 5):
    weight, cell = grid(d)
    cls = classes(d, range(1 << (1 << d)), True)
    reps = sorted(set(cls.values()))
    vector = {f: moments(f, weight, cell) for f in reps}
    full = (1 << (1 << d)) - 1
    print(f"{d} voters: {len(reps)} classes of rules, {len(set(vector.values()))} vectors of moments 1..7;",
          f"{len({min(f, cls[full ^ f]) for f in reps})} classes if the exchange of the outcome counts too")
    mono = sorted(set(classes(d, [f for f in range(full + 1) if monotone(f, d)], False).values()))
    print(f"          monotone rules up to permutation: {len(mono)} classes, {len({vector[cls[f]] for f in mono})} vectors")

# four voters: joins
parent = {f: f for f in reps}


def find(a):
    while parent[a] != a:
        a = parent[a]
    return a


def mask(n, h):
    """The mask of a function given by a polynomial or a Boolean expression on {0,1}^n."""
    out = 0
    for x in range(1 << n):
        v = int(h(*(x >> i & 1 for i in range(n))))
        assert v in (0, 1)
        out |= v << x
    return out


A = (0, 0, 0, 1, 2, 2, 3, 1)  # label of the point a + 2 b + 4 c
B = (0, 0, 0, 2, 1, 1, 3, 2)  # the labels 1 and 2 exchanged
unions = [[mask(3, lambda a, b, c: w >> lab[a + 2 * b + 4 * c] & 1) for w in range(16)] for lab in (A, B)]
V = [mask(3, lambda c, z, s: z * s + c * (1 - z) * (1 - s)), mask(3, lambda c, z, s: (1 - z) * (1 - s) + c * z * s)]
U = [mask(3, lambda c, z, s: c * z + (1 - c) * (1 - z) * s), mask(3, lambda c, z, s: c * s + (1 - c) * z * (1 - s))]
six = [[0, 255, h[0], 255 ^ h[0], h[1], 255 ^ h[1]] for h in (V, U)]
F = mask(4, lambda a, b, c, d: c * d + (c + d - 2 * c * d) * (a + b - 2 * a * b))
G = mask(4, lambda a, b, c, d: (1 - d) * (1 - a * b) + d * (1 - c) * (a + b - 2 * a * b))
pairs = {"swap": [(p | q << 8, r | s << 8) for (p, r), (q, s) in it.product(zip(*unions), repeat=2)],
         "V, W": [(p | q << 8, r | s << 8) for (p, r), (q, s) in it.product(zip(*six), repeat=2)],
         "F, G": [(F, G), (65535 ^ F, 65535 ^ G)]}
used = {}
for name, plist in pairs.items():
    joins = 0
    for f, g in plist:
        f, g = cls[f], cls[g]
        assert vector[f] == vector[g]
        a, b = find(f), find(g)
        if a != b:
            if "03d7" in (f"{f:04x}", f"{g:04x}"):
                print(f"  the {name} joins {f:04x} and {g:04x}")
            parent[a] = b
            joins += 1
            used.setdefault(f, []).append(name)
    print(f"identity {name}: {joins} joins, {len({find(f) for f in reps})} sets of classes remain")
print("laws of more than one class, by least masks (hexadecimal), number of winning votes, identities:")
sets = {}
for f in reps:
    sets.setdefault(find(f), []).append(f)
for s in sorted((s for s in sets.values() if len(s) > 1), key=lambda s: (bin(s[0]).count("1"), s)):
    assert len({bin(f).count("1") for f in s}) == 1
    print("  " + "  ".join(f"{f:04x}" for f in s), "|", bin(s[0]).count("1"), "|", "; ".join(n for f in s for n in used.get(f, [])))
print("F is", f"{cls[F]:04x},", "G is", f"{cls[G]:04x},", "1-F is", f"{cls[65535 ^ F]:04x},", "1-G is", f"{cls[65535 ^ G]:04x}")
for name, last in (("h0", lambda h: h[1]), ("1-h0", lambda h: 255 ^ h[1])):
    print(f"a fourth voter chooses between h1 and {name}:", *(f"{n} gives {cls[last(h) | h[0] << 8]:04x}" for n, h in (("V", V), ("W", U))))
