"""Finite identities of the chapter, in integers and fractions. Standard library only.

1. The two monotone rules for five voters: the three lines that join them through the labellings A and B, at all 32 points; the powers of
   the voters; the minimal winning sets; the first three moments of the chance of passage, and equality of the moments 1..6.
2. The two rules for four voters after the corollary on the hidden swap, at all 16 points, and their powers.
3. The volume-preserving maps, at random rational points with a fixed seed: values, ranges, inverse maps, and for T the statement on
   the curves y^2 = C(m); the map R that joins the two monotone rules. These are controls: the text proves the statements on Sigma, T
   and R, and no proof uses the one on curves.
4. Five voters: the masks 7b4d286 and 7b4d81a have equal moments 1..7, and different moments of order 8.

Replay: python3 identities.py > identities.txt
"""
import itertools as it
import random
from fractions import Fraction as Q

A = (0, 0, 0, 1, 2, 2, 3, 1)  # label of the point a + 2 b + 4 c
B = (0, 0, 0, 2, 1, 1, 3, 2)


def label(lab, a, b, c):
    return lab[a + 2 * b + 4 * c]


def powers(f, n):
    """2^(n-1) times the share of the votes of the others at which voter j decides."""
    out = []
    for j in range(n):
        k = 0
        for x in it.product((0, 1), repeat=n):
            if not x[j]:
                k += f(*x) != f(*x[:j], 1, *x[j + 1:])
        out.append(k)
    return out


def minimal(f, n):
    win = [set(j + 1 for j in range(n) if x[j]) for x in it.product((0, 1), repeat=n) if f(*x)]
    return sorted("".join(map(str, sorted(s))) for s in win if not any(t < s for t in win))


BASE = 32


def moments(f, n, top):
    """Exact moments of the multilinear extension at a uniform point. A monomial is a number with the exponents as digits."""
    p = {}
    for x in it.product((0, 1), repeat=n):
        if f(*x):
            for s in it.product((0, 1), repeat=n):
                if not any(a and b for a, b in zip(s, x)):
                    k = sum((a | b) * BASE**i for i, (a, b) in enumerate(zip(s, x)))
                    p[k] = p.get(k, 0) + (-1) ** sum(s)
    p = {k: v for k, v in p.items() if v}
    out, w = [], {0: 1}
    for _ in range(top):
        new = {}
        for a, x in w.items():
            for b, y in p.items():
                new[a + b] = new.get(a + b, 0) + x * y
        w, by = new, {}
        for k, v in w.items():
            den = 1
            while k:
                den *= k % BASE + 1
                k //= BASE
            by[den] = by.get(den, 0) + v
        out.append(sum((Q(v, den) for den, v in by.items()), Q(0)))
    return out


# 1
def g(x1, x2, x3, x4, x5):
    return (x1 | x2) & (x4 | x3 & x5)


def g2(x1, x2, x3, x4, x5):
    return x1 & x2 | x3 & x4 | x2 & x4 & x5


def phi1(i, y, z):
    return (y, 0, y | z, y | z)[i]


def phi2(i, y, z):
    return (y, 0, 1, y & z)[i]


for a, b, c, y, z in it.product((0, 1), repeat=5):
    assert phi1(label(A, a, b, c), y, z) == g(1 - a, 1 - b, c, y, z)
    assert phi1(label(B, a, b, c), y, z) == phi2(label(A, 1 - z, 1 - y, 1 - c), b, a)
    assert phi2(label(B, a, b, c), y, z) == g2(a, b, 1 - c, y, z)
m, m2 = moments(g, 5, 6), moments(g2, 5, 6)
assert m == m2
print("two monotone rules: the three lines hold at all 32 points; moments 1..6 agree")
print("  moments", *m[:3], " variance", m[1] - m[0] ** 2)
for f in (g, g2):
    print("  minimal winning sets", *minimal(f, 5), " powers times 16:", *powers(f, 5))


# 2
def phi(i, y):
    return (y, 1 - y, 0, 1 - y)[i]


def f1(x1, x2, x3, x4):
    return 0 if x1 & x2 else x3 ^ x4


def f2(x1, x2, x3, x4):
    return 0 if (x2, x3) == (0, 1) else x4 ^ (x1 & x2 | x2 & x3)


for x in it.product((0, 1), repeat=4):
    assert f1(*x) == phi(label(B, *x[:3]), x[3]) and f2(*x) == phi(label(A, *x[:3]), x[3])
assert moments(f1, 4, 6) == moments(f2, 4, 6)
print("two rules for four voters: they are phi(B,y) and phi(A,y); moments 1..6 agree; powers times 8:", *powers(f1, 4), "and", *powers(f2, 4))

# 3
rng = random.Random(1)
ONE, HALF = Q(1), Q(1, 2)


def point():
    return tuple(Q(rng.randrange(1, 1000), 1000) for _ in range(3))


def contents(a, b, c):
    return (1 - c) * (1 - a * b), a * b, (1 - b) * c, (1 - a) * b * c


def sigma(a, b, c):
    h = a + c - a * c
    return (1 - b) * h / (1 - a * b), c * (1 - a * b) / h, b * h / (1 - c + b * c)


def V(c, z, s):
    return z * s + c * (1 - z) * (1 - s), (1 - z) * (1 - s) + c * z * s


def W(c, z, s):
    return c * z + (1 - c) * (1 - z) * s, c * s + (1 - c) * z * (1 - s)


def T(c, z, s):
    k = 1 - c
    if c < HALF:
        return c / k, 1 - k * z, k * s
    if z > s:
        t = k * z
        return ((1 - 2 * t) * s + t * z) / ((1 - t) * z), z * (c - t) / (1 - 2 * t), 1 - t
    c1, w, b = T(c, s, z)
    return c1, 1 - b, 1 - w


def back(c1, z1, s1):
    """The inverse of T."""
    q = 1 / (1 + c1)
    if z1 > 1 - q and s1 < q:
        return 1 - q, (1 - z1) / q, s1 / q
    if z1 + s1 > 1:
        t = 1 - s1
        z = (t + (1 - 2 * t) * z1) / (1 - t)
        return 1 - t / z, z, z * ((1 + c1) * s1 - 1) / (2 * s1 - 1)
    c, s, z = back(c1, 1 - s1, 1 - z1)
    return c, z, s


pieces = [0, 0, 0]
for _ in range(20000):
    p = point()
    D, q = contents(*p), sigma(*p)
    assert all(0 < x < 1 for x in q) and sigma(*q) == p and contents(*q) == (D[0], D[2], D[1], D[3])
    c, z, s = p
    if c == HALF or z == s:
        continue
    q = T(*p)
    assert all(0 < x < 1 for x in q) and V(*q) == W(*p) and back(*q) == p
    # the curve y^2 = C(m) = (1-2m)^2 (1-2mS) + D^2 m^2 with S, D the sum and the difference of the two components of W
    X, Y = W(*p)
    S, D = X + Y, X - Y
    cubic = lambda m: (1 - 2 * m) ** 2 * (1 - 2 * m * S) + D**2 * m**2
    m, y = 1 - c, abs(2 * c - 1) * (1 - (1 - c) * (z + s))
    m1 = 1 / (1 + q[0])
    y1 = (2 * m1 - 1) * (q[1] - q[2])
    assert y**2 == cubic(m) and y1**2 == cubic(m1)
    if c < HALF:
        pieces[0] += 1
        assert (m1, y1) == (m, y)
    else:
        pieces[1 if z > s else 2] += 1
        # the points (m,y), Q = (1/2, |D|/2) and (m1,y1) lie on a line, so (m1,y1) = -((m,y) + Q)
        e = abs(D) / 2
        assert (y1 - y) * (HALF - m) == (e - y) * (m1 - m)


def value(f, u):
    out = Q(0)
    for x in it.product((0, 1), repeat=len(u)):
        if f(*x):
            w = ONE
            for i, v in zip(x, u):
                w *= v if i else 1 - v
            out += w
    return out


def rho(u1, u2, u3, u4, u5):
    p, q, r = sigma(u1, u2, 1 - u3)
    a, b, c = sigma(u5, u4, 1 - r)
    return 1 - a, 1 - b, c, 1 - q, 1 - p


for _ in range(1000):
    u = point() + point()[:2]
    assert value(g, rho(*u)) == value(g2, u)
print("the map R of five coordinates carries one monotone rule to the other at 1000 random points")
print("maps Sigma and T at 20000 random points: values, ranges and inverses hold; points in the three pieces of T:", *pieces)


# 4
def bit(mask):
    return lambda *x: mask >> sum(b << i for i, b in enumerate(x)) & 1


u, v = moments(bit(0x7B4D286), 5, 8), moments(bit(0x7B4D81A), 5, 8)
assert u[:7] == v[:7] and u[7] != v[7]
print("masks 7b4d286 and 7b4d81a: moments 1..7 agree, those of order 8 differ by", u[7] - v[7])
