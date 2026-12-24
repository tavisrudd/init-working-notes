"""Exact checks of the examples, formulas and inequalities in the text. No proof uses them. Python standard library, a few seconds.

A  Constants: the product formula for B_j(M), the recursion of beta_j, the best j when the rank is k, and the bounds 1/8, 1/15, 1/35, 1/9, 1/20.
B  Examples from their minors: three and four directions in the plane, the icosahedron, nine lines in C^3, twelve lines in R^4 for k = 2, 3, 4,
   and the value for fifteen points from the formula.
C  The inequality for minors and two determinant rules, for random integer quaternions of rank 3 with signed multipliers.
D  Six points: S^2 = 5, all triples have real holonomy zero, all ten cuts have the exchange spectrum {1, 2/5, 2/5}; for the real matrix
   the spectrum is {1/5, 4/5, 4/5}.
E  The explicit bound over C, 1 + chi^2 > e^(-3/2) min(m+1, sqrt M), for B_j(M) with the best j, in rational arithmetic with a rational
   number above e^(-3/2).

Run: python3 -B check_examples.py
"""
import itertools as it
import random
from fractions import Fraction as Q
from math import comb, factorial, prod


def h(d, r):
    return r + d*r*(r - 1)//2


def C(d, r, k):
    return prod([(1 + Q(1, h(d, r - i) - 1))**(k - 1 - i) for i in range(k - 1)], start=Q(1))


def B(d, M, j):
    return prod([Q(j*(d*q + 2)*(M + q), q*(d*j + 2)*(M + j)) for q in range(1, j + 1)], start=Q(1))


def beta(d, n, k, r, j):
    N = n - k + j
    return C(d, r - k + j, j)*prod([1 - Q(i, N) for i in range(1, j)], start=Q(1))


# A
for d in (1, 2, 4):
    assert all(B(d, M, 2) - 1 == Q(M - d, (d + 1)*(M + 2)) for M in range(2, 60))
    for k in range(2, 8):
        for r in range(k, k + 4):
            for n in range(r, 45):
                b = [None] + [beta(d, n, k, r, j) for j in range(1, k + 1)]
                for j in range(2, k + 1):
                    assert b[j] == b[j - 1]*((1 - Q(1, n - k + j))*(1 + Q(1, h(d, r - k + j) - 1)))**(j - 1)
                    assert (b[j] >= b[j - 1]) == (n - k + j >= h(d, r - k + j))
                if r == k:
                    assert all(b[j] == B(d, n - k, j) for j in range(1, k + 1))
                    if k <= n - k:
                        best = max(j for j in range(1, k + 1) if d*j*(j - 1) <= 2*(n - k))
                        assert max(b[1:]) == b[best]
gaps = [B(1, 2, 2) - 1, B(2, 3, 2) - 1, B(4, 5, 2) - 1, B(2, 4, 2) - 1, B(4, 6, 2) - 1]
assert gaps == [Q(1, 8), Q(1, 15), Q(1, 35), Q(1, 9), Q(1, 20)]
print('A constants ok; bounds for pairs', *gaps)


# B
def ratio(minors):
    return Q(len(minors)*sum(x*x for x in minors), sum(minors)**2)


def real_det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*a[0][j]*real_det([row[:j] + row[j + 1:] for row in a[1:]]) for j in range(len(a)) if a[0][j])


# squared sines of the angles between directions at multiples of 60 and of 45 degrees
assert ratio([Q(3, 4)]*3) == 1
assert ratio([Q(1, 2), 1, Q(1, 2), Q(1, 2), 1, Q(1, 2)]) == Q(9, 8)

# icosahedron: Gram matrix 1 + S/sqrt5, minors 2/5 + 2 e/(5 sqrt5) with signs e; mean of squares by hand from the signs
legendre = lambda a: 0 if a % 5 == 0 else 1 if a % 5 in (1, 4) else -1
paley = [[0 if i == j else 1 if 5 in (i, j) else legendre(i - j) for j in range(6)] for i in range(6)]
signs = [paley[a][b]*paley[b][c]*paley[c][a] for a, b, c in it.combinations(range(6), 3)]
assert sum(signs) == 0
ico = (Q(4, 25) + Q(4, 125))/Q(2, 5)**2
assert ico == B(1, 3, 3) == Q(6, 5)

# nine lines: (0, 1, -w^j) and its cyclic shifts, w a primitive cube root of unity, numbers a + b w as pairs
mul3 = lambda a, b: (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0] - a[1]*b[1])
conj3 = lambda a: (a[0] - a[1], -a[1])
norm3 = lambda a: a[0]**2 - a[0]*a[1] + a[1]**2
powers = [(1, 0), (0, 1), (-1, -1)]
minus = lambda a: (-a[0], -a[1])
nine = [v for p in powers for v in [((0, 0), (1, 0), minus(p)), (minus(p), (0, 0), (1, 0)), ((1, 0), minus(p), (0, 0))]]
dot3 = lambda x, y: tuple(map(sum, zip(*[mul3(conj3(a), b) for a, b in zip(x, y)])))
assert all(norm3(dot3(x, y)) == 1 for x, y in it.combinations(nine, 2))
minors9 = []
for x, y, z in it.combinations(nine, 3):
    p = mul3(mul3(dot3(x, y), dot3(y, z)), dot3(z, x))
    minors9.append(8 - 6 + 2*p[0] - p[1])
assert ratio(minors9) == B(2, 6, 3) == Q(7, 6)
assert B(4, 12, 3) == Q(39, 35)

# twelve lines (+-1, +-1, 0, 0)/sqrt2 in R^4
twelve = [[1 if t == i else e if t == j else 0 for t in range(4)] for i, j in it.combinations(range(4), 2) for e in (1, -1)]
gram = lambda xs: [[sum(a*b for a, b in zip(x, y)) for y in xs] for x in xs]
moments = [Q(sum(Q(sum(a*b for a, b in zip(x, y))**2, 4)**t for x in twelve for y in twelve), 144) for t in (1, 2, 3)]
invariant = [Q(1, 4), Q(3, 24), Q(15, 192)]
assert moments[:2] == invariant[:2] and (moments[2], invariant[2]) == (Q(3, 32), Q(5, 64))
values = {k: ratio([real_det(gram(c)) for c in it.combinations(twelve, k)]) for k in (2, 3, 4)}
assert all(values[k] == beta(1, 12, k, 4, k) for k in values)
print('B 1 + chi^2: icosahedron', ico, ', nine lines', ratio(minors9), ', fifteen points (formula)', B(4, 12, 3), ', twelve lines',
      {k: str(v) for k, v in values.items()})


# quaternions as 4-tuples
def mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2, a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)


conj = lambda a: (a[0], -a[1], -a[2], -a[3])
add = lambda *v: tuple(map(sum, zip(*v)))
scale = lambda c, a: tuple(c*x for x in a)
norm = lambda a: sum(x*x for x in a)
dot = lambda x, y: add(*[mul(conj(a), b) for a, b in zip(x, y)])


def mdet(G):
    """Determinant of a Hermitian quaternionic matrix of size at most three."""
    if len(G) == 1:
        return G[0][0][0]
    if len(G) == 2:
        return G[0][0][0]*G[1][1][0] - norm(G[0][1])
    a, b, c = (G[i][i][0] for i in range(3))
    return a*b*c - a*norm(G[1][2]) - b*norm(G[0][2]) - c*norm(G[0][1]) + 2*mul(mul(G[0][1], G[1][2]), G[2][0])[0]


sub = lambda G, I: [[G[a][b] for b in I] for a in I]

# C
rng = random.Random(3)
quaternion = lambda: tuple(rng.randint(-2, 2) for _ in range(4))
count, least = 0, {}
while count < 400:
    n = rng.randint(3, 6)
    xs = [tuple(quaternion() for _ in range(3)) for _ in range(n)]
    p = [rng.randint(1, 4) for _ in xs]
    f = [rng.choice([1, 1, 2, 3, -1]) for _ in xs]
    G = [[dot(x, y) for y in xs] for x in xs]
    S = [[add(*[scale(a*b, mul(x[i], conj(x[j]))) for a, b, x in zip(p, f, xs)]) for j in range(3)] for i in range(3)]
    e = [sum(mdet(sub(S, I)) for I in it.combinations(range(3), k)) for k in (1, 2, 3)]
    for k in (1, 2, 3):      # e_k(sum z_i x_i x_i^*) is the sum of the Gram determinants with the weights z
        assert e[k - 1] == sum(prod(p[i]*f[i] for i in I)*mdet(sub(G, I)) for I in it.combinations(range(n), k))
    size = G[0][0][0]
    if size:                 # projection to the complement of the first vector, scaled by its squared length
        proj = [tuple(add(scale(size, b), scale(-1, mul(a, dot(xs[0], y)))) for a, b in zip(xs[0], y)) for y in xs[1:3]]
        assert mdet(sub(G, (0, 1, 2)))*size**3 == mdet([[dot(x, y) for y in proj] for x in proj])
    if min(e) <= 0:          # S is positive definite if and only if all e_k are positive
        continue
    count += 1
    for k in (1, 2, 3):
        left = factorial(k)*sum(prod(p[i] for i in I)*mdet(sub(G, I))**2 for I in it.combinations(range(n), k))
        value = Q(left)*sum(a*b*b for a, b in zip(p, f))**k/(C(4, 3, k)*(factorial(k)*e[k - 1])**2)
        assert value >= 1
        least[k] = min(least.get(k, value), value)
print('C inequality over H,', count, 'families; least ratios', {k: round(float(v), 3) for k, v in least.items()})

# D
one, i_, j_, nil = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 0)
pentagon = [[nil]*6 for _ in range(6)]
real = [[(x, 0, 0, 0) for x in row] for row in paley]
for a in range(5):
    pentagon[5][a] = pentagon[a][5] = one
    for step, unit in ((1, i_), (2, j_)):
        pentagon[a][(a + step) % 5] = unit
        pentagon[(a + step) % 5][a] = conj(unit)
product = lambda X, Y: [[add(*[mul(X[i][c], Y[c][j]) for c in range(len(Y))]) for j in range(len(Y[0]))] for i in range(len(X))]
for S, hol, roots in ((pentagon, {0}, (5, 2)), (real, {1}, (1, 4))):
    assert product(S, S) == [[(5, 0, 0, 0) if a == b else nil for b in range(6)] for a in range(6)]
    assert {mul(mul(S[a][b], S[b][c]), S[c][a])[0]**2 for a, b, c in it.combinations(range(6), 3)} == hol
    for T in it.combinations(range(6), 3):
        rest = [x for x in range(6) if x not in T]
        block = [[S[a][b] for b in rest] for a in T]
        M = product(block, [[conj(block[a][b]) for a in range(3)] for b in range(3)])
        shifted = [[[add(M[a][b], scale(-root, one) if a == b else nil) for b in range(3)] for a in range(3)] for root in roots]
        assert product(*shifted) == [[nil]*3]*3 and sum(M[a][a][0] for a in range(3)) == 9
print('D six points: spectra {1, 2/5, 2/5} for the pentagon matrix and {1/5, 4/5, 4/5} for the real one, all ten cuts')

# E
above = Q(2231302, 10**7)
# e > sum of 1/i! for i < 12, so e^(-3) < 1/lower^3, and it suffices that above^2 >= 1/lower^3
lower = sum(Q(1, factorial(i)) for i in range(12))
assert above**2 >= 1/lower**3
least = None
for M in list(range(1, 200)) + [1000, 10**4]:
    for m in range(1, min(M, 60) + 1):
        J = max(j for j in range(1, 120) if j*(j - 1) <= M)
        value = B(2, M, min(m, J))**2/(above**2*min((m + 1)**2, M))
        assert value > 1
        least = value if least is None else min(least, value)
print('E explicit bound over C: least square of the quotient', round(float(least), 4))
print('all ok')
