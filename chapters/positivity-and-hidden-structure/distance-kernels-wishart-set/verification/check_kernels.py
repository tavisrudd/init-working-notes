"""Exact checks of small cases, integers and fractions only, a few seconds. No proof uses them.

1. The 2 x 2 matrices over F_2: the three eigenvalues, the three weights and the random subspace of the first example.
2. Eigenvalues of (r^distance) from the three-term recurrence alone, compared with the allowed set at rational r, for parameters of
   Grassmann, bilinear forms, dual polar and strongly regular graphs, and one set with a base that is not an integer.
3. The two-term relation (A - theta_k) C_k = c_{d-k+1} C_{k-1} for the same parameters.
4. The laws P_s for 2 x 3 and 3 x 3 matrices over F_2: signs of the Fourier transform of r^rank, computed by summing over all matrices.
5. A strongly regular graph (100,22,0,6), built from the 77 hexads of the Steiner system S(3,6,22): parameters, eigenvalues, the matrix T_2,
   and the decomposition of the kernel at rational r on both sides of the root of 77 r^2 - 22 r + 1.
Run: python3 check_kernels.py     Last line: all checks passed
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def br(n, b):
    return sum((b**i for i in range(n)), F(0))


def binom(n, k, b):
    if k < 0 or k > n:
        return F(0)
    out = F(1)
    for l in range(k):
        out *= br(n - l, b) / br(l + 1, b)
    return out


def rank2(rows):
    rows, rank = list(rows), 0
    while rows:
        p = rows.pop()
        if p:
            rank += 1
            low = p & -p
            rows = [x ^ p if x & low else x for x in rows]
    return rank


def transform(d, e):
    """N[j][i] = sum of (-1)^tr(M^T Z) over all M of rank i, for one Z of rank j."""
    N = []
    for j in range(d + 1):
        Z = [1 << i if i < j else 0 for i in range(d)]
        count = Counter()
        for M in product(range(1 << e), repeat=d):
            sign = sum(bin(m & z).count("1") for m, z in zip(M, Z)) % 2
            count[rank2(M)] += -1 if sign else 1
        N.append([count[i] for i in range(d + 1)])
    return N


def allowed(r, b, d):
    return any(r == b**-i for i in range(d - 1)) or r <= b**-(d - 1)


# 1
grid = [F(n, 60) for n in range(1, 61)]
N = transform(2, 2)
assert N[0] == [1, 9, 6]
for r in grid:
    lam = [sum(N[j][i] * r**i for i in range(3)) for j in range(3)]
    assert lam == [1 + 9 * r + 6 * r * r, (1 - r) * (1 + 2 * r), (1 - r) * (1 - 2 * r)]
    p = [r * r, 3 * r * (1 - r), (1 - r) * (1 - 2 * r)]
    assert sum(p) == 1 and p[0] + p[1] / 3 == r
print("1. two by two matrices: eigenvalues and weights agree")

# 2, 3
params = []
for q in (2, 3):
    for d in (2, 3, 4):
        b = F(q)
        params += [(d, b, b, q * br(d, b)), (d, b, b, q * br(d + 2, b)), (d, b, b - 1, b**d - 1), (d, b, F(0), F(1)), (d, b, F(0), b)]
params += [(2, F(7), F(-1, 4), F(11, 4)), (2, F(3, 2), F(1, 5), F(3))]
points = 0
for d, b, al, be in params:
    B = [(br(d, b) - br(i, b)) * (be - al * br(i, b)) for i in range(d + 1)]
    C = [br(i, b) * (1 + al * br(i - 1, b)) if i else F(0) for i in range(d + 1)]
    a = [B[0] - B[i] - C[i] for i in range(d + 1)]
    theta = [br(d - k, b) * (be - al * br(k, b)) - br(k, b) for k in range(d + 1)]
    for k in range(d + 1):
        f = [binom(d - i, k, b) for i in range(d + 1)] + [F(0)]
        for i in range(d + 1):
            left = (C[i] * f[i - 1] if i else 0) + (a[i] - theta[k]) * f[i] + B[i] * f[i + 1]
            assert left == (C[d - k + 1] * binom(d - i, k - 1, b) if k else 0)
    V = []
    for t in theta:
        v = [F(1), t]
        for i in range(1, d):
            v.append(((t - a[i]) * v[i] - B[i - 1] * v[i - 1]) / C[i + 1])
        assert (t - a[d]) * v[d] == B[d - 1] * v[d - 1]
        V.append(v)
    end = b**-(d - 1)
    for r in set(grid) | {b**-i for i in range(d + 2)} | {end * F(n, 100) for n in (99, 101)}:
        lam = [sum(x * r**i for i, x in enumerate(v)) for v in V]
        assert (min(lam) >= 0) == allowed(r, b, d)
        points += 1
print("2. allowed set agrees for", len(params), "parameter sets at", points, "points")
print("3. two-term relation holds for the same parameters")

# 4
for d, e in ((2, 3), (3, 3)):
    N = transform(d, e)
    for r in set(grid) | {F(1, 4), F(1, 8), F(26, 100)}:
        assert (min(sum(x * r**i for i, x in enumerate(row)) for row in N) >= 0) == allowed(r, F(2), d)
print("4. laws on 2 x 3 and 3 x 3 matrices over F_2 exist exactly for the allowed r")

# 5: the words of weight 8 of the extended binary Golay code that contain two fixed positions give the 77 hexads
code = [0]
for i in range(12):
    g = 0b101011100011 << i                    # cyclic code of length 23, generator x^11 + x^9 + x^7 + x^6 + x^5 + x + 1
    g = g << 1 | bin(g).count("1") % 2         # parity position
    code += [c ^ g for c in code]
assert len(set(code)) == 4096 and min(bin(c).count("1") for c in code[1:]) == 8
hexads = [w >> 2 for w in code if bin(w).count("1") == 8 and w & 3 == 3]
assert len(hexads) == 77
adj = [set() for _ in range(100)]              # 0 = extra vertex, 1..22 = points, 23..99 = hexads


def join(x, y):
    adj[x].add(y)
    adj[y].add(x)


for i in range(22):
    join(0, i + 1)
    for j, h in enumerate(hexads):
        if h >> i & 1:
            join(i + 1, j + 23)
for (i, g), (j, h) in combinations(enumerate(hexads), 2):
    if not g & h:
        join(i + 23, j + 23)
assert all(len(s) == 22 for s in adj)
assert all(len(adj[x] & adj[y]) == (0 if y in adj[x] else 6) for x, y in combinations(range(100), 2))
T2 = [[0] * 100 for _ in range(100)]
for c in range(100):
    for x, y in combinations(sorted(adj[c]), 2):
        star = ((c, 2), (x, 1), (y, 1))
        for u, g in star:
            for w, h in star:
                T2[u][w] += g * h
assert all(T2[u][w] == (1386 if u == w else 84 if w in adj[u] else 6) for u in range(100) for w in range(100))
assert 22 + 77 * 2 - 22 * 8 == 0 and 1 + 77 + 22 == 100
for n in range(1, 1000):
    r = F(n, 7000)                               # 0 < r < 1/7
    c2, c1, c0 = r * r / 6, r * (1 - 14 * r) / 2, 1 - 22 * r + 77 * r * r
    assert (1386 * c2 + 44 * c1 + c0, 84 * c2 + 2 * c1, 6 * c2) == (1, r, r * r)
    small = 11 - 77 * r > 0 and (11 - 77 * r)**2 >= 44     # r <= (11 - 2 sqrt 11)/77
    assert (c0 >= 0) == small and (not small or c1 > 0)
    assert (2 * 22 * r <= 1 + 22 * r + 77 * r * r) == small
print("5. graph (100,22,0,6): parameters, star matrix and decomposition agree")
print("all checks passed")
