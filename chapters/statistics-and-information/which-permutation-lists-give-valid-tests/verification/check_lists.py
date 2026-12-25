"""Small cases and quoted numbers for the chapter on fixed lists of permutations. Standard library only, a few seconds.

 1  Position of the largest value, rotations 0..19 of 1000: number of positions with the least p-value.
 2  All lists that contain the identity in the groups Z2..Z7, Z2xZ2 and S3, all levels: worst counts by exhaustion over
    all sets (thin sets), against the range, the value at level (M-1)/M, "one level decides" and rotations 0..M-1.
 3  The same groups: every S without the identity whose largest acyclic set has |H|-|S| elements, against the family
    from cyclic quotients.
 4  The example with four values, statistic x1+x2: size at level 1/3.
 5  Constants of random permutations that are kept. For k = 1 the closed form; for M = 100, k = 5 a lower bound b for a(1),
    from an upper sum of the integral of 1/f over [0,b] that stays below 1 (f decreases).
 6  Balanced relabellings: closed form of the eigenvalues against the sum, exact, even m up to 60; the set with 10 of 70
    points; bounds for m = 10 and m = 200.
 7  Paley-Hadamard matrices of order 12 and 20: the set without an edge, vertex by vertex, against the formula.
 8  The matrix that shows that the exponent 2/3 is best possible, exact, for one size.
 9  The length that the corollary on long random lists asks for, n = 20, excess 5%, eta = 1%.
Run: python3 -B check_lists.py      The output must equal check_lists.txt.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial, floor, log

# 1
r, M = 1000, 20
good = sum(all((j - s) % r < j for s in range(1, M)) for j in range(r))
assert good == r - (M - 1)
print("1 positions with p = 1/20: %d of %d" % (good, r))


# 2, 3
def cyclic(n):
    return [[(a + b) % n for b in range(n)] for a in range(n)]


s3 = sorted(permutations(range(3)))
groups = {"Z%d" % n: cyclic(n) for n in range(2, 8)}
groups["Z2xZ2"] = [[a ^ b for b in range(4)] for a in range(4)]
groups["S3"] = [[s3.index(tuple(a[b[i]] for i in range(3))) for b in s3] for a in s3]


def generated(g, P):
    H = {0} | set(P)
    while True:
        new = {g[a][b] for a in H for b in H} | H
        if new == H:
            return frozenset(H)
        H = new


def thin_sizes(g, H, P):
    """largest k-thin subset of H for k = 1..M, by exhaustion: level[A] = least k for which A is k-thin"""
    idx = {h: i for i, h in enumerate(sorted(H))}
    out = [sum(1 << idx[g[h][s]] for s in P if s) for h in sorted(H)]
    n, best = len(H), [0] * (len(P) + 1)
    level = [1] * (1 << n)
    for A in range(1, 1 << n):          # peel one point: order in which points are removed is free
        level[A] = min(max((out[i] & A).bit_count() + 1, level[A & ~(1 << i)]) for i in range(n) if A >> i & 1)
        for k in range(level[A], len(P) + 1):
            best[k] = max(best[k], A.bit_count())
    return best


pairs = lists = 0
for name, g in groups.items():
    n = len(g)
    for size in range(1, n):
        for rest in combinations(range(1, n), size):
            P = (0,) + rest
            H, M = generated(g, P), size + 1
            w = thin_sizes(g, H, P)
            lists += 1
            assert w[M - 1] == len(H) - 1
            for k in range(1, M + 1):
                pairs += 1
                assert k * len(H) <= w[k] * M and w[k] <= len(H) - (M - k)
                if k < M:
                    assert (w[k] * M == k * len(H)) == (len(H) == M)
                if name[0] == "Z" and name != "Z2xZ2" and P == tuple(range(M)):
                    assert w[k] == n - M + k
print("2 lists %d, pairs of list and level %d: range, one level, rotations agree" % (lists, pairs))

for name, g in groups.items():
    n = len(g)
    subs = {generated(g, c) for m in range(4) for c in combinations(range(n), m)}
    family = set()
    for N in subs:
        for x in range(n):
            if {g[x][a] for a in N} != {g[a][x] for a in N}:
                continue
            K = generated(g, tuple(N) + (x,))
            S = set(range(n)) - K
            family.add(frozenset(S))
            y = x
            while y not in N:
                S |= {g[y][a] for a in N}
                family.add(frozenset(S))
                y = g[y][x]
    found = set()
    for size in range(n):
        for S in combinations(range(1, n), size):
            w = thin_sizes(g, set(range(n)), (0,) + S)[1] if S else n
            assert w <= n - size
            if w == n - size:
                found.add(frozenset(S))
    assert found == family
    print("3 %s: %d extremal sets, equal to the family" % (name, len(found)))

# 4
P4 = [(0, 1, 2, 3), (2, 3, 0, 1), (3, 2, 1, 0)]     # identity, (13)(24), (14)(23)
sizes = set()
for x in ((1, 2, 4, 8), (1, 2, 3, 5)):              # every order of each data set, equally likely
    n_good = sum(sum(y[s[0]] + y[s[1]] >= y[0] + y[1] for s in P4) == 1 for y in permutations(x))
    sizes.add(F(n_good, 24))
assert sizes == {F(1, 2)}
print("4 size at level 1/3: 1/2")

# 5
print("5 M=20, k=1: %.4f; M=100, k=1: %.4f" % (1 - 19**(-1 / 18), 1 - 99**(-1 / 98)))
f = lambda a: sum(comb(99, i) * a**i * (1 - a)**(99 - i) for i in range(5))
b, steps = .1068, 20000
upper = sum(1 / f(b * (i + 1) / steps) for i in range(steps)) * b / steps
assert upper < .9999
print("  M=100, k=5: at least %.4f" % b)

# 6
for a in range(1, 31):
    m, best = 2 * a, 0
    for j in range(1, m + 1):
        lam = F(sum((-1)**h * comb(j, h) * comb(m - j, a - h)**2 for h in range(min(j, a) + 1)), comb(m, a)**2)
        i = j // 2
        assert lam == (0 if j % 2 else F((-1)**i * comb(2 * i, i) * comb(m - 2 * i, a - i), comb(m, a) * comb(m, i)))
        best = max(best, abs(lam))
    assert best == F(1, 2 * (m - 1))
five = [set(c) for c in combinations(range(8), 4) if {0, 1, 2} <= set(c)]
ten = five + [set(range(8)) - c for c in five]
assert all(len(x & y) != 2 for x, y in combinations(ten, 2)) and len(ten) == 10
low = F(2 * sum(comb(10, i)**2 for i in range(8, 11)), comb(20, 10))
print("6 eigenvalues agree; m=10: 1/M = %.2e, from %.4f to %.4f at 1/M, at most %.4f at 5%%"
      % (1 / (1 + comb(10, 5)**2), low, 1 / 19, (36 * .05 + 1) / 19))


def spectral(m, q, x):
    rr = F(1, 4 * (m - 1)**2) * x * (1 - x)
    return x + rr / ((x - q)**2 + rr)


N = comb(400, 200)
x = F(floor(F(596, 10000) * N), N)                   # a multiple of 1/N
val = spectral(200, F(1, 20), x)
assert val < F(64, 1000)
print("  m=200: at most %.4f at 5%%" % val)

# 7
for q in (11, 19):
    sq = {x * x % q for x in range(1, q)}
    rows = [sum(1 << (j + 1) for j in range(q) if i == j or (i - j) % q not in sq) for i in range(q)]
    assert all((a ^ b).bit_count() == (q + 1) // 2 for a, b in combinations(rows + [0], 2))
    span = {0: 0}
    for i, row in enumerate(rows[:-1]):
        span.update({x ^ row: J | 1 << i for x, J in list(span.items())})
    assert len(span) == 1 << (q - 1)
    A = {x for x, J in span.items() if min(J.bit_count(), q - J.bit_count()) % 2 == 0}
    assert all(x ^ row not in A for x in A for row in rows)
    n = q - 1
    assert F(len(A), len(span)) == F(1, 2) - F(comb(n, n // 2), 2**(n + 1))
    assert len(A) == sum(comb(n, i) for i in range(n // 2))
    print("7 order %d: %d/%d = %.4f" % (q + 1, len(A), len(span), len(A) / len(span)))

# 8
N, u, c = 60, 30, 6
d = N - u - c
fv = [0] * u + [1] * c + [-F(c, d)] * d
gu = [1] * u + [0] * c + [-F(u, d)] * d
K = [[(1 - F(c, u) * fv[v] * gu[t]) / N for t in range(N)] for v in range(N)]
assert all(min(row) >= 0 and sum(row) == 1 for row in K) and all(sum(col) == 1 for col in zip(*K))
assert sum(sum(K[v][:v]) <= F(u, N) for v in range(N)) >= u + c
q, D, z = F(u, N), F(c, N), F(d, N)
rho2 = F(c, u)**2 * sum(t * t for t in fv) * sum(t * t for t in gu) / N**2
assert rho2 == D**3 / q * (1 + D / z) * (1 + q / z)
print("8 matrix: sums, signs, share and norm agree")

# 9
eps = (.05 / 1.2)**1.5
print("9 length at least %.2e" % (8 / (3 * eps**2) * log(2 * factorial(20) / .01)))
print("all checks passed")
