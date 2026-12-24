"""Small checks for the chapter on cores, polytopes and Gaussian games. Integer arithmetic with fixed seeds, except part 6; no proof uses them.

1. The examples: the game with the well has two completely mixed triples and the numbers f = 1,2,1,2; five actions in a cycle give five.
2. Random skew-symmetric matrices with 4 to 6 actions, without and with a constraint: the numbers of k-element cores are at most D(n,k),
   and sum_C binom(f_C-b, k-|C|) is the right side of the counting lemma.
3. Random 2x3, 3x4 and 4x4 zero-sum games: at most D(M+N,2k) completely mixed k x k subgames.
4. Circle games with 2 to 8 points that alternate in colour (|M-N| <= 1): exactly D(M+N,2k), for all k.
5. Vectors in R^(k-1), k = 2..5, for both signs of the small term: no core has more than k elements, the k-element cores are the simplices around
   the origin, the numbers H_i of them with i violators are symmetric and within the bound; for points on a moment curve with alternating signs
   (the Gale transform of a cyclic polytope) they attain it.
6. Floating point: the formula for P_k at k = 2 gives 1/3.
Replay: python3 -I check_cores.py    Expected last line: failures 0
"""
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, pi, sin

R = random.Random(20261223)
failures = 0


def report(name, found, expected):
    global failures
    ok = found == expected
    failures += not ok
    print(name, found, "as stated" if ok else f"EXPECTED {expected}")


def D(n, k):
    return comb((n + k) // 2, k) + comb((n + k + 1) // 2 - 1, k)


def binom(u, r):
    if r < 0:
        return 0
    x = Fraction(1)
    for i in range(r):
        x = x * (u - i) / (i + 1)
    return int(x)


def det(M):
    M, n, sign, prev = [r[:] for r in M], len(M), 1, 1
    for c in range(n - 1):
        if M[c][c] == 0:
            p = next((r for r in range(c + 1, n) if M[r][c]), None)
            if p is None:
                return 0
            M[c], M[p] = M[p], M[c]
            sign = -sign
        for r in range(c + 1, n):
            for t in range(c + 1, n):
                M[r][t] = (M[r][t] * M[c][c] - M[r][c] * M[c][t]) // prev
        prev = M[c][c]
    return sign * M[-1][-1] if n else 1


def kernel(M):
    """Spanning kernel vector of a singular matrix if the kernel has dimension one, else None."""
    n = len(M)
    for d in range(n):
        rows = [r for i, r in enumerate(M) if i != d]
        z = [(-1) ** j * det([[r[c] for c in range(n) if c != j] for r in rows]) for j in range(n)]
        if any(z):
            return z
    return None


def cores(S, sigma=None):
    """All completely mixed sets K with their violators; for sigma the constrained version."""
    n, out = len(S), []
    for k in range(1 if sigma is None else 2, n + 1, 2):
        for K in combinations(range(n), k):
            M = [[S[x][y] for y in K] for x in K]
            if sigma:
                M = [[0] + [-sigma[y] for y in K]] + [[sigma[x]] + r for x, r in zip(K, M)]
            z = kernel(M)
            if z is None:
                continue
            v = 0
            if sigma:
                v, z = -z[0], z[1:]
            if max(z) < 0:
                v, z = -v, [-a for a in z]
            if min(z) <= 0:
                continue
            gain = [sum(S[x][y] * a for y, a in zip(K, z)) - (v * sigma[x] if sigma else 0) for x in range(n)]
            out.append((K, frozenset(x for x in range(n) if gain[x] > 0)))
    return out


def game(A):
    """Skew-symmetric matrix and constraint of a zero-sum game: rows first, then columns."""
    M, N = len(A), len(A[0])
    S = [[0] * (M + N) for _ in range(M + N)]
    for i in range(M):
        for t in range(N):
            S[i][M + t], S[M + t][i] = A[i][t], -A[i][t]
    return S, [1] * M + [-1] * N


# 1. Rock 0, paper 1, scissors 2, well 3
wins = {(0, 2), (2, 1), (1, 0), (3, 0), (3, 2), (1, 3)}
S = [[(x, y) in wins and 1 or (y, x) in wins and -1 or 0 for y in range(4)] for x in range(4)]
C = cores(S)
report("well: completely mixed triples", [K for K, W in C if len(K) == 3], [(0, 1, 2), (1, 2, 3)])
report("well: f of the single actions", [3 - len(W) for K, W in C if len(K) == 1], [1, 2, 1, 2])
S = [[0 if x == y else 1 if (y - x) % 5 in (1, 2) else -1 for y in range(5)] for x in range(5)]
report("five actions: completely mixed triples", sum(len(K) == 3 for K, W in cores(S)), 5)
S = [[0 if x == y else 1 if (y - x) % 7 in (1, 2, 3) else -1 for y in range(7)] for x in range(7)]
report("seven actions: violators of the triples", Counter(len(W) for K, W in cores(S) if len(K) == 3), Counter({2: 14}))

# 2. Random matrices
bad = 0
for n in (4, 5, 6):
    for rep in range(40):
        S = [[0] * n for _ in range(n)]
        for x, y in combinations(range(n), 2):
            S[x][y] = R.randint(1, 10 ** 6) * R.choice((-1, 1))
            S[y][x] = -S[x][y]
        for sigma in (None, [R.randint(1, 9) * (1 if x <= rep % (n - 1) else -1) for x in range(n)]):
            C = cores(S, sigma)
            n1 = sum(s > 0 for s in sigma) if sigma else 0
            for k in range(2 if sigma else 1, n + 1, 2):
                b = (n - k + 1) // 2
                h = lambda f: binom(f - b, k)
                right = h(n) - h(n1) - h(n - n1) + h(0) if sigma else h(n) - h(0)
                bad += sum(binom(n - len(K) - len(W) - b, k - len(K)) for K, W in C) != right
                bad += sum(len(K) == k for K, W in C) > D(n, k)
report("random matrices, deviations", bad, 0)

# 3. Random zero-sum games
bad = 0
for M, N in ((2, 3), (3, 4), (4, 4)):
    for rep in range(60):
        v = R.sample(range(10 ** 5), M * N)
        C = cores(*game([v[i * N:(i + 1) * N] for i in range(M)]))
        bad += any(sum(len(K) == 2 * k for K, W in C) > D(M + N, 2 * k) for k in range(1, M + 1))
report("random zero-sum games, deviations", bad, 0)
A = [[5, 3, 1], [1, 5, 3]]
report("example with two rows: mixed pairs of columns", [(K[2] - 1, K[3] - 1) for K, W in cores(*game(A)) if len(K) == 4], [(1, 2), (1, 3)])

# 4. Circle games
for n in range(2, 9):
    L = 2 * ((n + 1) // 2)
    red, blue = range(0, n, 2), range(1, n, 2)          # for odd n the last blue point is deleted
    C = cores(*game([[(x - y) % L for y in blue] for x in red]))
    M, N = len(red), len(blue)
    report(f"circle {M} x {N}", [sum(len(K) == 2 * k for K, W in C) for k in range(1, min(M, N) + 1)],
           [D(M + N, 2 * k) for k in range(1, min(M, N) + 1)])

# 5. Vector configurations
bad = 0
for k, sizes in ((2, (4, 6)), (3, (5, 7)), (4, (6, 7)), (5, (7,))):
    r = k - 1
    for n in sizes:
        for rep in range(4):
            while True:
                if rep == 0:
                    V = [[(-1) ** x * (x + 1) ** e for e in range(r)] for x in range(n)]
                else:
                    V = [[R.randint(-50, 50) for _ in range(r)] for _ in range(n)]
                if not all(det([V[x] for x in I]) for I in combinations(range(n), r)):
                    continue
                scale = [R.randint(1, 99) for _ in V]
                V = [[c * t for c in v] for v, t in zip(V, scale)]
                simplices = []
                for K in combinations(range(n), k):
                    z = [(-1) ** j * det([V[x] for i, x in enumerate(K) if i != j]) for j in range(k)]
                    if min(z) > 0 or max(z) < 0:
                        simplices.append(K)
                if simplices:
                    break
            dim = r if k % 2 else k
            J = [[0] * dim for _ in range(dim)]
            for i, j in combinations(range(dim), 2):
                J[i][j] = R.randint(1, 99) * R.choice((-1, 1))
                J[j][i] = -J[i][j]
            U = [v + [0] * (dim - r) for v in V]
            b = R.sample(range(1, 1000), n)
            om = lambda p, q: sum(p[i] * J[i][j] * q[j] for i in range(dim) for j in range(dim))
            sigma = None if k % 2 else [10 ** 22 * om([0] * r + [1], u) for u in U]
            H = []
            for eps in (1, -1):
                S = [[10 ** 22 * om(U[x], U[y]) + eps * (b[x] - b[y]) for y in range(n)] for x in range(n)]
                C = cores(S, sigma)
                bad += max(len(K) for K, W in C) != k or [K for K, W in C if len(K) == k] != simplices
                c = Counter(len(W) for K, W in C if len(K) == k)
                H.append([c[i] for i in range(n - k + 1)])
            bound = [comb(min(i, n - k - i) + k - 1, k - 1) for i in range(n - k + 1)]
            bad += H[0] != H[1] or H[0] != H[0][::-1] or any(a > c for a, c in zip(H[0], bound))
            if rep == 0:
                report(f"moment curve k={k} n={n}: H", H[0], bound)
report("vector configurations, deviations", bad, 0)

# 6. P_2: a direction in the positive quadrant has a uniform angle t, and X = (1+sin 2t)/2
m = 400
X = [(1 + sin(pi * (i + 0.5) / m)) / 2 for i in range(m)]
mean = sum((1 + (1 - x) * (1 - y) / (x * y * (1 / x + 1 / y - 1))) / (1 / x + 1 / y - 1) ** 0.5 for x in X for y in X) / m ** 2
report("P_2 from the formula", round(pi / 2 * mean / 4, 5), 0.33333)
print("failures", failures)
