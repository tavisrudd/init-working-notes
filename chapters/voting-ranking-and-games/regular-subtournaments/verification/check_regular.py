"""Small exact checks for the chapter on regular subtournaments. Integer arithmetic, standard library, no proof uses them.

1. Every tournament on 3 to 6 vertices: the largest number of regular m-sets (m odd) is D(n,m), the largest number of
   copies of R_l (l even) is (n-l+1)D(n,l-1)/2, and the largest number of nonempty regular sets is L_n or 2F_n.
2. The carousel R_n, 3 <= n <= 13: exactly D(n,m) regular m-sets for every odd m.
3. Every tournament on 2 to 5 vertices with every 2-colouring: the largest number of alternating transitive m-sets is
   D(n,m). For the transitive tournament with alternating colours, n <= 12, the number is D(n,m).
4. The identity sum_C binom(f_C-b, m-|C|) = D(n,m) for every tournament on 3 to 5 vertices and every odd m.
Replay: python3 -I check_regular.py    Expected last line: failures 0
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb


def D(n, m):
    return comb((n + m) // 2, m) + comb((n + m + 1) // 2 - 1, m)


def binom(u, r):
    if r < 0:
        return 0
    x = Fraction(1)
    for i in range(r):
        x = x * (u - i) / (i + 1)
    return int(x)


def carousel(n):
    N = n if n % 2 else n + 1
    h = (N - 1) // 2
    return [[0 if x == y else 1 if (y - x) % N <= h else -1 for y in range(n)] for x in range(n)]


def tournaments(n):
    pairs = list(combinations(range(n), 2))
    for bits in product((1, -1), repeat=len(pairs)):
        S = [[0] * n for _ in range(n)]
        for (x, y), b in zip(pairs, bits):
            S[x][y], S[y][x] = b, -b
        yield S


def regular(S, K):
    return all(sum(S[x][y] for y in K) == 0 for x in K)


def isomorphic(S, K, C):
    def extend(p):
        if len(p) == len(K):
            return True
        return any(x not in p and all(S[p[j]][x] == C[j][len(p)] for j in range(len(p))) and extend(p + [x]) for x in K)
    return extend([])


def alternating(S, c, K):
    o = sorted(K, key=lambda x: -sum(S[x][y] for y in K))
    return all(S[a][b] == 1 for a, b in combinations(o, 2)) and all(c[a] != c[b] for a, b in zip(o, o[1:]))


def kernel(S, K):
    """Kernel vector of S_K if the kernel has dimension one, else None."""
    M = [[Fraction(S[x][y]) for y in K] for x in K]
    k, piv, row = len(K), [], 0
    for col in range(k):
        p = next((i for i in range(row, k) if M[i][col]), None)
        if p is None:
            continue
        M[row], M[p] = M[p], M[row]
        M[row] = [a / M[row][col] for a in M[row]]
        for i in range(k):
            if i != row and M[i][col]:
                M[i] = [a - M[i][col] * b for a, b in zip(M[i], M[row])]
        piv.append(col)
        row += 1
    free = [c for c in range(k) if c not in piv]
    if len(free) != 1:
        return None
    z = [Fraction(0)] * k
    z[free[0]] = Fraction(1)
    for i, col in enumerate(piv):
        z[col] = -M[i][free[0]]
    return z


def cores(S):
    n = len(S)
    for k in range(1, n + 1):
        for K in combinations(range(n), k):
            z = kernel(S, K)
            if z and (min(z) > 0 or max(z) < 0):
                if max(z) < 0:
                    z = [-a for a in z]
                pay = [sum(S[x][y] * a for y, a in zip(K, z)) for x in range(n) if x not in K]
                yield k, sum(p < 0 for p in pay)


fib = [0, 1]
while len(fib) < 20:
    fib.append(fib[-1] + fib[-2])
failures = 0


def report(name, found, expected):
    global failures
    ok = found == expected
    failures += not ok
    print(name, found, "as stated" if ok else f"EXPECTED {expected}")


for n in range(3, 7):
    best, total = [0] * (n + 1), 0
    C = {l: carousel(l) for l in range(4, n + 1, 2)}
    for S in tournaments(n):
        count = [0] * (n + 1)
        for m in range(1, n + 1, 2):
            count[m] = sum(regular(S, K) for K in combinations(range(n), m))
        total = max(total, sum(count))
        for l in C:
            count[l] = sum(isomorphic(S, K, C[l]) for K in combinations(range(n), l))
        best = [max(a, b) for a, b in zip(best, count)]
    want = [0, n, 0] + [D(n, m) if m % 2 else (n - m + 1) * D(n, m - 1) // 2 for m in range(3, n + 1)]
    report(f"maxima n={n}", best, want)
    report(f"all sizes n={n}", total, fib[n - 1] + fib[n + 1] if n % 2 else 2 * fib[n])

for n in range(3, 14):
    S = carousel(n)
    found = [sum(regular(S, K) for K in combinations(range(n), m)) for m in range(1, n + 1, 2)]
    report(f"carousel n={n}", found, [D(n, m) for m in range(1, n + 1, 2)])

for n in range(2, 6):
    best = [0] * n
    for S in tournaments(n):
        for tail in product((1, -1), repeat=n - 1):
            c = (1,) + tail
            for m in range(1, n + 1):
                best[m - 1] = max(best[m - 1], sum(alternating(S, c, K) for K in combinations(range(n), m)))
    report(f"alternating n={n}", best, [D(n, m) for m in range(1, n + 1)])

bad = 0
for n in range(1, 13):
    for m in range(1, n + 1):
        bad += sum(all((b - a) % 2 for a, b in zip(K, K[1:])) for K in combinations(range(n), m)) != D(n, m)
report("transitive with alternating colours, n<=12, deviations", bad, 0)

bad = 0
for n in range(3, 6):
    for S in tournaments(n):
        P = list(cores(S))
        for m in range(1, n + 1, 2):
            b = (n - m + 1) // 2
            bad += sum(binom(f - b, m - k) for k, f in P) != D(n, m)
report("identity over cores, n<=5, deviations", bad, 0)
R5 = sorted(cores(carousel(5)))
report("cores of R_5 (size, f)", R5, [(1, 2)] * 5 + [(3, 1)] * 5 + [(5, 0)])
print("failures", failures)
