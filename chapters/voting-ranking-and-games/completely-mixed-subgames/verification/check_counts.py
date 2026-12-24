"""Exact integer checks of small cases, standard library, a few seconds.  No proof uses them.
 1 Random N x N integer matrices, N = 3, 4: all completely mixed square boards by cofactors, with the numbers f, g of unused rows and
   columns that pass and s = f+g-(N-j); both identities of the counting theorem for every k <= N.
 2 The 3 x 3 example of the introduction, and random cyclic kernels on alternating points, N = 2..5: counts equal B(N,k) for all k.
 3 Random colour words and random cyclic kernels: exactly one core passes all tests, the ends of the runs.
 4 Tournaments: largest number of completely mixed k-sets over all tournaments with n <= 5, and the rotational tournament (one vertex
   deleted for even n), n = 3..9, against D(n,k).
Run: python3 check_counts.py ; the output must equal check_counts.txt"""
import random
from itertools import combinations, product
from math import comb
R = random.Random(20261223)
def binom(u, r):                         # any integer u
    n = d = 1
    for i in range(r): n *= u-i; d *= i+1
    return n//d
def det(M):                              # Bareiss
    M = [r[:] for r in M]; n = len(M); s = prev = 1
    for c in range(n-1):
        if M[c][c] == 0:
            r = next((r for r in range(c+1, n) if M[r][c]), None)
            if r is None: return 0
            M[c], M[r] = M[r], M[c]; s = -s
        for r in range(c+1, n):
            for t in range(c+1, n): M[r][t] = (M[r][t]*M[c][c]-M[r][c]*M[c][t])//prev
        prev = M[c][c]
    return s*M[-1][-1] if n else 1
def solve(A):                            # positive A: integers p, q, d with Aq = d1, pA = d1, or None unless completely mixed
    k = len(A); d = det(A)
    if d == 0: return None
    q = [det([[1 if c == j else A[i][c] for c in range(k)] for i in range(k)]) for j in range(k)]
    p = [det([[1 if r == i else A[r][c] for c in range(k)] for r in range(k)]) for i in range(k)]
    if d < 0: q = [-x for x in q]; p = [-x for x in p]; d = -d
    return (p, q, d) if min(p) > 0 and min(q) > 0 else None
def cores(A):                            # (size, rows, columns, f, g); a constant is added to make A positive
    m, n = len(A), len(A[0]); lo = min(map(min, A)); A = [[x-lo+1 for x in r] for r in A]; out = []
    for k in range(1, min(m, n)+1):
        for I, J in product(combinations(range(m), k), combinations(range(n), k)):
            z = solve([[A[i][j] for j in J] for i in I])
            if z:
                p, q, d = z
                f = sum(sum(A[a][j]*y for j, y in zip(J, q)) <= d for a in range(m) if a not in I)
                g = sum(sum(A[i][b]*x for i, x in zip(I, p)) >= d for b in range(n) if b not in J)
                out.append((k, I, J, f, g))
    return out
def B(N, k): return N*comb(N+k-1, 2*k-1)//k
def counts(A): return [sum(c[0] == k for c in cores(A)) for k in range(1, len(A)+1)]
for N, reps in ((3, 200), (4, 60)):
    bad = 0; best = [0]*N
    for _ in range(reps):
        vals = R.sample(range(10**6), N*N); C = cores([vals[i*N:i*N+N] for i in range(N)])
        for k in range(1, N+1):
            e = sum(binom(k-j+f+g-(N-j), 2*(k-j)) for j, _, _, f, g in C if j <= k)
            o = sum(binom(k-j-1+f+g-(N-j), 2*(k-j)-1) for j, _, _, f, g in C if j < k)
            bad += e != B(N, k) or o != 0; best[k-1] = max(best[k-1], sum(c[0] == k for c in C))
    print('1 N', N, 'matrices', reps, 'identity failures', bad, 'largest counts', best, 'bounds', [B(N, k) for k in range(1, N+1)])
print('2 example', counts([[5, 3, 1], [1, 5, 3], [3, 1, 5]]), 'bounds', [B(3, k) for k in (1, 2, 3)])
def kernel(word):                        # random cyclic kernel for a cyclic colour word (1 red, 0 blue); rows red, columns blue
    n = len(word); red = [t for t in range(n) if word[t]]; blue = [t for t in range(n) if not word[t]]; A = {}
    for x, z in sorted(product(red, blue), key=lambda e: (e[0]-e[1]) % n):
        low = [A[a, b] for a, b in A if (a == x or b == z) and (a-b) % n < (x-z) % n]
        A[x, z] = max(low, default=R.randrange(1000))+R.choice((1, 10**3, 10**6))*R.randrange(1, 1000)+1
    return [[A[x, z] for z in blue] for x in red]
for N in (2, 3, 4, 5):
    reps = 10 if N < 5 else 2
    print('2 alternating points N', N, 'kernels', reps, 'failures', sum(counts(kernel([1, 0]*N)) != [B(N, k) for k in range(1, N+1)] for _ in range(reps)))
bad = 0
for _ in range(200):
    m, n = R.randrange(1, 5), R.randrange(1, 5); w = [1]*m+[0]*n; R.shuffle(w); L = m+n
    end = [w[t] != w[(t+1) % L] for t in range(L)]
    I = tuple(i for i, t in enumerate(t for t in range(L) if w[t]) if end[t]); J = tuple(i for i, t in enumerate(t for t in range(L) if not w[t]) if end[t])
    bad += [(c[1], c[2]) for c in cores(kernel(w)) if c[3] == m-c[0] and c[4] == n-c[0]] != [(I, J)]
print('3 random words 200 failures', bad)
def D(n, k): return n*comb((n+k)//2-1, k-1)//k if n % 2 else 2*comb((n+k-1)//2, k)
def mixed(S, K):                         # |K| odd: the kernel vector is given by the cofactors of the last row
    k = len(K); M = [[S[i][j] for j in K] for i in K]
    p = [(-1)**j*det([[M[r][c] for c in range(k) if c != j] for r in range(k-1)]) for j in range(k)]
    return min(p) > 0 or max(p) < 0
def mixed_sets(S): return {k: sum(mixed(S, K) for K in combinations(range(len(S)), k)) for k in range(1, len(S)+1, 2)}
for n in range(3, 10):
    N = n if n % 2 else n+1
    rot = mixed_sets([[0 if i == j else 1 if (i-j) % N <= N//2 else -1 for j in range(n)] for i in range(n)])
    top = []
    if n <= 5:
        best = {}
        for signs in product((1, -1), repeat=n*(n-1)//2):
            S = [[0]*n for _ in range(n)]
            for (i, j), s in zip(combinations(range(n), 2), signs): S[i][j] = s; S[j][i] = -s
            for k, c in mixed_sets(S).items(): best[k] = max(best.get(k, 0), c)
        top = ['largest over all tournaments equal to D:', best == {k: D(n, k) for k in best}]
    print('4 n', n, 'rotational', rot, 'equal to D:', rot == {k: D(n, k) for k in rot}, *top)
