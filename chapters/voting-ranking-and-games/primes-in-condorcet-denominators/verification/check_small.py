"""Exact checks in integers and rationals, standard library only.  Stops with an error if one fails.
A. I_{K,r}, the probability of losing to r = K-1 opponents, for K = 3, 4, from the coefficient formula and a triangulation without new vertices.
B. The published denominators for five and six candidates.
C. The sets D_r of 0/1 determinants for r <= 5, by enumeration of sign matrices of order r+1.
D. The displayed vertices for the primes 3, 7, the numbers of rankings in their supports.
E. The small-steps condition and the exponents of 3 and 7.
F. The recorded outputs of the long enumerations say what the text uses.
Replay: python3 check_small.py"""
import itertools, re
from fractions import Fraction as Q
from math import factorial as F, log


def val(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k


def det(M):
    M = [list(r) for r in M]; n = len(M); s = prev = 1
    for k in range(n - 1):
        f = next((i for i in range(k, n) if M[i][k]), None)
        if f is None: return 0
        if f != k: M[k], M[f] = M[f], M[k]; s = -s
        for i in range(k + 1, n):
            for j in range(k + 1, n): M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return s * M[-1][-1]


def rank(M):
    M = [[Q(x) for x in r] for r in M]; k = 0
    for c in range(len(M[0]) if M else 0):
        f = next((i for i in range(k, len(M)) if M[i][c]), None)
        if f is None: continue
        M[k], M[f] = M[f], M[k]
        for i in range(k + 1, len(M)):
            if M[i][c]: q = M[i][c] / M[k][c]; M[i] = [a - q * b for a, b in zip(M[i], M[k])]
        k += 1
    return k


size = lambda A: bin(A).count('1')
col = lambda A, r: [1] + [A >> j & 1 for j in range(r)]


def losing(r):
    """Vertices of Q_r as integer vectors g*(z, s), and the triangulation; then the probability for K = r + 1."""
    n = 2 ** r; cols = [col(A, r) for A in range(n)] + [[int(i == j + 1) for i in range(r + 1)] for j in range(r)]
    g = 4; rhs = [2] + [1] * r; V = set()  # right side times 2; determinants are 1 or 2 for r <= 3
    for B in itertools.combinations(range(n + r), r + 1):
        M = [[cols[b][i] for b in B] for i in range(r + 1)]; d = det(M)
        if not d: continue
        x = [0] * (n + r)
        for k, b in enumerate(B):
            N = [row[:] for row in M]
            for i in range(r + 1): N[i][k] = rhs[i]
            y = Q(g * det(N), 2 * d); assert y.denominator == 1; x[b] = int(y)
        if min(x) >= 0: V.add(tuple(x))
    V = sorted(V)

    def triangulate(face, dim):  # face: indices of vertices; pulling triangulation from its first vertex
        if dim == 0: return [face]
        v = face[0]; out = []; seen = set()
        for c in range(n + r):
            G = tuple(i for i in face if V[i][c] == 0)
            if v in G or G in seen or len(G) < dim or rank([V[i] for i in G]) != dim: continue
            seen.add(G); out += [(v,) + T for T in triangulate(G, dim - 1)]
        return out
    T = triangulate(tuple(range(len(V))), n - 1)
    kap = [F(size(A)) * F(r - size(A)) - 1 for A in range(n)]; exps = list(itertools.product(*[range(k + 1) for k in kap]))
    step = [1] * n
    for i in range(n - 2, -1, -1): step[i] = step[i + 1] * (kap[i + 1] + 1)
    pred = {v: [[(k - step[a], V[v][a]) for a in range(n) if e[a] and V[v][a]] for k, e in enumerate(exps)] for v in range(len(V))}
    memo = {(): [1] + [0] * (len(exps) - 1)}

    def series(S):
        if S not in memo:
            f = series(S[:-1])[:]
            for k, l in enumerate(pred[S[-1]]):
                for j, c in l: f[k] += c * f[j]
            memo[S] = f
        return memo[S]
    tot = sum(abs(det([V[i][:n] for i in S])) * series(tuple(sorted(S)))[-1] for S in T)
    N = F(r + 1); return len(V), len(T), Q(tot, g ** N)


print('A. coefficient formula')
for r, want in ((2, Q(5, 16)), (3, Q(1717, 8192))):
    nv, nt, P = losing(r); assert P == want
    print('  K=%d: %d vertices, %d simplices, probability of losing to all %s, W_%d = %s' % (r + 1, nv, nt, P, r + 1, (r + 1) * P))

print('B. published denominators')
W5 = Q(760794547958864241496408591531018198021484884229346111658236615929935, 1010827262551214358630401511004028249102084136257935356483840264634368)
D6 = int('2365520226667896634087901323758834465970899469846351485963866733337957' '3800870933089160478176996524545941626086335107877621314410249646765041'
         '4990354049563815528846784800999907273689813932520681509911230482352644' '4416558459604325667173573324993419272386450892359693194811162587771278'
         '6358840963108407975383191621537825287230269569604551024624804938460059' '7732707898515966488690032640976833291282301364648040585605136333942916'
         '2219260448571942582609051123712')
assert W5.denominator == 2 ** 169 * 3 ** 38 and D6 == 2 ** 1065 * 3 ** 272
print('  five candidates: 2^169 3^38; six candidates: 2^1065 3^272; W_5 = %.6f' % float(W5))

print('C. 0/1 determinants')
for r, want in ((1, 1), (2, 1), (3, 2), (4, 3), (5, 5)):
    sign = [[1] + [2 * (A >> j & 1) - 1 for j in range(r)] for A in range(2 ** r)]; S = set()
    for c in itertools.combinations(range(1, 2 ** r), r):
        d = abs(det([sign[0]] + [sign[A] for A in c])); assert d % 2 ** r == 0; S.add(d >> r)
    S -= {0}; assert S == set(range(1, want + 1)); print('  D_%d = %s' % (r, sorted(S)))

print('D. vertices')


def vertex(v, r, p, K):  # v: type -> coordinate; checks a regular p-bad vertex and returns the number of rankings in the support
    assert len(v) == r + 1 and min(v.values()) > 0 and sum(v.values()) == 1
    assert all(sum(x for A, x in v.items() if A >> j & 1) == Q(1, 2) for j in range(r))
    d = abs(det([col(A, r) for A in v])); assert val(d, p) == 1 and all(val(x.denominator, p) == 1 for x in v.values())
    return sum(F(K) // F(r + 1) * F(size(A)) * F(r - size(A)) for A in v)


full = 15; W = {}
for B in range(16):
    v = {B: Q(1, 3)}; v.update({(full ^ B) ^ 1 << j: Q(1, 6) for j in range(4)}); W.setdefault(size(B), set()).add(vertex(v, 4, 3, 5))
print('  prime 3, K=5, rankings in the support by |B|:', {k: sorted(x) for k, x in W.items()}); assert W == {0: {48}, 1: {42}, 2: {28}, 3: {42}, 4: {48}}
S = set()
for T in itertools.combinations(range(6), 3):
    t = sum(1 << i for i in T); v = {63: Q(5, 14)}; v.update({1 << i: Q(2, 14) for i in T}); v.update({63 ^ t ^ 1 << i: Q(1, 14) for i in range(6) if i not in T})
    for w in (v, {63 ^ A: x for A, x in v.items()}): assert vertex(w, 6, 7, 7) == 1224; S.add(frozenset(w))
print('  prime 7, K=7: %d vertices with 1224 rankings in the support' % len(S)); assert len(S) == 40


def legendre(n, p):
    t = 0
    while n: n //= p; t += n
    return t


def exponent(al, p):
    m = sum(al) - len(al); lim = int((p - 1) / (p - 2) * (log(m) / log(p) + 1)) + 2; s = 0; fails = []
    for d in range(1, lim + 1):
        s += val(m - d + 1, p)
        if s >= d: fails.append((d, s))
    l = legendre(m, p) - sum(legendre(a - 1, p) for a in al)
    return m, lim, fails, l, 1 + m - l


print('E. small steps and exponents')
for K in range(5, 13):
    m, lim, fails, l, E = exponent([F(K) // 5] + [F(K) // 20] * 4, 3)
    print('  p=3 K=%d degree %d, condition for delta <= %d: %s, valuation %d, exponent %d' % (K, m, lim, 'fails at %s' % fails if fails else 'holds', l, E))
    assert (fails == [(5, 5)]) if K == 8 else not fails
    assert K not in (5, 6, 8) or E == {5: 38, 6: 273, 8: 16101}[K]
for K in range(7, 14):
    m, lim, fails, l, E = exponent([F(K) // 7] + [F(K) // 42] * 3 + [F(K) // 105] * 3, 7)
    print('  p=7 K=%d degree %d, condition for delta <= %d: %s, valuation %d, exponent %d' % (K, m, lim, 'fails' if fails else 'holds', l, E))
    assert not fails and 12 * F(K) // F(7) > l + 3 and (K > 8 or E == {7: 1211, 8: 9775}[K])
assert val(F(37) // (F(23) * F(5) * F(3) ** 3), 3) > 0

print('F. recorded outputs')
s = open('runs/spectrum.txt').read(); D6 = [int(x) for x in re.findall(r'(\d+):', re.search(r'r=6 spectrum [^{]*\{([^}]*)\}', s)[1])]
assert D6 == list(range(1, 10)); print('  D_6 =', D6)
s = open('runs/clusters-4-3.txt').read(); assert '0 irregular' in s and '16 p-bad vertices in 16 clusters' in s and '((48, 1, 5), 2), ((42, 1, 5), 8), ((28, 1, 5), 6)' in s
s = open('runs/clusters-6-7.txt').read(); assert '0 irregular' in s and '71360 p-bad vertices in 15680 clusters' in s
top = [tuple(map(int, x)) for x in re.findall(r'\(\((\d+), (\d+), (\d+)\), (\d+)\)', s)]; assert top[0] == (1224, 1, 7, 40) and top[1][0] == 1212
assert s.rstrip().endswith('largest (vertices minus types in union) -3'); print('  clusters for 3 and 7 as in the text')
print('all checks passed')
