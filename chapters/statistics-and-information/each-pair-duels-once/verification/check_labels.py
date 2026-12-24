"""Exact rational checks of small cases of the label process.  Standard library, a few seconds.  Candidates duel with their own weights; only labels move.
 1 uniformly random pairs, equal labels skipped: mean number of duels of each pair, law, mean number of pairs drawn; two adaptive schedules
 2 the same with arbitrary, also intransitive, duel chances: each pair once, law = stationary law
 3 the knock-out in which the loser leaves: another law, for weights 1,2,3
 4 tree sampler with ground state: law, bound on the sum of 1/nu_i, mean number of steps against 2e(1+T0), m=2..5
 5 three options, one random tree: law and 8/3 duels at equal weights
Run: python3 check_labels.py ; the output must equal check_labels.txt"""
from fractions import Fraction as F
from itertools import combinations, product
from math import e
import random
random.seed(5)
def solve(M, B):
    n = len(M); M = [a+b for a, b in zip(M, B)]
    for i in range(n):
        k = next(r for r in range(i, n) if M[r][i]); M[i], M[k] = M[k], M[i]; p = M[i][i]; M[i] = [x/p if x else x for x in M[i]]
        nz = [c for c in range(i, len(M[i])) if M[i][c]]
        for r in range(n):
            f = M[r][i]
            if r != i and f:
                for c in nz: M[r][c] -= f*M[i][c]
    return [r[n:] for r in M]
def det(M):
    M = [r[:] for r in M]; n = len(M); d = F(1)
    for i in range(n):
        k = next((j for j in range(i, n) if M[j][i]), None)
        if k is None: return F(0)
        if k != i: M[i], M[k] = M[k], M[i]; d = -d
        d *= M[i][i]
        for j in range(i+1, n):
            f = M[j][i]/M[i][i]; M[j] = [x-f*y for x, y in zip(M[j], M[i])]
    return d
def run(m, p, schedule):          # {pair: mean number of duels}, law of the final label, mean number of pairs drawn
    P = list(combinations(range(m), 2)); st = {tuple(range(m)): 0}; order = list(st); rows = []; i = 0
    while i < len(order):
        L = order[i]; row = {i: F(1)}; b = [F(0)]*(len(P)+m+1)
        for q, j, k in schedule(L):
            b[-1] += q
            if L[j] == L[k]: row[i] -= q; continue
            b[P.index((min(j, k), max(j, k)))] += q
            for w, l in ((j, k), (k, j)):
                n = list(L); n[l] = L[w]; n = tuple(n)
                if len(set(n)) == 1: b[len(P)+n[0]] += q*p[w][l]; continue
                if n not in st: st[n] = len(order); order.append(n)
                row[st[n]] = row.get(st[n], F(0))-q*p[w][l]
        rows.append((row, b)); i += 1
    n = len(order); x = solve([[r.get(c, F(0)) for c in range(n)] for r, _ in rows], [b for _, b in rows])[0]
    return x[:len(P)], x[len(P):-1], x[-1]
def weights(A): return [[A[j]/(A[j]+A[k]) if j != k else F(0) for k in range(len(A))] for j in range(len(A))]
def uniform(m): return lambda L: [(F(2, m*(m-1)), j, k) for j, k in combinations(range(m), 2)]
def mixed(L): return [(j, k) for j, k in combinations(range(len(L)), 2) if L[j] != L[k]]
schedules = {'first': lambda L: [(F(1), *mixed(L)[0])], 'last': lambda L: [(F(1), *mixed(L)[-1])]}
for A in ([1, 1, 1], [1, 2, 3], [1, 100, 100], [1, 1, 1, 1], [2, 5, 9, 30]):
    A = [F(a) for a in A]; m = len(A); law = [a/sum(A) for a in A]; n, l, d = run(m, weights(A), uniform(m))
    r = {k: run(m, weights(A), s) for k, s in schedules.items()}; pairs = list(combinations(A, 2))
    print('1 A', *A, '| each pair once', set(n) == {1}, 'law', l == law, 'pairs drawn', d, '| schedules: law', all(v[1] == law for v in r.values()),
          'identity', all(sum(x*a*b for x, (a, b) in zip(v[0], pairs)) == sum(a*b for a, b in pairs) for v in r.values()), 'duels', *['%.4f' % sum(v[0]) for v in r.values()])
for m in (3, 4):
    p = [[F(0)]*m for _ in range(m)]
    for j, k in combinations(range(m), 2): p[j][k] = F(random.randint(1, 19), 20) if m == 4 else F((9, 1, 9)[j+k-1], 10); p[k][j] = 1-p[j][k]
    n, l, d = run(m, p, uniform(m)); stat = all(sum(l[j]*p[k][j] for j in range(m)) == l[k]*sum(p[j][k] for j in range(m)) for k in range(m))
    print('2 arbitrary chances, m', m, '| each pair once', set(n) == {1}, 'pairs drawn', d, 'stationary law', stat, '| law', *l)
A = [F(1), F(2), F(3)]; w = weights(A); out = [F(0)]*3
for j, k in combinations(range(3), 2):
    o = 3-j-k
    for a, b in ((j, k), (k, j)): out[a] += w[a][b]*w[a][o]/3; out[o] += w[a][b]*w[o][a]/3
print('3 knock-out, weights 1 2 3: law', *out, 'instead of', *[a/6 for a in A])
for m in range(2, 6):
    ok = True; worst = 0.
    for _ in range(5):
        A = [F(2)**random.randint(0, 12) for _ in range(m)]; P = [[x/(m-1) for x in col] for col in zip(*weights(A))]
        for j in range(m): P[j][j] = 1-sum(P[j])
        T0 = 2*(m-1)*sum(F(1, i) for i in range(1, m)); eps = 1/(1+T0); I = lambda c: [[F(int(i == j))-c*P[i][j] for j in range(m)] for i in range(m)]
        G = I(F(1)); minor = lambda R: det([[G[i][j] for j in range(m) if j not in R] for i in range(m) if i not in R]); cof = [minor((r,)) for r in range(m)]
        tau = (sum(minor(R) for R in combinations(range(m), 2)) if m > 2 else F(1))/sum(cof); Q = I(1-eps)
        p = eps*(1-eps)**(m-1)*sum(cof)/det(Q); steps = sum(r[i] for i, r in enumerate(solve(Q, I(F(0)))))/p
        ok &= [c/sum(cof) for c in cof] == [a/sum(A) for a in A] and tau <= T0 and steps <= 2*e*(1+T0); worst = max(worst, float(steps))
    print('4 tree sampler, m', m, ok, 'largest mean number of steps %.1f, bound %.1f' % (worst, 2*e*(1+T0)))
def tree3(A):
    w = weights(A); acc = [F(0)]*3
    for c in range(3):
        i, j = [v for v in range(3) if v != c]
        acc[c] += w[c][i]*w[c][j]/3; acc[i] += w[i][c]*w[c][j]/3; acc[j] += w[j][c]*w[c][i]/3
    return acc
t = tree3([F(1), F(2), F(3)]); print('5 one random tree: law', [x/sum(t) for x in t] == [F(1, 6), F(1, 3), F(1, 2)], 'duels at equal weights', 2/sum(tree3([F(1)]*3)))
