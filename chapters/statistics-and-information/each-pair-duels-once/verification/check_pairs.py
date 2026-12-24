"""Uniformly random pairs that cannot be chosen.  Exact rational checks, standard library, a few seconds.
 1 c_n = mean of the maximum of independent exponentials with rates 1..n-1: values, c_n n(n-1)/2 against (n-1)^2, and the limit 4 pi/sqrt 3 - 6
 2 mean time until all but one have lost, for given weights: tends to c_n n(n-1)/2 for weights M^-j, below (n-1)^2 for all weights tried
 3 three candidates, two different pairs then accept or start again: law, and mean 5/2 / (2/3 + 2ABC/(3D)) <= 15/4
 4 star sampler: law for each hub, success chance (1+s)/prod(1+r_j), and the sampler with a hub found by duels: mean against 2(m-1)e^{2s}/(1+s)
 5 number of pairs drawn by the label process: mean (n-1)^2, tail below 3 (n-1)/(n+1) (1-2/(n(n-1)))^t
Run: python3 check_pairs.py ; the output must equal check_pairs.txt"""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import pi, sqrt, e, exp
import random
random.seed(20261223)
def c(n):
    d = {0: 1}                               # prod (1-x^k), coefficients
    for k in range(1, n):
        d = _mul(d, k)
    return -sum(F(v, a) for a, v in d.items() if a)
def _mul(d, k):
    r = {}
    for a, v in d.items():
        if v: r[a] = r.get(a, 0)+v; r[a+k] = r.get(a+k, 0)-v
    return r
for n in (2, 3, 4, 5, 10): print('1 n', n, 'c_n', c(n) if n < 6 else '%.6f' % c(n), 'lower bound %.4f' % (c(n)*n*(n-1)/2), 'label process', (n-1)**2)
print('1 n 60 c_n %.8f limit %.8f' % (c(60), 4*pi/sqrt(3)-6))
def rest(A):                                 # mean first time at which all but at most one have lost; losers are independent
    n = len(A); C = F(n*(n-1), 2); l = [sum(A[k]/(A[j]+A[k]) for k in range(n) if k != j)/C for j in range(n)]; V = {}
    for m in sorted(range(2**n), key=lambda m: bin(m).count('1')):       # m = set of candidates without a loss
        U = [j for j in range(n) if m >> j & 1]
        V[m] = F(0) if len(U) < 2 else (1+sum(l[j]*V[m & ~(1 << j)] for j in U))/sum(l[j] for j in U)
    return V[2**n-1]
for n in (2, 3, 4, 5):
    r = max(rest([F(random.randint(1, 99)) for _ in range(n)]) for _ in range(20))
    print('2 n', n, 'weights M^-j:', *['%.4f' % rest([F(M)**-j for j in range(n)]) for M in (10, 10**3, 10**6)], '| equal %.4f' % rest([F(1)]*n), '| largest of 20 random %.4f' % r)
for A in ([1, 1, 1], [1, 2, 3], [1, 100, 10000]):
    A = [F(a) for a in A]; S = sum(A); out = [F(0)]*3
    for b in range(3):
        a, k = [x for x in range(3) if x != b]
        out[a] += A[a]/(A[a]+A[b])*A[b]/(A[b]+A[k])/3; out[k] += A[k]/(A[k]+A[b])*A[b]/(A[b]+A[a])/3; out[b] += A[b]/(A[a]+A[b])*A[b]/(A[b]+A[k])/3
    p = A[0]*A[1]*A[2]; D = (A[0]+A[1])*(A[1]+A[2])*(A[0]+A[2]); s = sum(out)
    print('3 weights', *A, 'law', [x/s for x in out] == [a/S for a in A], 'mean', F(5, 2)/s, '%.4f' % (F(5, 2)/s), 'formula', F(5, 2)/s == F(5, 2)/(F(2, 3)+2*p/(3*D)))
for A in ([5, 2, 1, 1], [1, 1, 1, 1], [9, 5, 2, 1, 1]):
    A = [F(a) for a in A]; m = len(A); S = sum(A); ok = True; suc = []
    for h in range(m):
        o = [j for j in range(m) if j != h]; out = [F(0)]*m
        for w in product((0, 1), repeat=m-1):
            p = F(1)
            for j, x in zip(o, w): p *= (A[j] if x else A[h])/(A[j]+A[h])
            if sum(w) < 2: out[o[w.index(1)] if sum(w) else h] += p
        q = sum(out); suc.append(q); r = F(1)
        for j in o: r *= 1+A[j]/A[h]
        ok &= [x/q for x in out] == [a/S for a in A] and q == S/A[h]/r
    lead = {0: F(1)}                         # champion of a chain of duels
    for k in range(1, m):
        new = {k: F(0)}
        for g, p in lead.items(): new[g] = p*A[g]/(A[g]+A[k]); new[k] += p*A[k]/(A[g]+A[k])
        lead = new
    h = max(range(m), key=lambda j: A[j]); s = float(S/A[h]-1); mean = (m-1)/suc[h]; two = 2*(m-1)/sum(lead[j]*suc[j] for j in range(m))
    print('4 weights', *A, 'every hub exact', ok, '| known leader %.3f <= %.3f' % (mean, (m-1)*exp(s)/(1+s)), '| hub found by duels %.3f <= %.3f' % (two, 2*(m-1)*exp(2*s)/(1+s)))
for n in (2, 3, 8, 30):
    C = n*(n-1)/2; d = [0.]*(n+1); d[n] = 1.; mean = 0.; worst = 0.
    for t in range(int(20*C)+1):
        tail = sum(d[2:]); mean += tail; worst = max(worst, tail/(3*(n-1)/(n+1)*(1-1/C)**t)) if n > 2 or t == 0 else worst
        d = [0.]+[d[k]*(1-k*(k-1)/2/C)+(d[k+1]*(k+1)*k/2/C if k < n else 0.) for k in range(1, n+1)]
    print('5 n', n, 'mean %.4f' % mean, 'against', (n-1)**2, 'largest tail / bound %.4f' % worst)
