"""Simulation of the dyadic order of the chapter: two hypotheses, log odds at most K in absolute value, N pilot races at each observation, then the mean
number of races of the walk from the exact arc formula, averaged over 20 pilots and orders.  Three families, arranged so that the given order is bad.
Prints the mean cost of the walk without the pilot, divided by N^2.  Seed 20261223.  No certificate is possible.
Run: see README.md"""
import numpy as np
rng = np.random.default_rng(20261223)
def cost(l):
    N = len(l); L = l.sum(); P = np.concatenate([[0], np.cumsum(np.concatenate([l, l]))])
    with np.errstate(over='ignore'): return N+2*sum(np.exp(P[i+1:i+N]-P[i]-np.logaddexp(0, L)).sum() for i in range(N))
def order(h, idx, lo, hi, depth):
    if depth == 0 or len(idx) <= 1: return list(rng.permutation(idx))
    mid = (lo+hi)/2; a = [i for i in idx if h[i] < mid]; b = [i for i in idx if h[i] >= mid]
    if not a: return order(h, b, mid, hi, depth-1)
    if not b: return order(h, a, lo, mid, depth-1)
    A = iter(order(h, a, lo, mid, depth-1)); B = iter(order(h, b, mid, hi, depth-1)); n = len(idx)
    c = np.floor(np.arange(n+1)*len(a)/n+rng.random()).astype(int)
    return [next(A) if c[t+1] > c[t] else next(B) for t in range(n)]
top = 0.
for K in (1, 2):
    for name in ('two blocks', 'few large, near ties', 'uniform, sorted'):
        for N in (64, 256):
            e = N**-.5; r = int(N**.5); s = np.where(np.arange(N) < N//2, 1., -1.); l = K*s
            if name.startswith('few'): l = e*s; l[:r//2] = K; l[-(r//2):] = -K
            if name.startswith('uni'): l = np.linspace(K, -K, N)
            v = []
            for _ in range(20):
                q = 1/(1+np.exp(K)); p = np.clip(rng.binomial(N, 1/(1+np.exp(-l)))/N, q, 1-q)
                v.append(cost(l[order(np.log(p/(1-p)), np.arange(N), -K, K, int(np.ceil(.5*np.log2(N))))]))
            x = np.mean(v)/N**2; top = max(top, x)
            print('K %d  %-22s N %4d  walk/N^2: dyadic order %.2f, given order %.1e' % (K, name, N, x, cost(l)/N**2))
print('largest value for the dyadic order %.2f' % top)
