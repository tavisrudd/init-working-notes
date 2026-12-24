"""Two chains without reversibility that no paths of length T can tell apart.

Ages 0,1,2,...; from age k the chain returns to 0 with probability h_k and else goes to k+1. p = 1-(1-g)^2.
Chain 0: h_k = p for all k (cut off here at age S, where h_S = 1). Chain 1: h_k = p for k < T and h_T = 1.
Printed: the norm of P on mean-zero functions in L^2(mu) for both chains (to be 1-g at most), the difference of the stationary
probabilities of age 0, the floor p(1-g)^(2T+2), and the largest difference of the laws of (X_0..X_T), found by listing all paths
through their return times in exact arithmetic for T <= 10 (the number of paths is 2^T)."""
import numpy as np
from fractions import Fraction as Fr


def chain(p, last):
    h = np.full(last+1, p); h[last] = 1
    P = np.zeros((last+1, last+1)); P[:, 0] = h
    for k in range(last): P[k, k+1] = 1-h[k]
    mu = np.cumprod(np.r_[1, 1-h[:-1]]); mu /= mu.sum()
    assert np.abs(mu@P-mu).max() < 1e-12
    r = np.sqrt(mu); A = r[:, None]*P/r[None]-np.outer(r, r)
    return mu, np.linalg.norm(A, 2)


def path_law(p, last, T):
    law = {(0,): Fr(1)}
    for _ in range(T):
        new = {}
        for x, w in law.items():
            h = Fr(1) if x[-1] == last else p
            for y, v in ((0, h), (x[-1]+1, 1-h)):
                if v: new[x+(y,)] = new.get(x+(y,), 0)+w*v
        law = new
    return law


print('   g    T   norm 0    norm 1    1-g    difference   floor      paths differ by')
for g, T in ((Fr(1, 10), 10), (Fr(1, 20), 30), (Fr(1, 5), 8), (Fr(2, 5), 6)):
    p = 1-(1-g)**2; S = 40*T
    m0, n0 = chain(float(p), S); m1, n1 = chain(float(p), T)
    d = m1[0]-m0[0]; fl = float(p*(1-g)**(2*T+2))
    exact = p/(1-(1-p)**(T+1))-p
    assert max(n0, n1) <= 1-float(g)+1e-9 and exact >= p*(1-g)**(2*T+2) and abs(d-float(exact)) < 1e-9
    if T <= 10:
        a, b = path_law(p, None, T), path_law(p, T, T)
        diff = max(abs(a.get(k, 0)-b.get(k, 0)) for k in set(a) | set(b)); assert diff == 0
    else: diff = 'not listed'
    print('%.2f %4d %9.6f %9.6f %5.2f  %.4e  %.4e   %s' % (g, T, n0, n1, 1-g, d, fl, diff))
print('all in order')
