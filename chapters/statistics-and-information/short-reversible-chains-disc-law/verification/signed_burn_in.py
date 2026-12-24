"""A signed burn-in followed by a plain average, against exact draws.  Floating point, no error bounds; no proof uses the numbers.  usage: signed_burn_in.py
The weights are the coefficients of p0(z^k) (1 + z + ... + z^(m-1))/m, where p0 has noise 1.2 and least supremum on [0,(1-g)^k] (linear programme, from g alone).
T is the degree of the product, T1 that of p0(z^k).  All errors are root-mean-square, computed exactly from the transition matrices.
A  g = 0.01, N = 10^6: worst error over 12 two-state chains (stationary mass 1/4 or 1/2 of A, second eigenvalue 0, .5, .9, .97, .985, .99, start in A, phi = 1_A),
   in units of 1/(2 sqrt N), the worst error of the mean of N exact draws; and a lower bound for the bias of nonnegative weights of sum 1.
B  the 24-state double well of short_chains.py (gap 0.0094, phi = right well), N = 10^4 and 10^6: the same weights, the best burn-in average (best start B of the
   window B..T for this chain), and the mean of N exact draws, whose error is sqrt(mu(phi)(1-mu(phi))/N)."""
import math, numpy as np
from scipy.optimize import linprog


def design(K, hi, C, sc):
    n = K+1; M = 10*K; x = hi/2*(1+np.cos(np.pi*(np.arange(M)+.5)/M)); V = x[:, None]**np.arange(n)
    A = np.block([[sc*V, -sc*V, -np.ones((M, 1))], [-sc*V, sc*V, -np.ones((M, 1))], [np.ones((1, 2*n)), np.zeros((1, 1))]])
    r = linprog(np.r_[np.zeros(2*n), 1], A_ub=A, b_ub=np.r_[np.zeros(2*M), C], A_eq=np.r_[np.ones(n), -np.ones(n), 0][None], b_eq=[1], bounds=[(0, None)]*(2*n+1), method='highs')
    c = r.x[:n]-r.x[n:2*n]; return c/c.sum()


def weights(c0, k, m):
    c = np.zeros((len(c0)-1)*k+m)
    for j, u in enumerate(c0): c[j*k:j*k+m] += u/m
    return c


print('A'); g, N, k, K = .01, 10**6, 12, 45; c0 = design(K, (1-g)**k, 1.2, 2000.)
print('log N/(pi g) = %.0f, log N/(2g) = %.0f, noise %.3f, T1 = %d' % (math.log(N)/math.pi/g, math.log(N)/2/g, abs(c0).sum(), K*k))
print('     T   signed  nonnegative >=')
for m in (1, 100, 300, 1000):
    c = weights(c0, k, m); T = len(c)-1; i = np.arange(T+1); D = abs(i[:, None]-i[None]).astype(float); E = np.minimum(i[:, None], i[None]); worst = 0
    for al in (.25, .5):
        for x in (0., .5, .9, .97, .985, 1-g):
            q = al+(1-al)*x**i.astype(float); mean = c@q; ex = c@(q[E]*(al+(1-al)*x**D))@c; worst = max(worst, math.sqrt((mean-al)**2+(ex-mean**2)/N))
    print('%6d %8.2f %10.2f' % (T, worst*2*N**.5, .75*(1-g)**T*2*N**.5))

S = 24; e = np.linspace(-1.5, 1.5, S); U = 1.6*(e*e-1)**2+.25*e; mu = np.exp(-U); mu /= mu.sum(); P = np.zeros((S, S))
for i in range(S):
    for j in (i-3, i-2, i-1, i+1, i+2, i+3):
        if 0 <= j < S: P[i, j] = min(1, mu[j]/mu[i])/6
    P[i, i] = 1-P[i].sum()
P = (P+np.eye(S))/2; g = 1-np.sort(np.linalg.eigvals(P).real)[-2]; phi = (e > 0)*1.; tr = mu@phi
TM = 1700; PP = [np.eye(S)]
for j in range(TM): PP.append(PP[-1]@P)
F = np.array([p@phi for p in PP]); W = np.array([p[2] for p in PP]); m1 = W@phi; G = (W*phi)@F.T
print('B  gap %.4f, 1/mu(start) = %.1f' % (g, 1/mu[2]))
print('       N    T1     T   signed bias      signed   burn-in (B)      exact draws')
for N, k, K in ((10**4, 10, 39), (10**6, 14, 42)):
    c0 = design(K, (1-g)**k, 1.2, 1000.); print('N = %d: log N/(pi g) = %.0f, log N/(2g) = %.0f' % (N, math.log(N)/math.pi/g, math.log(N)/2/g))
    for m in (1, 100, 300, 1000):
        c = weights(c0, k, m); T = len(c)-1; i = np.arange(T+1); C2 = G[np.minimum(i[:, None], i[None]), abs(i[:, None]-i[None])]
        def rmse(c): b = c@m1[:T+1]; return b-tr, math.hypot(b-tr, math.sqrt(max(c@C2@c-b*b, 0)/N))
        best = min((rmse(np.r_[np.zeros(B), np.ones(T+1-B)/(T+1-B)])[1], B) for B in range(0, T+1, max(1, T//60)))
        b, r = rmse(c); print('%8d %5d %5d   %+.2e   %.2e   %.2e (%d)   %.2e' % (N, K*k, T, b, r, best[0], best[1], math.sqrt(tr*(1-tr)/N)))
print('end')
