"""Signed averages against burn-in on two more chains.  Floating point, no error bounds; no proof uses the numbers.  usage: other_chains.py
Errors are root-mean-square, computed from the transition matrices, in units of the error of the mean of N exact draws for the same function ("ex"),
and in units of 1/(2 sqrt N), the worst value of that error.  The best burn-in is the average over the window B..T with the best B for this chain and function.
1  birth-death type Metropolis chain with 40 states and three wells, not lazy, start in a point of a well; phi: indicator of the right well (0), of the middle (1).
2  lazy random walk on the 7-cube, start at a vertex; phi: majority of the coordinates.
Weights: filter with noise at most 1.5 or 1.2 and degree about 1.02 T* or 1.2 T*, T* = log N/(pi g), composed with z^{2k}(1+z)/2 (chain 1) or z (chain 2), then a flat window.
3  the N from which the bound of the theorem on exact draws, without its o(1), is below 1/(2 sqrt N), for T = r T*: log N > 2 pi/(r-1)."""
import math, numpy as np
from scipy.optimize import linprog

def lp(K, hi, C, sc=1000.):
    n = K+1; m = 10*K; x = hi/2*(1+np.cos(np.pi*(np.arange(m)+.5)/m)); V = x[:, None]**np.arange(n)
    A = np.block([[sc*V, -sc*V, -np.ones((m, 1))], [-sc*V, sc*V, -np.ones((m, 1))], [np.ones((1, 2*n)), np.zeros((1, 1))]])
    for sc2 in (1., .3, .1, .03):
        for meth in ('highs-ds', 'highs-ipm'):
            B = A.copy(); B[:2*m, :2*n] *= sc2
            r = linprog(np.r_[np.zeros(2*n), 1], A_ub=B, b_ub=np.r_[np.zeros(2*m), C], A_eq=np.r_[np.ones(n), -np.ones(n), 0][None], b_eq=[1], bounds=[(0, None)]*(2*n+1), method=meth)
            if r.x is not None and r.status == 0:
                c = r.x[:n]-r.x[n:2*n]; return c/c.sum()
    raise SystemExit('LP failed')

def compose(c0, base, m):
    q = np.zeros(1); pw = np.ones(1)
    out = np.zeros((len(c0)-1)*(len(base)-1)+1)
    for u in c0:
        out[:len(pw)] += u*pw; pw = np.convolve(pw, base)
    return np.convolve(out, np.ones(m)/m)

def setup(P, mu, x0, phi, TM):
    f = phi; F = np.empty((TM+1, len(mu))); W = np.empty((TM+1, len(mu))); v = f.copy(); q = np.zeros(len(mu)); q[x0] = 1
    for j in range(TM+1): F[j] = v; W[j] = q; v = P@v; q = q@P
    return W@phi, (W*phi)@F.T        # mean at time j ; E phi(X_a) phi(X_{a+d})

def rmse(c, m1, G, tr, N):
    i = np.arange(len(c)); b = c@m1[:len(c)]
    s = c@G[np.minimum(i[:, None], i[None]), abs(i[:, None]-i[None])]@c
    return b-tr, math.hypot(b-tr, math.sqrt(max(s-b*b, 0)/N))

def run(name, P, mu, x0, phis, base, Ns):
    ev = np.sort(np.linalg.eigvals(P).real); g = 1-ev[-2]
    print('%s: gap %.4f, least eigenvalue %.3f, 1/mu(start) %.1f' % (name, g, ev[0], 1/mu[x0]))
    print('        N  phi   T/T*     T   bias/ex   signed/ex  signed*2sqrtN  best burn-in/ex')
    d = len(base)-1; hi = (1-g)**(d-1 if d > 1 and base[-2] else d)
    for N in Ns:
        Ts = math.log(N)/math.pi/g; TM = int(2.3*Ts)
        S = [setup(P, mu, x0, p, TM) for p in phis]
        for r1, C, rs in ((1.02, 1.5, (1.1,)), (1.2, 1.2, (1.25, 1.5, 2.2))):
            K = max(1, int(r1*Ts/d)); c0 = lp(K, hi, C)
            for r in rs:
                w = max(1, int(r*Ts)-K*d+1); c = compose(c0, base, w); T = len(c)-1
                for a, (p, (m1, G)) in enumerate(zip(phis, S)):
                    tr = mu@p; ex = math.sqrt(tr*(1-tr)/N); b, e = rmse(c, m1, G, tr, N)
                    bb = min(rmse(np.r_[np.zeros(B), np.ones(T+1-B)/(T+1-B)], m1, G, tr, N)[1] for B in range(0, T+1, max(1, T//40)))
                    print('%9d %4d %6.2f %5d %9.3f %10.3f %12.3f %14.3f' % (N, a, T/Ts, T, b/ex, e/ex, e*2*N**.5, bb/ex))
    return g

S = 40; x = np.linspace(-2.2, 2.2, S); U = .35*(1-np.cos(2.9*x))*2.6+.12*x*x-.1*x; mu = np.exp(-U); mu /= mu.sum(); P = np.zeros((S, S))
for i in range(S):
    for j in (i-4, i-3, i-2, i-1, i+1, i+2, i+3, i+4):
        if 0 <= j < S: P[i, j] = min(1, mu[j]/mu[i])/8
    P[i, i] = 1-P[i].sum()
phis = [(x > .8)*1., (abs(x) < 1.0)*1.]
k = 4; base = np.zeros(2*k+2); base[2*k] = base[2*k+1] = .5
g = run('1 three wells', P, mu, 3, phis, base, (10**4, 10**6))
import itertools
n = 7; V = np.array(list(itertools.product((0, 1), repeat=n))); H = (abs(V[:, None]-V[None]).sum(2) == 1)/n; Q = (H+np.eye(2**n))/2
run('2 cube', Q, np.ones(2**n)/2**n, 0, [(V.sum(1) > n/2)*1.], np.array([0., 1.]), (10**4, 10**6))
print('3  r = T/T*, least N'); print('  '.join('%.2f: %.1e' % (r, math.exp(2*math.pi/(r-1))) for r in (1.1, 1.25, 1.5, 1.57, 2)))
