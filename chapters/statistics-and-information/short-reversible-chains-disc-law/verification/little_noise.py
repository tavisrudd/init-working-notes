r"""Filters whose noise exceeds 1 by little.  eps = min sup_{[0,x0]}|p|, p(z) = sum_{j<=T} c_j z^j, p(1) = 1, sum|c_j| <= C, x0 = e^{-s/T}.
solve : HiGHS primal and dual, rounded to rationals (JSON lines).  check FILE : exact checks as in filter_bounds.py:
  primal: rational c with sum 1; sup <= grid maximum at Chebyshev points / cos(pi T/(2M)) (Ehlich-Zeller), C' = sum|c| computed;
  dual:   atoms with total variation 1; moments m_j; eps >= min m - (C-1)/2 (max m - min m).
Printed: Lam/s from both sides, and s-scaled theory with kap = log((C+1)/(C-1))/s: lower Phi(kap) - log((C+1)/2)/s (the bound for measures), linear upper value, disc bound.
usage: little_noise.py solve > F ; little_noise.py check F"""
import json, math, sys
from fractions import Fraction as Fr
CASES = [(c, s, 0) for c in (1.05, 1.2, 1.5, 2, 4) for s in (2, 4, 6, 8, 10)]+[(None, s, k) for k in (.2, .4, .7) for s in (4, 8, 12)]
def curve(L, s):
    l = lambda t: (1+t*t)*math.atan(t)-t; lo, hi = 0., 60.
    for _ in range(200):
        t = (lo+hi)/2
        if l(t)*s < L: lo = t
        else: hi = t
    return (1+hi*hi)*(math.pi/2-math.atan(hi))+hi
def Nk(k):
    if k >= 1: return 1.
    lo, hi = 0., 1.
    for _ in range(200):
        y = (lo+hi)/2
        if math.sqrt(1-y*y)-y*math.acos(y) > k: lo = y
        else: hi = y
    return math.sqrt(1-lo*lo)+lo*math.asin(lo)
def solve():
    import numpy as np
    from scipy.optimize import linprog
    for C, s, k in CASES:
        T = 12*s+16; C = C or 1+2*math.exp(-k*s); C = round(C, 9); x0 = Fr(round(math.exp(-s/T)*10**9), 10**9); M = 8*T
        X = [Fr(round((1-math.cos(math.pi*(i+.5)/M))/2*10**12), 10**12)*x0 for i in range(M)]
        x = np.array([float(u) for u in X]); V = x[:, None]**np.arange(T+1); n = T+1; found = None
        for e in (1.2, 1.0, 1.4, .8, .5):            # row scaling exp(e s); the best rounded dual value decides
            sc = math.exp(e*s)
            A = np.block([[sc*V, -sc*V, -np.ones((M, 1))], [-sc*V, sc*V, -np.ones((M, 1))], [np.ones((1, 2*n)), np.zeros((1, 1))]])
            for meth in ('highs-ds', 'highs-ipm'):
                r = linprog(np.r_[np.zeros(2*n), 1], A_ub=A, b_ub=np.r_[np.zeros(2*M), C], A_eq=np.r_[np.ones(n), -np.ones(n), 0][None], b_eq=[1],
                            bounds=[(0, None)]*(2*n+1), method=meth, options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
                if r.status or r.x is None: continue
                c = r.x[:n]-r.x[n:2*n]; t = -r.ineqlin.marginals[:M]+r.ineqlin.marginals[M:2*M]; t = t/np.abs(t).sum()
                for sg in (1, -1):
                    m = V.T@(sg*t); v = m.min()-(C-1)/2*(m.max()-m.min()); gap = np.abs(V@c).max()/v if v > 0 else 1e99
                    if found is None or gap < found[0]: found = gap, c, sg*t
            if found and found[0] < 1.02: break
        if found is None: continue
        c = [round(u*10**18) for u in found[1]]; c[0] += 10**18-sum(c)
        at = [[str(X[i]), round(found[2][i]*10**16)] for i in range(M) if abs(found[2][i]) > 1e-15]
        print(json.dumps(dict(T=T, s=s, C=str(Fr(round(C*10**9), 10**9)), x0=str(x0), k=k, c=c, atoms=at)), flush=True)
def check(name):
    print('       C-1    s    T   Lam/s>=  Lam/s<=   (Lam-pi s/2)   kap   Phi(kap)-cor   linear   disc'); n = 0
    for line in open(name):
        d = json.loads(line); T, x0, C = d['T'], Fr(d['x0']), Fr(d['C']); s = -T*math.log(x0)
        c = [Fr(u, 10**18) for u in d['c']]; assert sum(c) == 1 and len(c) == T+1; C1 = sum(map(abs, c)); M = 8*T; top = 0
        for i in range(M):
            x = x0*Fr(round((math.cos(math.pi*(i+.5)/M)+1)/2*10**18), 10**18); v = Fr(0)
            for u in reversed(c): v = v*x+u; v = Fr(round(v*10**40), 10**40)
            top = max(top, abs(v))
        up = float(top)/math.cos(math.pi*T/(2*M)); tot = sum(abs(w) for _, w in d['atoms']); mom = [Fr(0)]*(T+1)
        for x, w in d['atoms']:
            x, q = Fr(x), Fr(w, tot); assert 0 <= x <= x0
            for j in range(T+1): mom[j] += q; q = Fr(round(q*x*10**40), 10**40)
        lo = float(min(mom)-(C-1)/2*(max(mom)-min(mom))); C = float(C); C1 = float(C1)
        if lo <= 0 or up/lo > 1.3 or C1-1 > (C-1)*(1+1e-4): print('%10.2e %4.0f %4d   no certificate' % (C-1, s, T)); continue
        a, b = -math.log(up)/s, -math.log(lo)/s; k = math.log((C+1)/(C-1))/s; low = Nk(k)-math.log((C+1)/2)/s; kk = min(1, math.log(2/(C-1))/s); disc = curve(math.log(C), s)
        assert a <= b <= disc+1e-9 and b >= low; n += 1
        print('%10.2e %4.0f %4d  %8.4f %8.4f  %10.3f  %8.3f  %8.4f  %8.4f %8.4f' % (C-1, s, T, a, b, (b-math.pi/2)*s, k, low, max(kk, 0)+(1-max(kk, 0))*math.pi/2, disc))
    print(n, 'cases certified, all in order')
if __name__ == '__main__': solve() if sys.argv[1] == 'solve' else check(sys.argv[2])
