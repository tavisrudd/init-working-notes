r"""Certified values of the least supremum of a filter.

eps(T,g,C) = min { sup_{[0,1-g]} |p| : deg p <= T, p(1)=1, sum|coefficients| <= C }.
solve : HiGHS primal and dual, rounded to rationals, printed as JSON lines. Floating point is used only to find the certificate.
check : exact rational arithmetic. For each line
  primal  c rational, sum c = 1; sup is bounded by the grid maximum at Chebyshev points of the interval divided by cos(pi T/(2M))
          (Ehlich-Zeller), and the coefficient sum C' is computed exactly.
  dual    atoms (x_i, t_i), sum|t_i| = 1. With m_j = sum t_i x_i^j, the value  min m_j - (C-1)/2 (max m_j - min m_j)
          is a lower bound for eps(T,g,C) (duality lemma of the chapter).
  Prints Lam from both sides and the exact upper bound of the noise-depth inequality, s = T log(1/(1-g)); asserts Lam <= bound.
usage: filter_bounds.py solve > FILE ; filter_bounds.py check FILE
"""
import json, math, sys
from fractions import Fraction as Fr
from disc import curve
def solve():
    import numpy as np
    from scipy.optimize import linprog
    for T, s, Cs in ((20,2,(1,2,10,100)), (40,1,(2,10,100,1000)), (40,4,(1,2,10,100)), (60,4,(2,10,100)), (60,6,(2,10))):
        g = Fr(s, T); e = 1-g; M = 12*T
        X = [Fr(round((1-math.cos(math.pi*(i+.5)/M))/2*10**9), 10**9)*e for i in range(M)]
        x = np.array([float(u) for u in X]); V = x[:,None]**np.arange(T+1); n = T+1
        for C in Cs:
            A = np.block([[V,-V,-np.ones((M,1))],[-V,V,-np.ones((M,1))],[np.ones((1,2*n)),np.zeros((1,1))]])
            r = linprog(np.r_[np.zeros(2*n),1], A_ub=A, b_ub=np.r_[np.zeros(2*M),C], A_eq=np.r_[np.ones(n),-np.ones(n),0][None], b_eq=[1],
                        bounds=[(0,None)]*(2*n+1), method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
            c = [round((r.x[j]-r.x[n+j])*10**14) for j in range(n)]; c[0] += 10**14-sum(c)
            t = -r.ineqlin.marginals[:M]+r.ineqlin.marginals[M:2*M]
            best = None
            for sg in (1,-1):
                at = [(i, round(sg*t[i]*10**14)) for i in range(M) if abs(t[i]) > 1e-13]
                m = V.T@(sg*t)
                v = m.min()-(C-1)/2*(m.max()-m.min())
                if best is None or v > best[0]: best = (v, at)
            print(json.dumps(dict(T=T, s=s, C=C, c=c, atoms=[[str(X[i]), w] for i, w in best[1]])))
def check(name):
    print('   T  s     C   Lam>=     Lam<=    bound   bound-Lam')
    for line in open(name):
        d = json.loads(line); T, C = d['T'], d['C']; g = Fr(d['s'], T); e = 1-g
        c = [Fr(u, 10**14) for u in d['c']]; assert sum(c) == 1 and len(c) == T+1
        C1 = sum(map(abs, c)); M = 12*T; top = 0
        for i in range(M):                     # Chebyshev points in floating cosine, evaluated exactly at 60 digits via Fractions
            x = e*Fr(math.cos(math.pi*(i+.5)/M)+1)/2; x = Fr(round(x*10**18), 10**18); v = Fr(0)
            for u in reversed(c): v = v*x+u; v = Fr(round(v*10**30), 10**30)
            top = max(top, abs(v))
        up = float(top)/math.cos(math.pi*T/(2*M))
        tot = sum(abs(w) for _, w in d['atoms'])
        mom = [Fr(0)]*(T+1)
        for x, w in d['atoms']:
            x, q = Fr(x), Fr(w, tot); assert 0 <= x <= e
            for j in range(T+1): mom[j] += q; q = Fr(round(q*x*10**30), 10**30)
        lo = float(min(mom)-Fr(C-1, 2)*(max(mom)-min(mom)))
        s = -T*math.log(1-float(g)); bd = curve(math.log(C), s)
        assert lo > 0 and float(C1) < C*(1+1e-6) and up >= lo
        a, b = -math.log(up), -math.log(lo)
        assert b-a < .1 and b < bd
        print('%4d %2d %5d %8.4f %8.4f %8.4f %8.4f' % (T, d['s'], C, a, b, bd, bd-b))
    print('all in order')
if __name__ == '__main__': solve() if sys.argv[1] == 'solve' else check(sys.argv[2])
