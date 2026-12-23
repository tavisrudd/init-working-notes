"""First-order test of the Dirichlet process law with MERGING components and two component types.
Truth N(0,1). Base law: location uniform on [-3,3], type narrow (variance 1) or wide (variance rho).
As M->0, P(N=2|X)/P(N=1|X) = M*W/Z1 exactly, with W/Z1 an integral over the weight a and the two locations. The theorem says
W/Z1 = (share)*log n + O(1) with share gamma_narrow/2 + gamma_wide/max(2,rho). We print, for each type of the second
component, the median over data sets of J=W/Z1 per unit of that type's base mass, and its slope in log n.
Data are binned (3000 cells on [-9.5,9.5]). Quadrature in floating point. usage: second_program.py SEED DATASETS RHO...
Stored runs: seeds 1 and 2, 40 data sets, RHO = 4 8, each stopped after 600 seconds."""
import sys, numpy as np
from math import sqrt
seed, N = int(sys.argv[1]), int(sys.argv[2]); rhos = [float(x) for x in sys.argv[3:]]
x = np.linspace(-9.5, 9.5, 3001); x = (x[1:]+x[:-1])/2; dx = x[1]-x[0]
f = lambda t, v: np.exp(-(x[None, :]-np.atleast_1d(t)[:, None])**2/(2*v))/sqrt(2*np.pi*v)*dx
p = f(0., 1.)[0]; p = p/p.sum()
ns = [10**3, 10**5, 10**7, 10**9]
u = np.linspace(-5, 5, 21); du = u[1]-u[0]                       # mean of the pair, in units n^{-1/2}
g = np.exp(np.linspace(np.log(3e-4), np.log(3.), 26))            # distance of the second location (narrow type)
dg = g*(np.log(g[1])-np.log(g[0]))
print("seed", seed, "datasets", N)
def run(v, narrow):
    rng = np.random.default_rng([seed, int(10*v)]); J = []
    for n in ns:
        sn = 1/sqrt(n); la = np.linspace(-np.log(n)-9, np.log(.5), 60); a = np.exp(la); da = la[1]-la[0]; out = []
        X = rng.multinomial(n, p, size=N); m0 = X@x/n; S1 = []; tot = np.zeros(N); Z1 = np.zeros(N)
        th2 = np.concatenate([-g[::-1], g]) if narrow else np.linspace(-3, 3, 25)
        w2 = (np.concatenate([dg[::-1], dg]) if narrow else np.r_[.5, np.ones(23), .5]*(6/24))/6
        for k in range(N):
            nz = X[k] > 0; cn = X[k][nz].astype(float); xx = x[nz]; pp = p[nz]; m = m0[k]+u*sn
            for mm in m:                                         # one cluster at mm; two clusters with weighted mean mm
                r1 = np.exp(-(xx-mm)**2/2+xx**2/2); l1 = cn@np.log(r1); Z1[k] += np.exp(l1)
                t2 = np.clip(mm+th2, -3, 3) if narrow else th2
                q = np.exp(-(xx[None]-t2[:, None])**2/(2*v)+xx[None]**2/2)/sqrt(v)
                t1 = (mm-a[:, None]*t2[None])/(1-a[:, None]) if narrow else np.full((len(a), len(t2)), mm)
                jac = 1/(1-a)[:, None] if narrow else 1.
                f1 = np.exp(t1[..., None]*xx-t1[..., None]**2/2)
                L = np.log((1-a[:, None, None])*f1+a[:, None, None]*q[None])@cn
                one = n*np.log1p(-a)[:, None]+f_log(t1, xx, cn, n)
                ok = np.abs(t1) <= 3
                tot[k] += ((np.exp(L)-np.exp(one))*ok*jac*w2[None]/(1-a)[:, None]).sum()*da
        r = tot/Z1; J.append(np.median(r)); se = 1.2533*(np.quantile(r, .75)-np.quantile(r, .25))/1.349/sqrt(N)
        s = "" if len(J) < 2 else "slope %.3f" % ((J[-1]-J[-2])/np.log(100))
        print("variance %4.1f n %.0e J %.3f (%.3f) %s limit %.3f" % (v, n, J[-1], se, s, 1/max(2, v)), flush=True)
def f_log(t1, xx, cn, n): return t1*(cn@xx)-n*t1**2/2
run(1., True)
for v in rhos: run(v, False)
