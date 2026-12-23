"""Check of the two-component law. Data N(0,1); fitted (1-a)N(0,1)+aN(0,rho), Beta(al,al) weight, al=c/log n.
Everything is computed for the experiment in which |X| is binned (4000 bins); the binned likelihood ratio is exact for
that experiment, so no Monte Carlo error enters except through the data. Prints the mean over data sets of
  P1    = posterior probability that one label is occupied (limit exp(-c/max(2,rho)))
  slope = d/dlog n of J_n, J_n = int (L_n(a)-(1-a)^n) da/a  (limit 1/max(2,rho): the hidden share per unit of c)
The slope uses the median of J_n over data sets, since the mean has heavy tails (E J_n is exactly about log n).
Floating point. usage: two_component.py SEED DATASETS
The tables use seeds 1 and 2 with 1500 data sets."""
import sys, numpy as np
from math import erfc, sqrt
seed, N = int(sys.argv[1]), int(sys.argv[2])
e = np.linspace(0, 9.5, 4001)
sf = lambda s: np.array([erfc(t/s/sqrt(2)) for t in e])
def cells(s):
    S = sf(s); return np.append(S[:-1]-S[1:], S[-1])
p = cells(1.0); p = p/p.sum()
ns = [10**2, 10**4, 10**6, 10**8, 10**10, 10**12]
c = 1.0
print("seed", seed, "datasets", N, "c", c)
for rho in (1.5, 2.0, 3.0, 5.0, 10.0):
    q = cells(sqrt(rho)); q = q/q.sum(); R = q/p
    rng = np.random.default_rng([seed, int(10*rho)]); J = []
    for n in ns:
        ly = np.linspace(-np.log(n)-14, np.log(.5), 700); a = np.exp(ly); dl = ly[1]-ly[0]
        G = np.log1p(a[:, None]*(R-1)[None, :]); al = c/np.log(n)
        pr = al*np.exp(al*ly)*(1-a)**(al-1)
        lo = np.exp(al*ly[0])            # mass below the grid, where L=1 and nothing is occupied
        P1 = []; Jn = []
        for _ in range(N):
            L = np.exp(np.minimum(G @ rng.multinomial(n, p), 700)); one = np.exp(n*np.log1p(-a))
            P1.append((lo+(pr*one).sum()*dl)/(lo+(pr*L).sum()*dl)); Jn.append(((L-one).sum())*dl)
        J.append(np.median(Jn)); se = 1.2533*(np.quantile(Jn,.75)-np.quantile(Jn,.25))/1.349/sqrt(N)
        s = "" if len(J) < 2 else "slope %.3f" % ((J[-1]-J[-2])/np.log(100))
        print("rho %5.1f n %.0e P1 %.3f (%.3f) limit %.3f  J %.3f (%.3f) %s limit %.3f" % (rho, n, np.mean(P1),
              np.std(P1)/sqrt(N), np.exp(-c/max(2, rho)), J[-1], se, s, 1/max(2, rho)), flush=True)
