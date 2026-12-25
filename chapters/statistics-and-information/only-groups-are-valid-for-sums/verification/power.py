"""How strong is the test from the powers of one permutation? Simulation, normal data, no certificate; standard errors about 0.002.
Two samples of m, shift delta (in standard deviations) of the first; statistic: sum of the first sample, one-sided, reject if p <= level.
cyc M : powers of a permutation of order M with a uniformly random numbering in each trial; rnd M : identity and M-1 fresh random
permutations; t : one-sided t test at the same level.   usage: uv run --with numpy --with scipy python power.py"""
import numpy as np
from scipy.stats import t as tl
R=np.random.default_rng(20261225); B=40000
def order(cycles,n):                       # permutation with the given cycle lengths, rest fixed
    s=np.arange(n); p=0
    for c in cycles: s[p:p+c]=p+(np.arange(c)+1)%c; p+=c
    return s
def run(m,cycles,delta):
    n=2*m; M=int(np.lcm.reduce(cycles)); s=order(cycles,n); X=R.standard_normal((B,n)); X[:,:m]+=delta
    lab=R.permuted(np.tile(np.arange(n)<m,(B,1)),axis=1)          # which cycle positions hold the first sample
    Y=np.empty_like(X); Y[lab]=X[:,:m].ravel(); Y[~lab]=X[:,m:].ravel()
    t0=(Y*lab).sum(1); cyc=np.ones(B,int); g=s.copy()
    for _ in range(M-1): cyc+=(Y[:,g]*lab).sum(1)>=t0-1e-9; g=g[s]
    rnd=np.ones(B,int)
    for _ in range(M-1): rnd+=(R.permuted(X,axis=1)[:,:m]).sum(1)>=t0-1e-9
    d=X[:,:m].mean(1)-X[:,m:].mean(1); sp=np.sqrt((X[:,:m].var(1,ddof=1)+X[:,m:].var(1,ddof=1))/2)
    T=d/(sp*np.sqrt(2/m)); return M,[(cyc==1).mean(),(rnd==1).mean(),(T>tl.ppf(1-1/M,2*m-2)).mean()]
for m,c in ((10,(20,)),(10,(4,5)),(5,(4,5)),(5,(2,3,5))):
    for delta in (0,.5,1,1.5,2):
        M,r=run(m,c,delta); print(f"m={m} cycles={c} level 1/{M} delta={delta}: cyc {r[0]:.3f}  rnd {r[1]:.3f}  t {r[2]:.3f}")
