"""Compute tiny no-launch probabilities directly, never subtract from one."""
import numpy as np
from scipy.stats import binom
import controls as c
from controls import d
p,q=.02,.06
def pm(n,r):
    return binom.pmf(np.arange(n+1),n,r)
def below(v):
    return np.r_[0.,np.cumsum(v)]
def fail(l,h,z):
    a,b=pm(3000,p),pm(3000,q)
    u,v=pm(3250,p),pm(3250,q)
    early=a@below(b)[l]
    late=0.
    for i in np.flatnonzero(a>1e-35):
        if l[i]==h[i]:continue
        mix=np.convolve(b[l[i]:h[i]],v)
        late+=a[i]*(u@below(mix)[np.clip(z[i:i+3251]-l[i],0,len(mix))])
    return early,late
fixed=pm(5000,p)@below(pm(5000,q))[d.cut(5000,'.95')]
for name,low in [('bayes',.46),('bayes',.47),('lr',.47)]:
    early,late=fail(*(c.lookup(name,n,t) for n,t in [(3000,low),(3000,.977),(6250,.964)]))
    print(name,low,fixed,early,late,fixed-early-late)
    assert (fixed-early-late < -1e-10)==(name=='bayes' and low==.47)
