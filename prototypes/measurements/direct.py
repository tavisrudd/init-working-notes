"""Direct sums for arbitrary two-stage arm sizes and cutoff tables."""
from design import N,pmf,tail
import numpy as np

def replay(p,q,m,l,h,z):
    a=pmf(m,p)
    b=pmf(m,q)
    c=pmf(N-m,p)
    d=pmf(N-m,q)
    assert (l<=h).all()
    win=a@tail(b)[h]
    go=a@tail(b)[l]-win
    u=np.flatnonzero(c>1e-19)
    v=np.flatnonzero(d>1e-19)
    assert u[-1]-u[0]+1==len(u) and v[-1]-v[0]+1==len(v)
    extra=0.
    for i in np.flatnonzero(a>1e-19):
        if h[i]==l[i]:continue
        mixed=np.convolve(b[l[i]:h[i]],d[v])
        t=tail(mixed)
        extra+=a[i]*(c[u]@t[np.clip(z[i+u]-l[i]-v[0],0,len(mixed))])
    prob=win+extra
    marginal=pmf(N,p)@tail(pmf(N,q))[z]
    assert marginal-(1-win-go)-1e-10<=prob<=marginal+win+1e-10
    return prob,m+(N-m)*go
