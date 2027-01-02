"""Independent terminal classification check with SciPy quadrature."""
import numpy as np
from scipy.special import roots_legendre,betaincc
nodes,w=roots_legendre(256)
def verify(n,k,threshold=.95):
    # Independent integration for both sides of each terminal threshold.
    closest=1.
    for start in range(0,n+1,128):
        a=np.arange(start,min(n+1,start+128))[:,None]
        m=(a+1)/(n+2)
        s=np.sqrt(m*(1-m)/(n+3))
        l=np.maximum(0.,m-40*s)
        h=np.minimum(1.,m+40*s)
        # B cannot exceed x+.01 above x=.99. At b=n the integrand
        # has a kink here, so integrate the two pieces separately.
        split=np.clip(.99,l,h)
        x=l+(nodes+1)/2*(split-l)
        weights=w*(split-l)
        if (h>split).any():
            x=np.hstack((x,split+(nodes+1)/2*(h-split)))
            weights=np.hstack((weights,w*(h-split)))
        x=np.where(weights==0,.5,x)
        f=a*np.log(x)+(n-a)*np.log1p(-x)
        weights*=np.exp(f-np.where(weights>0,f,-np.inf).max(axis=1,keepdims=True))
        weights/=weights.sum(axis=1,keepdims=True)
        for offset in [-1,0]:
            b=k[a]+offset
            valid=((b>=0)&(b<=n)).ravel()
            if not valid.any():continue
            v=(weights*betaincc(b+1,n-b+1,np.minimum(1.,x+.01))).sum(axis=1)[valid]
            assert np.all((v>=threshold)==(offset==0)),(n,start,offset,v.min(),v.max())
            closest=min(closest,min(abs(v-threshold)))
    return closest
