"""Common binomial design and Fourier evaluation."""
from pathlib import Path
import csv
from functools import lru_cache
from itertools import product
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
from scipy.stats import binom

root=Path.home()/'.cache/working-notes/sequential'
BASE=[.02,.05,.10,.15,.20,.35,.50]
TEST=[.03,.075,.125,.175,.25,.30,.40,.45]
GAPS=[0,.01,.015,.02,.025,.03,.04,.05]
N=6250
LO=['.10','.20','.30','.35','.40','.45','.50','.55','.60','.65','.70']
HI=['.960','.965','.970','.975','.980','.985','.990','.995']
END=['.960','.962','.964','.966','.968','.970','.972','.975']

@lru_cache(None)
def cut(n,label):
    i,k=np.loadtxt(root/f'design-{n}-{label}.csv',delimiter=',',dtype=int).T
    assert np.array_equal(i,np.arange(n+1)) and (np.diff(k)>=0).all()
    assert np.array_equal(k,n+1-np.searchsorted(k,n-i,side='right'))
    return k

@lru_cache(None)
def pmf(n,p):
    v=binom.pmf(np.arange(n+1),n,p)
    return v/v.sum()

def tail(v):
    return np.r_[np.cumsum(v[::-1])[::-1],0.]

def fixed(p,q):
    return pmf(5000,p)@tail(pmf(5000,q))[cut(5000,'.95')]

def evaluate(m,p,cut=cut,LO=LO,HI=HI,END=END):
    # Given interim A count i, the required B count at the first
    # look is K(i+A2)-B2. Its CDF is conditional power.
    r=N-m
    a=pmf(m,p)
    i=np.flatnonzero(a>1e-18)
    u=pmf(r,p)
    ix=np.flatnonzero(u>1e-18)
    js=[round(p+gap,6) for gap in GAPS]
    b=np.array([pmf(m,q) for q in js])
    v=np.array([pmf(r,q) for q in js])
    vx=np.flatnonzero(v.max(axis=0)>1e-18)
    assert np.all(np.diff(vx)==1)
    boundary=np.array([cut(m,k)[i] for k in LO+HI])
    early=np.array([a[i]@tail(row)[boundary].T for row in b])
    traffic=m+r*(early[:,:len(LO),None]-early[:,None,len(LO):])
    for label in END:
        k=cut(N,label)
        z=k[i[:,None]+ix]
        origin=int(z.min())
        length=int(z.max()-origin+1)
        mass=np.bincount(((z-origin)+length*np.arange(len(i))[:,None]).ravel(),
                         np.broadcast_to(u[ix],z.shape).ravel(),minlength=len(i)*length).reshape(len(i),length)
        size=next_fast_len(length+len(vx)-1)
        fk=rfft(mass,size)
        launch=[]
        for row,q in enumerate(js):
            fv=rfft(v[row,vx[::-1]],size)
            cond=irfft(fk*fv,size).cumsum(axis=1)
            # Restrict to the material B1 mass before taking suffix sums.
            j=np.flatnonzero(b[row]>1e-18)
            idx=j-origin+vx[-1]
            prob=cond[:,idx.clip(0,size-1)]
            prob[:,idx<0]=0
            joint=prob*(a[i,None]*b[row,j])
            reached=np.pad(joint[:,::-1].cumsum(axis=1)[:,::-1],((0,0),(0,1)))
            assert abs(joint.sum()-pmf(N,p)@tail(pmf(N,q))[k])<1e-10
            active=reached[np.arange(len(i)),np.searchsorted(j,boundary)].sum(axis=1)
            launch.append(early[row,None,len(LO):]+active[:len(LO),None]-active[None,len(LO):])
        yield label,traffic,np.array(launch)
