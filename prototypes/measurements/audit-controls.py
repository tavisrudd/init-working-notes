"""Recompute both sides of winning count boundaries independently."""
import csv
import numpy as np
from scipy.special import ndtri,rel_entr
from controls import d,lookup
from cutoff_check import verify

def audit(method,n,t,k):
    if method=='bayes':
        return verify(n,k,t)
    for offset in [-1,0]:
        b=k+offset
        valid=(b>=0)&(b<=n)
        x,y=np.flatnonzero(valid)/n,b[valid]/n
        lo,hi=np.zeros_like(x),np.full_like(x,.99)
        for _ in range(55):
            p=(lo+hi)/2
            q=p+.01
            up=(x-p)*q*(1-q)+(y-q)*p*(1-p)>0
            lo,hi=np.where(up,p,lo),np.where(up,hi,p)
        diff=y-x-.01
        if method=='fm':
            z=diff*np.sqrt(n/(p*(1-p)+q*(1-q)))
        else:
            kl=lambda r,s:rel_entr(r,s)+rel_entr(1-r,1-s)
            z=np.sign(diff)*np.sqrt(np.maximum(0,2*n*(kl(x,p)+kl(y,q))))
        assert np.all((z>=ndtri(t))==(offset==0)),(method,n,t,offset)

seen=set()
verify(5000,d.cut(5000,'.95'))
for row in csv.DictReader(open(d.root/'control-fit.csv')):
    if not int(row['eligible']):continue
    for key in ['low','high','final']:
        spec=(row['method'],d.N if key=='final' else int(row['look']),float(row[key]))
        if spec not in seen:
            audit(*spec,lookup(*spec))
            seen.add(spec)
print('Audited',len(seen),'distinct sequential cutoffs and the fixed reference.')
