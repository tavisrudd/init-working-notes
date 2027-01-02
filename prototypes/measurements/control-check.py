"""Score frozen winners independently of the FFT tuning implementation."""
import csv
import numpy as np
from direct import replay
from controls import d,lookup
from concurrent.futures import ProcessPoolExecutor

from controls import FRESH
from controls import MID

def check(fit):
    name,grid=fit['method'],fit['grid']
    m=int(fit['look'])
    l,h,z=[lookup(name,n,fit[key]) for n,key in [(m,'low'),(m,'high'),(d.N,'final')]]
    for k in (l,h,z):
        n=len(k)-1
        assert np.array_equal(k,n+1-np.searchsorted(k,np.arange(n,-1,-1),side='right'))
    result=[]
    for group,rates in [('training',d.BASE),('previous',d.TEST),('fresh',FRESH),('mid',MID),
                        ('stress',[0.,.0001,.001,.005,.01,.55,.60,.65,.70,.75,.80,.85,.90,.925,.94,.95,.96,.97,.98,.985,.989,.99])]:
        for p in rates:
            for g in sorted(d.GAPS+[.011,.0125]):
                q=round(p+g,6)
                if q>1:continue
                win,time=replay(p,q,m,l,h,z)
                base=d.fixed(p,q)
                result.append([name,grid,group,p,g,base,win,win-base,time,1-time/5000])
    tr=[row for row in result if row[2]=='training']
    assert abs(np.mean([x[-2] for x in tr if x[4] in [0,.03]])-float(fit['objective']))<1e-7
    assert abs(max(x[6] for x in tr if x[4]==.01)-float(fit['alpha']))<1e-10
    assert abs(min(x[7] for x in tr if x[4]>=.015)-float(fit['min_gain']))<1e-10
    return result

if __name__=='__main__':
    with open(d.root/"control-fit.csv") as f: fits=[r for r in csv.DictReader(f) if int(r["eligible"])]
    with ProcessPoolExecutor(3) as pool:
        results=list(pool.map(check,fits))
    with open(d.root/'control-check.csv','w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('method grid split baseline gap fixed launch delta expected saved'.split())
        for r in results: out.writerows(r)
    for r in results:
        for subset in ['previous','fresh','mid','stress']:
            x=[z for z in r if z[2]==subset]
            t=np.mean([z[-2] for z in x if z[4] in [0,.03] and z[3]<=.97])
            a=max(z[6] for z in x if z[4]==.01)
            e=max(z[7] for z in x if z[4]==.01)
            loss=min(z[7] for z in x if z[4]>=.015)
            print(*r[0][:2],subset,round(t,3),round(a,7),round(e,7),round(loss,10))
