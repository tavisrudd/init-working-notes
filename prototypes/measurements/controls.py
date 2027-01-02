"""Matched designs on a common ordered success-count lattice."""
import csv,sys,subprocess
from functools import lru_cache
import numpy as np
from scipy.special import ndtri
import design as d
FRESH=[.025,.06,.09,.14,.185,.225,.275,.325,.375,.425,.475]
rates=sorted(d.BASE+d.TEST+FRESH)
MID=[round((p+q)/2,6) for p,q in zip(rates,rates[1:])]
methods=['fm','lr','bayes']
low=sorted(set(float(x) for x in d.LO)|{x/100 for x in range(32,61)})
high=sorted(set(float(x) for x in d.HI)|{x/1000 for x in range(965,991)})
end=sorted(set(float(x) for x in d.END)|{x/1000 for x in range(960,976)})
def build(method):
    for n in [2000,2500,3000,d.N]:
        levels=end if n==d.N else low+high
        values=levels if method=='bayes' else ndtri(levels)
        with (d.root/f'control-{method}-{n}').open('w') as f:
            subprocess.run([d.root/'controls',method,str(n),*map(str,values)],stdout=f,check=True)
    if method=='bayes':
        with (d.root/'design-5000-.95.csv').open('w') as f:
            r=subprocess.check_output([d.root/'controls','bayes','5000','.95'])
            for i,k in enumerate(r.split()): print(i,int(k),sep=',',file=f)

if __name__=='__main__' and sys.argv[1:]==['build']:
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(build,methods))

@lru_cache(None)
def table(method,n):
    a=np.loadtxt(d.root/f'control-{method}-{n}',dtype=int)
    assert a.shape==(n+1,len(end) if n==d.N else len(low+high))
    assert (np.diff(a,axis=0)>=0).all() and (np.diff(a,axis=1)>=0).all()
    return a.T

def lookup(method,n,threshold):
    levels=end if n==d.N else low+high
    return table(method,n)[levels.index(float(threshold))]

def optimize(method):
    rates=d.BASE+d.TEST+FRESH+MID
    get=lambda n,t:lookup(method,n,t)
    rows=[]
    origsets=[set(map(float,seq)) for seq in (d.LO,d.HI,d.END)]
    base=np.array([[d.fixed(p,round(p+g,6)) for g in d.GAPS] for p in rates])
    for m in (2000,2500,3000):
        store={}
        for p in rates:
            for label,t,w in d.evaluate(m,p,get,low,high,end):
                store.setdefault(label,[]).append((t,w))
        for label in end:
            t,w=map(np.array,zip(*store[label]))
            delta=w-base[:,:,None,None]
            objective=t[:len(d.BASE),[0,5]].mean(axis=(0,1))
            worst=t[:len(d.BASE)].max(axis=(0,1))
            alpha=w[:len(d.BASE),1].max(axis=0)
            excess=delta[:len(d.BASE),1].max(axis=0)
            power=delta[:len(d.BASE),2:].min(axis=(0,1))
            ok=(alpha<.05)&(excess<=0)&(power>=-1.e-10)
            def passes(n):
                return (w[:n,1].max(axis=0)<.05)&(delta[:n,1].max(axis=0)<=0)&(delta[:n,2:].min(axis=(0,1))>=-1.e-10)
            robust,all_rates=passes(26),passes(51)
            for a,b in zip(*np.where(ok)):
                orig=low[a] in origsets[0] and high[b] in origsets[1] and label in origsets[2]
                rows.append((objective[a,b],worst[a,b],m,low[a],high[b],label,alpha[a,b],excess[a,b],power[a,b],orig,robust[a,b],all_rates[a,b]))
    result=[]
    for label,eligible,size in [('original',[x for x in rows if x[-3]],2112),('expanded',rows,3*len(low)*len(high)*len(end)),("pooled",[x for x in rows if x[-2]],3*len(low)*len(high)*len(end)),("refit",[x for x in rows if x[-1]],3*len(low)*len(high)*len(end))]:
        winner=min(eligible) if eligible else ("",)*12
        result.append((method,label,size,len(eligible),*winner[:-3]))
    print(method,result,flush=True)
    return result

if __name__=='__main__' and sys.argv[1:]==['train']:
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as pool:
        results=list(pool.map(optimize,methods))
    with open(d.root/'control-fit.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('method grid size eligible objective worst_time look low high final alpha excess min_gain'.split())
        for rows in results:w.writerows(rows)
