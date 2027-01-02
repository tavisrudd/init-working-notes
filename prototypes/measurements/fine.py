"""Local matched refinement at the winning look size. Run after control-run."""
import csv,subprocess
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import ndtri
from controls import d,rates,MID
from direct import replay
from cutoff_check import verify
low=[x/1000 for x in range(450,491)]
high=[x/4000 for x in range(3892,3925)]
end=[x/4000 for x in range(3848,3869)]
screen=d.BASE+sorted(set(rates+MID)-set(d.BASE))
m=3000

def fit(name):
    tables={}
    for n,levels in [(m,low+high),(d.N,end)]:
        path=d.root/f'fine-{name}-{n}'
        with path.open('w') as f:
            subprocess.run([d.root/'controls',name,str(n),*map(str,levels if name=='bayes' else ndtri(levels))],stdout=f,check=True)
        tables[n]=dict(zip(levels,np.loadtxt(path,dtype=int).T,strict=True))
    get=lambda n,k:tables[n][k]
    ok={k:np.ones((len(low),len(high)),bool) for k in end}
    objective=np.zeros_like(ok[end[0]],float)
    for p in screen:
        fixed=np.array([d.fixed(p,round(p+g,6)) for g in d.GAPS])
        for k,t,w in d.evaluate(m,p,get,low,high,end):
            if k==end[0] and p in d.BASE:objective+=t[[0,5]].mean(axis=0)/len(d.BASE)
            ok[k]&=(w[1]<.05)&(w[1]<=fixed[1])&((w[2:]-fixed[2:,None,None]).min(axis=0)>=-1.e-10)
    valid=[(objective[a,b],low[a],high[b],k) for k in end for a,b in zip(*np.where(ok[k]))]
    score,L,H,Z=min(valid)
    print(name,len(valid),score,L,H,Z,flush=True)
    l,h,z=get(m,L),get(m,H),get(d.N,Z)
    if name=='bayes':
        for n,cut,t in [(m,l,L),(m,h,H),(d.N,z,Z)]:verify(n,cut,t)
    rows=[]
    for group,points in [('screen',screen),('extra',[(x+.37)/100 for x in range(2,50)])]:
        for p in points:
            for g in d.GAPS:
                q=round(p+g,6)
                win,time=replay(p,q,m,l,h,z)
                a,b=d.pmf(m,p),d.tail(d.pmf(m,q))
                margin=win-d.fixed(p,q)
                if group=='screen':
                    assert g==0 or (g==.01 and margin<=0 and win<.05) or (g>.01 and margin>=-1e-10)
                rows.append([name,L,H,Z,group,round(p,6),g,win,margin,time,1-a@b[l],a@b[h]])
    assert abs(np.mean([r[9] for r in rows if r[5] in d.BASE and r[6] in [0,.03]])-score)<1e-7
    return rows

if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        results=list(pool.map(fit,['lr','bayes']))
    with open(d.root/'fine.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('name low high final group base gap win change traffic futile launch_early'.split())
        for rows in results:w.writerows(rows)
