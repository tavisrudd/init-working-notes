"""Restricted arrangements A^X for H3 and H4, exact over Z[phi].  Roots a+b*phi stored as pairs (a,b).
For dim X <= 2 the polynomial is (t-1)(t-(#lines-1)); for the 3-dimensional X of H4 it is computed from the flats.
Orbits are separated by the type of W_X.  Final checks: sum_X chi(A^X,t) = t^n over all flats X.  Output as in flats_weyl.py,
with the number of flats of each type in place of the index."""
from itertools import combinations
from collections import defaultdict
def mul(x,y): return (x[0]*y[0]+x[1]*y[1], x[0]*y[1]+x[1]*y[0]+x[1]*y[1])
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def neg(x): return (-x[0],-x[1])
Z=(0,0)
def pos(x):  # sign of a+b*phi, phi=(1+r5)/2 : 2a+b + b r5
    u,v=2*x[0]+x[1],x[1]
    if u>=0 and v>=0: return (u,v)!=(0,0)
    if u<=0 and v<=0: return False
    return u*u>5*v*v if u>0 else 5*v*v>u*u
def run(n):
    C=[[Z]*n for _ in range(n)]
    for i in range(n): C[i][i]=(2,0)
    for i in range(n-1): C[i][i+1]=C[i+1][i]=(-1,0)
    C[0][1]=C[1][0]=(0,-1)
    R={tuple((int(i==j),0) for j in range(n)) for i in range(n)}; todo=list(R)
    while todo:
        r=todo.pop()
        for j in range(n):
            c=Z
            for i in range(n): c=add(c,mul(r[i],C[i][j]))
            s=list(r); s[j]=add(s[j],neg(c)); s=tuple(s)
            if all(x==Z or pos(x) for x in s) and s not in R: R.add(s); todo.append(s)
    R=sorted(R); N=len(R)
    # exact elimination over Q(phi), fraction free
    def span(rows):
        piv=[]
        for r in rows:
            r=red(r,piv)
            p=next((k for k,x in enumerate(r) if x!=Z),None)
            if p is not None: piv.append((p,r))
        return piv
    def red(r,piv):
        for p,b in piv:
            if r[p]!=Z: f,g=r[p],b[p]; r=tuple(add(mul(g,x),neg(mul(f,y))) for x,y in zip(r,b))
        return r
    def closure(idx):
        pv=span([R[i] for i in idx]); return frozenset(i for i in range(N) if all(x==Z for x in red(R[i],pv)))
    levels=[{frozenset()}]
    for k in range(n):
        L=set()
        for X in levels[-1]:
            seen=set(X); base=[]
            for i in sorted(X):
                if len(span([R[j] for j in base+[i]]))>len(base): base.append(i)
            for i in range(N):
                if i in seen: continue
                Y=closure(base+[i]); seen|=Y; L.add(Y)
        levels.append(L)
    # Y = set of roots vanishing; dim = n-k.  chi(A^X) = t^dim X - sum_{Y>X} chi(A^Y), computed upwards
    chi={}
    for k in range(n,-1,-1):
        for X in levels[k]:
            p=[0]*(n+1); p[n-k]=1
            for m in range(k+1,n+1):
                for Y in levels[m]:
                    if X<Y:
                        for i,c in enumerate(chi[Y]): p[i]-=c
            chi[X]=p
    tot=[sum(c[i] for c in chi.values()) for i in range(n+1)]; assert tot==[0]*n+[1]
    name={(0,0):'1',(1,1):'A1',(2,2):'A1 A1',(2,3):'A2',(2,5):'I2(5)',(3,6):'A3',(3,4):'A1 A2',(3,3):'A1 A1 A1',(3,7):'A1 I2(5)' if False else '?7',(3,15):'H3'}
    name[(3,6)]='A3 or A1 I2(5)'; name[(n,N)]=f'H{n}'
    out=defaultdict(list)
    for k in range(n+1):
        for X in levels[k]:
            irr=0
            rt=[];q=chi[X][:n-k+1]
            for b in range(60):
                while len(q)>1 and sum(c*b**i for i,c in enumerate(q))==0:
                    rt.append(b);a=0;z=[]
                    for c in q[::-1]: a=a*b+c;z.append(a)
                    q=z[:-1][::-1]
            assert len(rt)==n-k
            out[(n-k,len(X),tuple(rt))].append(X)
    print(f'## H{n} flats',sum(map(len,levels)),'identity ok')
    for (d,m,rt),L in sorted(out.items(),reverse=True): print(name.get((n-d,m)),'|',d,'|',sum(rt),'|',len(L),'|',list(rt))
run(3); run(4)
