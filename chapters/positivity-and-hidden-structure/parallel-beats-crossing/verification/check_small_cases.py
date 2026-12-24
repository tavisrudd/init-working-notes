"""uv run --no-project --with numpy==2.5.5 python check_small_cases.py   The smallest cases of the theorem on inner vertices, by another route.
Triangulations of the 4-gon and of the triangle come from edge flips, not from vertex insertion, and the FULL polynomial (all exponents
0, 1, 2 of every odds) is expanded, so no reduction of loops, parallel, series, pendant vertices or identified terminals is used.  q is kept as
a polynomial variable.  N is Z^2 R, M and M' are the two minors, M3 the form for three terminals.  Also counts the flip orbits for m <= 4."""
import numpy as np
from itertools import permutations
def flips(T):
    ed={}
    for t in T:
        for x in t: ed.setdefault(frozenset(t-{x}),[]).append(x)
    for e,o in ed.items():
        if len(o)==2 and frozenset(o) not in ed:
            a,b=e; yield (T-{e|{o[0]},e|{o[1]}})|{frozenset((a,*o)),frozenset((b,*o))}
def can(T,nt,m):
    return min(tuple(sorted(tuple(sorted(x if x<nt else p[x-nt] for x in t)) for t in T)) for p in permutations(range(nt,nt+m)))
def tri(nt,m):
    f=lambda *x:frozenset(x)
    T={f(0,1,2)}|({f(0,2,3)} if nt==4 else set())
    for v in range(nt,nt+m):               # one starting point: stack every new vertex in a face at 0,1
        t=next(t for t in T if {0,1}<=t); T=(T-{t})|{(t-{x})|{v} for x in t}
    s0=can(frozenset(T),nt,m); seen={s0}; todo=[s0]
    while todo:
        c=frozenset(map(frozenset,todo.pop()))
        for g in flips(c):
            k=can(g,nt,m)
            if k not in seen: seen.add(k); todo.append(k)
    return sorted(seen)
cnt={nt:[len(tri(nt,m)) for m in range(5)] for nt in (4,3)}
print('triangulations with labelled terminals',cnt); assert cnt=={4:[2,5,20,100,570],3:[1,1,3,13,68]}
def full(T,nt,m):
    E=sorted({tuple(sorted(set(t)-{x})) for t in T for x in t}); n=nt+m; ne=len(E); F=1<<ne
    lab=np.zeros((F,n),int); k=np.zeros(F,int); e3=np.zeros(F,int)
    for s in range(F):
        p=list(range(n))
        for i,(a,b) in enumerate(E):
            if s>>i&1:
                x,y=p[a],p[b]; p=[min(x,y) if z in(x,y) else z for z in p]; e3[s]+=3**i
        lab[s]=p; k[s]=len(set(p))
    J=lambda a,b:(lab[:,a]==lab[:,b]).astype(int)
    one=np.ones(F,int)
    if nt==4:
        ev=((J(0,1)&J(2,3))|(J(0,3)&J(1,2))|(J(0,2)&J(1,3))); A=J(0,1)*J(2,3)*(1-J(1,2)); B=J(0,3)*J(1,2)*(1-J(0,1))
        forms={'N':[(1,ev,one),(-1,J(0,1),J(2,3)),(-1,J(0,3),J(1,2)),(1,J(0,2),J(1,3))],'AB':[(1,A,B)],
               'M':[(1,J(0,1),J(2,3)),(-1,J(0,2),J(1,3))],"M'":[(1,J(0,3),J(1,2)),(-1,J(0,2),J(1,3))]}
    else: forms={'M3':[(1,J(1,2),one),(-1,J(0,1),J(0,2))]}
    D=2*n+1; res={}
    for nm,fs in forms.items():
        C=np.zeros(3**ne*D,dtype=np.int64)
        for c,f,g in fs:
            G=np.flatnonzero(g)
            for s in np.flatnonzero(f): np.add.at(C,(e3[s]+e3[G])*D+k[s]+k[G],c*f[s]*g[G])
        res[nm]=C.reshape(-1,D)
    if nt==4:
        N=res['N']; Q=np.zeros_like(N); c=0
        for i in range(D-1,0,-1): c=N[:,i]+2*c; Q[:,i-1]=c
        assert (N[:,0]+2*c==0).all(); res['N']=Q; res['N-AB']=Q-res.pop('AB')
    return res,E
for nt in (4,3):
    for m in range(2 if nt==4 else 3):
        neg=0; nz={}
        for T in tri(nt,m):
            r,E=full(T,nt,m)
            for f,C in r.items(): assert C.min()>=0,(T,f); nz[f]=nz.get(f,0)+int((C!=0).any(1).sum())
            if nt==4 and m==0:
                i=[E.index(e) for e in((0,1),(1,2),(2,3),(0,3))]; d=({0,1,2,3,4}-set(i)).pop(); x=sum(3**y for y in i)
                nzr=np.flatnonzero(r['N'].any(1)); assert set(nzr)=={x,x+3**d} and all(list(r['N'][y])==[0,0,0,0,1]+[0]*4 for y in nzr)
        print('terminals',nt,'inner',m,'no negative coefficient; non-zero t-monomials',nz)
