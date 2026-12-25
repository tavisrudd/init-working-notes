"""Certified lower bounds for Lambda(n,k), the combinatorial bound of the chapter, hence for the share c(n,k) kept by k boxes.
Make a certificate:  uv run --with numpy --with scipy python3 share_cert.py make N K P/Q FILE   (branch and bound; HiGHS duals, made rational)
For long runs add PART PARTS (treats every PARTS-th orientation), then: share_cert.py merge FILE PARTFILE...
Check it:            python3 -B share_cert.py check FILE    (exact arithmetic, standard library only, no search)

Statement checked: for every orientation of the edges of K_N and all v_e >= 0 with sum 1 some partition pi into K boxes has
  K(pi) = sum over pairs of boxes A,B with all edges between them directed the same way of min(v_e : e between A and B) >= P/Q.
Every orientation (all 2^(N choose 2) are visited) is isomorphic to a listed one. For a listed one the leaves of a tree cover all v:
an inner node takes one pair of boxes c and branches on the edge a in c whose v is smallest. At a leaf there are integers lambda, mu, nu >= 0,
q = sum lambda, with, for each edge e,
  cap_{e} + sum_c mu_c [a_c = e] + sum_(c,b) nu_cb ([a_c = e] - [b = e]) >= q P/Q   and   0 <= mu_c <= cap_c.
Here cap_c is the sum of lambda_pi over the partitions pi that contain the two boxes of c, after some amounts rho >= 0 are moved from c to
a larger c' (allowed since min over c >= min over c'; if c={e}, rho is
taken from the total for e), all cap_c staying >= 0. So max K >= sum lambda K / q >= P/Q.
The check also tests that all multipliers and indices are nonnegative integers and that only pairs of boxes with two or more edges are
branched on. It works by assertions and refuses to run with python -O."""
import sys, json, lzma, math
from fractions import Fraction as Q
from itertools import combinations, permutations
if not __debug__: sys.exit('assertions are switched off')
cnt=0
def setup(n):
    E=list(combinations(range(n),2)); return E,{e:i for i,e in enumerate(E)}
def classes(n):
    E,idx=setup(n); m=len(E); seen=bytearray(1<<m); reps=[]
    ps=[]
    for p in permutations(range(n)):
        ps.append([(idx[min(p[a],p[b]),max(p[a],p[b])],int(p[a]>p[b])) for a,b in E])
    for c in range(1<<m):
        if not seen[c]:
            reps.append(c); o=[c>>i&1 for i in range(m)]
            for q in ps: seen[sum((o[i]^f)<<t for i,(t,f) in enumerate(q))]=1
    assert all(seen); return reps

def partitions(n,k):
    def rec(i,c,m):
        if i==n:
            if m==k: yield tuple(c)
            return
        for x in range(min(m+1,k)): yield from rec(i+1,c+[x],max(m,x+1))
    return list(rec(0,[],0))
def terms(n,k,o,E):
    """targets: tuples of edges between two boxes, all directed the same way; per partition the indices of its targets"""
    T={}; per=[]
    for p in partitions(n,k):
        d={}
        for i,(a,b) in enumerate(E):
            x,y=p[a],p[b]
            if x!=y: d.setdefault((min(x,y),max(x,y)),[]).append((i,int(x<y)^o[i]))
        per.append([T.setdefault(tuple(i for i,_ in l),len(T)) for l in d.values() if len({f for _,f in l})==1])
    return list(T),per
def coeff(m,T,per,lam,mu,nu,dec,rho=()):
    v=[0]*m; cap=[0]*len(T)
    for l,p in zip(lam,per):
        if l:
            for c in p: cap[c]+=l
    for c,c2,x in rho:
        cap[c2]+=x
        if len(T[c])==1: v[T[c][0]]-=x
        else: cap[c]-=x
    for c,t in enumerate(T):
        if len(t)==1: v[t[0]]+=cap[c]
    for c,x in mu: v[dec[c]]+=x
    for c,b,x in nu: v[dec[c]]+=x; v[b]-=x
    return v,cap
def check(fn):
    g=lzma.open(fn,'rt'); d=json.loads(next(g)); n,k=d['n'],d['k']; B=Q(d['bound']); E,idx=setup(n); m=len(E)
    reps=classes(n); leaves=0; done=[]
    for line in g:
        r,tree=json.loads(line); done.append(r)
        T,per=terms(n,k,[r>>i&1 for i in range(m)],E); st=[(tree,{})]
        while st:
            t,dec=st.pop()
            if 'c' in t:
                c=t['c']; assert type(c) is int and 0<=c<len(T) and len(T[c])>1 and c not in dec and len(t['s'])==len(T[c])
                st+=[(u,{**dec,c:a}) for a,u in zip(T[c],t['s'])]; continue
            assert all(type(x) is int and x>=0 for key in ('lam','mu','nu','rho') for q in t[key] for x in q)
            leaves+=1; lam=[0]*len(per)
            for p,x in t['lam']: assert x>0 and lam[p]==0; lam[p]=x
            N=sum(lam); assert N>0 and len({c for c,_ in t['mu']})==len(t['mu'])
            v,cap=coeff(m,T,per,lam,t['mu'],t['nu'],dec,t['rho'])
            assert min(cap)>=0 and all(x>=0 and set(T[c])<=set(T[c2]) for c,c2,x in t['rho'])
            assert all(0<=x<=cap[c] and c in dec for c,x in t['mu']) and all(x>=0 and b in T[c] for c,b,x in t['nu'])
            assert all(x>=B*N for x in v)
    assert done==reps
    print(f"OK n={n} k={k}: {len(reps)} orientations up to isomorphism, {leaves} leaves, some partition always has K >= {B}")
def write(fn,head,trees):
    with lzma.open(fn,'wt',preset=9) as g:
        for x in [head]+trees: g.write(json.dumps(x,separators=(',',':'))+'\n')
def make(n,k,B,fn,part=0,parts=1):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    E,idx=setup(n); m=len(E); trees=[]; tot=0
    for r in classes(n)[part::parts]:
        T,per=terms(n,k,[r>>i&1 for i in range(m)],E); nt=len(T); big=[c for c in range(nt) if len(T[c])>1]
        sub=[(c,d) for d in big for c in range(nt) if len(T[c])<len(T[d]) and set(T[c])<set(T[d])]
        def lp(dec):
            I=[];J=[];V=[]; row=0
            def put(j,x): I.append(row);J.append(j);V.append(x)
            for p in per:
                for c in p: put(T[c][0] if len(T[c])==1 else m+c,1.0)
                put(m+nt,-1.0); row+=1
            ks=list(dec); nus=[]
            for c in ks: put(dec[c],1.0); put(m+c,-1.0); row+=1
            for c in ks:
                for b in T[c]:
                    if b!=dec[c]: put(dec[c],1.0); put(b,-1.0); nus.append((c,b)); row+=1
            for c,d in sub: put(m+d,1.0); put(T[c][0] if len(T[c])==1 else m+c,-1.0); row+=1
            obj=np.zeros(m+nt+1); obj[-1]=1
            R=linprog(obj,A_ub=coo_matrix((V,(I,J)),shape=(row,m+nt+1)).tocsr(),b_ub=np.zeros(row),A_eq=[[1.0]*m+[0.0]*(nt+1)],b_eq=[1],bounds=(0,None),method='highs')
            return R.fun,R.x,-R.ineqlin.marginals,ks,nus
        def leaf(y,ks,nus,dec):
            Y=np.arange(1,40001)[:,None]*y[y>1e-9][None,:]; good=1+np.flatnonzero(abs(Y-np.round(Y)).max(axis=1)<1e-5)[:3]
            for den in [int(d) for d in good]+list(range(1,61))+[10**3,10**4,10**6]:
                f=lambda x:max(0,round(x*den))
                lam=[f(x) for x in y[:len(per)]]; s=sum(lam)
                if s==0: continue
                mu=[[c,f(x)] for c,x in zip(ks,y[len(per):])]; h=len(per)+len(ks); nu=[[c,b,f(x)] for (c,b),x in zip(nus,y[h:])]
                cap=coeff(m,T,per,lam,[],[],dec)[1]; rho=[]; pend=[[c,d,f(x)] for (c,d),x in zip(sub,y[h+len(nus):]) if f(x)]
                for c,d,x in sorted(pend,key=lambda t:len(T[t[0]])):
                    if len(T[c])>1: x=min(x,cap[c]); cap[c]-=x
                    if x: rho.append([c,d,x]); cap[d]+=x
                mu=[[c,min(x,cap[c])] for c,x in mu if min(x,cap[c])]; nu=[q for q in nu if q[2]]
                if all(x>=B*s for x in coeff(m,T,per,lam,mu,nu,dec,rho)[0]): return dict(rho=rho,lam=[[p,x] for p,x in enumerate(lam) if x],mu=mu,nu=nu)
        def node(dec):
            global cnt
            cnt+=1; f,x,y,ks,nus=lp(dec)
            if f>=float(B)-1e-9:
                l=leaf(y,ks,nus,dec)
                if l: return l
            und=[c for c in big if c not in dec]
            if not und: sys.exit(f'bound fails: orientation {r}, value {f}, v={x[:m]}')
            cap=coeff(m,T,per,list(y[:len(per)]),[],[],dec)[1]; c=max(und,key=lambda c:(.02+cap[c])*(min(x[a] for a in T[c])-x[m+c]))
            return dict(c=c,s=[node({**dec,c:a}) for a in T[c]])
        trees.append([r,node({})]); print(r,cnt,flush=True)
    write(fn,dict(n=n,k=k,bound=str(B)),trees)
if sys.argv[1]=='check':
    for f in sys.argv[2:]: check(f)
elif sys.argv[1]=='merge':
    ds=[[json.loads(l) for l in lzma.open(f,'rt')] for f in sys.argv[3:]]
    write(sys.argv[2],ds[0][0],sorted((t for d in ds for t in d[1:]),key=lambda t:t[0]))
else: make(int(sys.argv[2]),int(sys.argv[3]),Q(sys.argv[4]),sys.argv[5],*map(int,sys.argv[6:]))
