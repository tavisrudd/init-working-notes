"""Exact certificate for the second threshold, equal players, n = 3..NMAX.
P_nu(s) = coefficient of x^s in prod_{i<j}(x_i^2 + nu x_i x_j + x_j^2), an integer polynomial in nu.
F_m(nu): F_1=1, D_1=nu^2, F_{m+1}=2F_m+nu D_m, D_{m+1}=nu^2 F_m+(1+2nu)D_m.
For every s (sorted, which suffices by symmetry) and pair i<j with both neighbours attained, put
Q = P(s)^2 - nu^2 P(s+e_i-e_j) P(s-e_i+e_j).
Proved in exact integers: Q is identically 0, or Q > 0 on [a,1] (positive Bernstein coefficients after subdivision), or
Q = nu^2 ((1+nu)^(2(n-2)) - F_{n-1}) =: nu^2 G; and G < 0 at a, G > 0 on [b,1], G' > 0 on [a,b].
So with c_n the unique zero of G in [a,1], min R = nu^2 on [c_n,1] and min R < nu^2 on [a,c_n)."""
import sys, itertools
from fractions import Fraction as F
from math import comb
B=1<<96
def unpack(v):
    r=[]
    while v: r.append(v%B); v//=B
    return r
def mul(p,q):
    r=[0]*(len(p)+len(q)-1) if p and q else []
    for i,x in enumerate(p):
        if x:
            for j,y in enumerate(q): r[i+j]+=x*y
    return r
def add(p,q,k=1):
    r=[0]*max(len(p),len(q))
    for i,x in enumerate(p): r[i]+=x
    for i,x in enumerate(q): r[i]+=k*x
    while r and r[-1]==0: r.pop()
    return r
def ev(p,x):
    r=F(0)
    for c in reversed(p): r=r*x+c
    return r
def bern(p,a,b):
    # coefficients of p(a+(b-a)t) in the Bernstein basis
    n=len(p)-1; q=[F(0)]*(n+1); w=b-a
    c=[F(z) for z in p]
    for i in range(n):            # Taylor shift by a
        for j in range(n-1,i-1,-1): c[j]+=a*c[j+1]
    c=[c[k]*w**k for k in range(n+1)]
    return [sum(F(comb(k,i),comb(n,i))*c[i] for i in range(k+1)) for k in range(n+1)]
def positive(p,a,b,depth=0):
    h=bern(p,a,b)
    if min(h)>0: return True
    if h[0]<=0 or h[-1]<=0 or depth>12: return False
    m=(a+b)/2
    return positive(p,a,m,depth+1) and positive(p,m,b,depth+1)
def table(n):
    t={(0,)*n:1}
    for i,j in itertools.combinations(range(n),2):
        N={}
        for s,c in t.items():
            for x,q in ((2,1),(1,B),(0,1)):
                u=list(s);u[i]+=x;u[j]+=2-x;u=tuple(u);N[u]=N.get(u,0)+c*q
        t=N
    return t
A={3:(F(445,1000),F(4451,10000)),4:(F(4528,10000),F(453,1000)),5:(F(4608,10000),F(461,1000)),6:(F(4687,10000),F(4688,10000))}
for n in range(3,int(sys.argv[1])+1):
    a,b=A[n]; t=table(n)
    f,d=[1],[0,0,1]
    for _ in range(n-2): f,d=add([2*z for z in f],[0]+d),add([0,0]+f,add(d,[0]+[2*z for z in d]))
    pw=[1]
    for _ in range(2*(n-2)): pw=mul(pw,[1,1])
    G=add(pw,f,-1)
    Qs=set(); zero=0; tests=0
    for s,c in t.items():
        if any(s[k]<s[k+1] for k in range(n-1)): continue
        for i,j in itertools.combinations(range(n),2):
            u=list(s);u[i]+=1;u[j]-=1;v=list(s);v[i]-=1;v[j]+=1
            p=t.get(tuple(u));q=t.get(tuple(v))
            if p and q:
                tests+=1
                Q=add(mul(unpack(c),unpack(c)),[0,0]+mul(unpack(p),unpack(q)),-1)
                if Q: Qs.add(tuple(Q))
                else: zero+=1
    ext=tuple([0,0]+G)
    assert ext in Qs
    fails=[Q for Q in Qs if Q!=ext and not positive(list(Q)[next(k for k,z in enumerate(Q) if z):],a,F(1))]
    dG=[k*z for k,z in enumerate(G)][1:]
    print('n',n,'tests',tests,'identically zero',zero,'distinct Q',len(Qs),'not certified',len(fails),
          '| G(a)<0',ev(G,a)<0,'G>0 on [b,1]',positive(G,b,F(1)),"G'>0 on [a,b]",positive(dG,a,b),'a',a,'b',b,'G',G)
