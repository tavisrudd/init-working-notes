"""A second route to the root lists of the restricted arrangements for E6, E7, E8 and F4, compared with flats_weyl.txt.

Every flat is conjugate to X_J = {alpha_j = 0 for j in J}, J a set of simple roots. In the coordinates dual to the simple roots the
hyperplanes of the restriction to X_J are the positive roots with the J-coordinates deleted. For a prime p > 5, which is good for all four root
systems, the characteristic polynomial at p is the number of points of F_p^k on no hyperplane. count_points.c counts them by backtracking.
The polynomial is monic of degree k, has the root 1, and its second coefficient is minus the number of hyperplanes, so k-2 values
determine it. Every proper subset J is counted. The integer roots are then divided out completely. This uses neither the affine Dynkin diagram nor flats_weyl.py.
Usage: python3 check_counts.py (needs a C compiler named cc)."""
import subprocess,tempfile
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
def cartan(W):
    n=int(W[1:]);C=[[2*(i==j) for j in range(n)] for i in range(n)]
    def e(i,j,a=-1,b=-1): C[i][j]=a;C[j][i]=b
    if W[0]=='E':
        for i,j in [(0,2),(2,3),(1,3)]+[(k,k+1) for k in range(3,n-1)]: e(i,j)
    else: e(0,1);e(1,2,-2,-1);e(2,3)
    return C
def roots(C):
    n=len(C);R={tuple(int(i==j) for j in range(n)) for i in range(n)};t=list(R)
    while t:
        r=t.pop()
        for j in range(n):
            s=list(r);s[j]-=sum(r[i]*C[i][j] for i in range(n));s=tuple(s)
            if min(s)>=0 and s not in R:R.add(s);t.append(s)
    return sorted(R)
def interp(pts):
    n=len(pts);co=[F(0)]*n
    for i,(x,y) in enumerate(pts):
        q=[F(y)]
        for j,(z,_) in enumerate(pts):
            if j!=i:
                q=[(q[k-1] if k else 0)-(z*q[k] if k<len(q) else 0) for k in range(len(q)+1)];q=[c/(x-z) for c in q]
        co=[a+b for a,b in zip(co,q)]
    return co
PR=[7,11,13,17,19,23,29,31]
tmp=tempfile.TemporaryDirectory();binr=str(Path(tmp.name)/'count_points')
subprocess.run(['cc','-O3','-o',binr,'count_points.c'],check=True)
table={};cur=None
for l in open('flats_weyl.txt'):
    if l.startswith('## '):cur=l.split()[1];table[cur]=Counter()
    elif '|' in l:
        p=l.split('|');table[cur][(int(p[1]),tuple(sorted(eval(p[4]))))]+=1
for W in ('F4','E6','E7','E8'):
    n=int(W[1:]);R=roots(cartan(W));seen={}
    for r in range(n):
        for J in combinations(range(n),r):
            K=[i for i in range(n) if i not in J]
            H=set();inJ=0
            for a in R:
                v=tuple(a[i] for i in K)
                if not any(v):inJ+=1;continue
                H.add(v)
            # proportional vectors describe one hyperplane
            from math import gcd
            from functools import reduce
            H={tuple(x//reduce(gcd,v) for x in v) for v in H}
            seen[(n-r,inJ,len(H),J)]=H
    got=set();cnt=0
    for (k,inJ,m,_),H in sorted(seen.items(),reverse=True):
        use=PR[:max(1,k-1)] if k<n else [p for p in PR][:max(1,k-2)]
        if k==1:got.add((1,(1,)));continue
        ip=''.join(f'{len(v)} '+' '.join(map(str,v))+'\n' for v in sorted(H))
        vals=[int(x) for x in subprocess.run([binr,str(k),str(len(H))]+[str(p) for p in use],input=ip,text=True,capture_output=True,check=True).stdout.split()]
        # q(t)=(chi(t)/(t-1) - t^(k-1) + (m-1) t^(k-2)) has degree <= k-3
        pts=[(p,F(v,p-1)-p**(k-1)+(m-1)*p**(k-2)) for p,v in zip(use,vals)]
        need=max(k-2,0)
        q=interp(pts[:need]) if need else []
        for p,y in pts[need:]: assert sum(c*p**i for i,c in enumerate(q))==y
        P=q+[F(0)]*(k-len(q)); P[k-1]+=1; P[k-2]-=m-1
        rt=[1]
        for b in range(1,60):
            while len(P)>1 and sum(c*b**i for i,c in enumerate(P))==0:
                rt.append(b);z=[];a=F(0)
                for c in P[::-1]:a=a*b+c;z.append(a)
                P=z[:-1][::-1]
        assert len(rt)==k and sum(rt)==m,(W,k,m,rt)
        got.add((k,tuple(sorted(rt))));cnt+=1
    A={x for x in table[W] if x[0]>0}
    print(W,'subsets J with dim X >= 2 counted:',cnt,'distinct pairs (dim X, roots), dim X >= 1:',len(got),'equal to flats_weyl.txt:',got==A,flush=True)
    if got!=A:raise SystemExit('the two routes differ')
