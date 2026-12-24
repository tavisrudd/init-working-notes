"""Exact check of the face formula in the proof of the slope theorem, n = 3, on the hexagon with chord 03 (three possible bounded faces).
python3 check_face_sum.py
Left: 2 d/dq [Z^3 (E_6 - Pf)] at q = 2 by expansion in q.  Right: Z^2 sum over faces phi of c_phi times the nested expression,
with c_phi and the primed expectations summed directly over the edge sets that have the face phi.  Also checks beta_n for n <= 4
against its definition on all noncrossing partitions."""
from fractions import Fraction as F
from itertools import combinations
def matchings(S):
    if not S: yield 1,(); return
    for i in range(1,len(S)):
        for s,m in matchings(S[1:i]+S[i+1:]): yield (-1)**(i-1)*s,((S[0],S[i]),)+m
E=[(i,(i+1)%6) for i in range(6)]+[(0,3)]
t=[F(1,2),F(3),F(1),F(2,3),F(5),F(1,4),F(7,5)]
upper={0,1,2,6}; lower={3,4,5,6}; hexa={0,1,2,3,4,5}
states=[]
for mask in range(1<<7):
    A={e for e in range(7) if mask>>e&1}; p=list(range(6))
    for e in A:
        a,b=p[E[e][0]],p[E[e][1]]; p=[a if x==b else x for x in p]
    w=F(1)
    for e in A: w*=t[e]
    faces=[n for n,c in(('U',upper<=A),('L',lower<=A),('H',hexa<=A and 6 not in A)) if c]
    states.append((p,len(set(p)),w,faces))
ev=lambda p,S:all(sum(p[s]==l for s in S)%2==0 for l in set(p))
def zq(S,face=None):
    """value and q-derivative at q=2"""
    v=d=F(0)
    for p,k,w,f in states:
        if (face is None or face in f) and ev(p,S): v+=w*2**k; d+=w*k*2**(k-1)
    return v,d
full=tuple(range(6)); Z,dZ=zq(()); Es,dE=zq(full)
P={c:zq(c) for c in combinations(range(6),2)}
D=dE*Z**2+Es*2*Z*dZ
for s,m in matchings(full):
    a,b,c=(P[x] for x in m); D-=s*(a[1]*b[0]*c[0]+a[0]*b[1]*c[0]+a[0]*b[0]*c[1])
rhs=F(0)
for f in 'ULH':
    c=zq((),f)[0]; x=zq(full,f)[0]+2*c*Es/Z
    for i,j in P: x-=(-1)**(j-i-1)*zq((i,j),f)[0]*zq(tuple(k for k in full if k not in(i,j)))[0]/Z
    print('face',f,'term',x); assert x>=0; rhs+=x*Z**2
print('identity',2*D==rhs,'value positive',D>0); assert 2*D==rhs
def parts(s):
    if not s: yield []; return
    for p in parts(s[1:]):
        yield [[s[0]]]+p
        for i in range(len(p)): yield p[:i]+[[s[0]]+p[i]]+p[i+1:]
def nc(p):
    for A,B in combinations(p,2):
        for a,c in combinations(A,2):
            if len({a<x<c for x in B})>1: return False
    return True
for n in range(1,5):
    cnt=0
    for p in parts(list(range(1,2*n+1))):
        if not nc(p): continue
        cnt+=1; fu=lambda U:all(len(set(b)&U)%2==0 for b in p); full=set(range(1,2*n+1)); odd=sum(len(b)%2 for b in p)
        b=1+(n-1)*fu(full)-sum((-1)**(j-i-1)*fu(full-{i,j}) for i,j in combinations(range(1,2*n+1),2))
        assert (b==0 if odd==0 else b in(0,2) if odd==2 else b==1),(p,b)
    print('beta n',n,'noncrossing partitions',cnt,'ok')
