"""Exact inertia of q^d on balls of one apartment of the SL_3 building (Z^3 modulo (1,1,1), d = max - min), q = 2,
by rational LDL with a diagonal pivot or a 2x2 pivot.  Illustrates that both counts grow; the proof does not use it.
Replay: python3 check_apartment.py     Last line: ALL OK
"""
from fractions import Fraction as F
def inertia(A):
    A=[r[:] for r in A]; p=m=0
    while A:
        n=len(A); i=next((i for i in range(n) if A[i][i]),None)
        if i is None:
            t=next(((i,j) for i in range(n) for j in range(i) if A[i][j]),None)
            if t is None: break
            i,j=t                      # add row/column j to i: diagonal becomes 2A[i][j]
            A[i]=[x+y for x,y in zip(A[i],A[j])]
            for r in A: r[i]+=r[j]
        d=A[i][i]; p+=d>0; m+=d<0; c=A[i]
        A=[[A[a][b]-A[a][i]*c[b]/d for b in range(n) if b!=i] for a in range(n) if a!=i]
    return p,m
prev=(0,0); ok=True
for R in range(5):
    P=[(x,y) for x in range(-R,R+1) for y in range(-R,R+1) if max(x,y,0)-min(x,y,0)<=R]
    A=[[F(2)**(max(a-c,b-d,0)-min(a-c,b-d,0)) for c,d in P] for a,b in P]
    s=inertia(A); print('radius',R,'points',len(P),'positive',s[0],'negative',s[1]); ok&=(R==0 or (s[0]>prev[0] and s[1]>prev[1])); prev=s
print('ALL OK' if ok else 'FAIL')
