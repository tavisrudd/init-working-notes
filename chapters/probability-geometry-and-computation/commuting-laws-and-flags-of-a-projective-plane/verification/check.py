#!/usr/bin/env python3
"""Exact checks for the flags of a projective plane (standard library only).
1. q=2,3: M M^T = qI+J; the domination number is 2q (exhaustive over point sets); a star forest with 2(q^2+1)
   edges is written down and checked, so the flag-supported distance is 11/21 and 8/13.
2. q=2,3: overlaps of the commuting laws in witnesses.json, as rationals, against the proved upper bound.
3. q=4: overlap 3/7 of the three disjoint subplanes of order 2, and 4/9 after deleting a flag from each.
4. Prime planes: the grid blocks of the lower bound are disjoint and have the stated incidences (p=1009, sampled blocks).
Replay: python3 check.py"""
import json,os
from fractions import Fraction as Q
from itertools import combinations
from math import ceil,floor,sqrt
DS={2:[0,1,3],3:[0,1,3,9],4:[0,1,4,14,16]}
def plane(q):
    n=q*q+q+1;d=set(DS[q])
    M=[[int((x+y)%n in d) for y in range(n)] for x in range(n)]
    for x in range(n):
        for z in range(n): assert sum(a*b for a,b in zip(M[x],M[z]))==(q+1 if x==z else 1)
    return n,n*(q+1),M
def overlap(n,N,M,lx,ly,a,b):
    tot=sum(a[x]*b[y] for x in range(n) for y in range(n) if lx[x]==ly[y] and lx[x] is not None)
    return sum(min(Q(a[x]*b[y],tot),Q(1,N)) for x in range(n) for y in range(n) if M[x][y] and lx[x]==ly[y] and lx[x] is not None)
W=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'witnesses.json')))
for q in(2,3):
    n,N,M=plane(q)
    L=[sum(M[x][y]<<x for x in range(n)) for y in range(n)];full=(1<<n)-1
    # A dominating set with point part A contains every line missing A; each further line covers at most q+1 points.
    low=10**9
    for A in range(1<<n):
        cov=A;c=A.bit_count()
        for l in L:
            if not l&A: cov|=l;c+=1
        low=min(low,c+-(-(full&~cov).bit_count()//(q+1)))
    assert low==2*q
    # The set in the proof: points of line 0 except x0, lines through x0 except line 0.
    x0=next(x for x in range(n) if M[x][0]);D=[('p',x) for x in range(n) if M[x][0] and x!=x0]+[('l',y) for y in range(1,n) if M[x0][y]]
    edges=[]
    for x in range(n):
        if ('p',x) not in D: edges.append((x,next(y for t,y in D if t=='l' and M[x][y])))
    for y in range(n):
        if ('l',y) not in D: edges.append((next(x for t,x in D if t=='p' and M[x][y]),y))
    assert len(D)==2*q and len(set(edges))==2*(q*q+1)
    px=[x for x,_ in edges];py=[y for _,y in edges]
    assert all(px.count(x)==1 or py.count(y)==1 for x,y in edges)
    w=W[str(q)];o=overlap(n,N,M,w['point_block'],w['line_block'],w['a'],w['b'])
    up=sqrt(q)/(q+1)+1/(q+sqrt(q)+1);assert o<up
    print(f'q={q}: flags-only distance {1-Q(len(edges),N)}; on all pairs {floor((1-up)*10**6)/10**6:.6f} <= distance <= {ceil((1-o)*10**6)/10**6:.6f} (overlap {float(o):.6f})')
n,N,M=plane(4);lab=[x%3 for x in range(n)]
ly=[next(i for i in range(3) if sum(M[x][y] for x in range(n) if x%3==i)==3) for y in range(n)]
assert overlap(n,N,M,lab,ly,[1]*n,[1]*n)==Q(3,7)
l2,m2=lab[:],ly[:]
for i in range(3):
    x,y=next((x,y) for x in range(n) for y in range(n) if lab[x]==ly[y]==i and M[x][y]);l2[x]=None;m2[y]=-1
assert overlap(n,N,M,l2,m2,[1]*n,[1]*n)==Q(4,9)
print('q=4: overlaps 3/7 and 4/9')
p=1009;A=21;assert (A-1)**3<8*p<=A**3 and 2*A*A<=p
I,J=p//A,p//(2*A*A);assert 2*A**6*I*J>=(p*p+p+1)*(p+1)
P=set();T=set();cp=cl=0
for i in range(I):
    for j in range(J):
        S={((i*A+u)%p,(i*A*u+v)%p) for u in range(A) for v in range(2*A*A*j,2*A*A*(j+1))}
        R={(i*A+k,(b-(i*A+k)*i*A)%p) for k in range(A) for b in range(2*A*A*j,2*A*A*j+A*A)}
        P|=S;T|=R;cp+=len(S);cl+=len(R);assert len(S)==2*A**3 and len(R)==A**3
        if i%16==0: assert sum(((i*A+u),(s*(i*A+u)+c)%p) in S for s,c in R for u in range(A))==A**4
assert len(P)==cp and len(T)==cl
print('p=1009: blocks disjoint, incidences as stated')
