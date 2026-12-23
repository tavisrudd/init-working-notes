"""Exact integer checks of the numbers quoted in the TeX under \\evidence{exact-walk-counts}.
(1) Simple random walk on Z^n: power sums of the 1,2,3-step counts, orders 3,4,5 and infinity,
    and the least n at which concavity fails.  (2) Affine groups over Z/q: least prime q at which
    the law (U_bK+U_Kb)/2 violates concavity at order infinity and at order 2, among odd primes.
(3) S_3: f uniform on {1,c}, p uniform on {rho,c rho}: supports 2,2,4, all laws uniform.
Expected last line: all assertions passed."""
from collections import Counter
from itertools import permutations
def powers(p,mul,k=3):
    P=[p]
    for _ in range(k-1):
        r=Counter()
        for x,c in P[-1].items():
            for y,d in p.items(): r[mul(x,y)]+=c*d
        P.append(r)
    return P
add=lambda x,y:tuple(a+b for a,b in zip(x,y))
def walk(n): return powers(Counter({tuple(s*(i==k) for k in range(n)):1 for i in range(n) for s in(1,-1)}),add)
S=lambda P,a:[sum(c**a for c in r.values()) for r in P]
fails=lambda s:s[0]*s[2]<s[1]**2
W={n:walk(n) for n in range(1,9)}
assert [max(r.values()) for r in W[1]]==[1,2,3]
for a,n0 in((5,1),(4,3),(3,8)):
    n=next(n for n in W if fails(S(W[n],a)));print('order',a,'least n',n,S(W[n],a));assert n==n0
def affine(q):
    mul=lambda g,h:((g[0]*h[0])%q,(g[0]*h[1]+g[1])%q)
    p=Counter()
    for u in range(1,q): p[mul((1,1),(u,0))]+=1;p[mul((u,0),(1,1))]+=1
    return powers(p,mul)
first={}
for q in(3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
    P=affine(q);m=[max(r.values()) for r in P]
    if 'inf' not in first and m[0]*m[2]<m[1]**2: first['inf']=(q,m)
    if 2 not in first and fails(S(P,2)): first[2]=(q,S(P,2))
print(first);assert first['inf'][0]==11 and first[2][0]==97
mul=lambda g,h:tuple(g[i] for i in h)
one,c,rho=(0,1,2),(1,0,2),(1,2,0)
f=Counter([one,c]);p=Counter([rho,mul(c,rho)])
conv=lambda f,p:(lambda r:[r.update({mul(x,y):a*b}) for x,a in f.items() for y,b in p.items()] and r)(Counter())
r=conv(f,p);z=conv(r,p);assert sorted(f.values())==[1,1] and sorted(r.values())==[2,2] and sorted(z.values())==[2]*4
print('S_3 supports',len(f),len(r),len(z));print('all assertions passed')
