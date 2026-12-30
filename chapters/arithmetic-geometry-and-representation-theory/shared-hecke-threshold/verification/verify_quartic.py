"""Certify the directed threshold quartic by exact homogeneous polarization.
Replay with python3 verify_quartic.py or verify with python3 verify_quartic.py --check.
"""
from itertools import combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path
import sys

# 0 for x<=y or 3<=y<=x, 1 for y<=x<=3, 2 for y<=3<=x.
def slack(i, x, y, z):
    def g(t):
        return t*(26*t*z - 6*t*t + 6*z*z)
    target = [0, g(x)-g(y), 90*z**3-g(y)][i]
    p = (-37*z**4 + (128*x+77*y)*z**3
         + (220*x*x-70*y*y-523*x*y)*z*z
         + (-53*x**3+28*y**3+135*x*x*y+121*x*y*y)*z
         - 4*y**4 - 42*x*x*y*y)
    return 10*z*target - p

def difference(i, vs):
    return sum((-1)**sum(mask)*slack(i, *(sum(t*b for t,b in zip(col,mask))
               for col in zip(*vs))) for mask in product(range(2),repeat=4))

# Independent direct expansion with 0,1,2 representing x,y,z.
def expand(i, vs):
    terms = dict(zzzz=37,xzzz=-128,yzzz=-77,xxzz=-220,yyzz=70,
                 xxxz=53,yyyz=-28,yyyy=4,xyzz=523,xxyz=-135,xyyz=-121,xxyy=42)
    if i:
        terms['yyzz']-=260
        terms['yyyz']+=60
        terms['yzzz']-=60
        if i==1:
            terms['xxzz']+=260
            terms['xxxz']-=60
            terms['xzzz']+=60
        else:
            terms['zzzz']+=900
    return sum(c*sum(prod(v['xyz'.index(a)] for v,a in zip(p,key)) for p in permutations(vs))
               for key,c in terms.items())

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def tree(i,t,depth=0):
    if min(test(i, vs) for vs in combinations_with_replacement(t,4))>=0:
        return '.'
    if depth>=7:
        raise ValueError((i,t))
    a,b,c=t
    l,m,n=add(a,b),add(b,c),add(c,a)
    return '('+''.join(tree(i,s,depth+1) for s in
         [(add(a,a),l,n),(add(b,b),m,l),(add(c,c),n,m),(l,m,n)])+')'

def certificate():
    a,b,c=(0,0,1),(3,0,1),(3,3,1)
    return ''.join(tree(i%3,t)+'\n' for i,t in enumerate(
        [(a,(0,4,0),(4,4,0)),(a,b,c),(b,c,(4,0,0)),(c,(4,0,0),(4,4,0))]))

if sys.argv[1:]==['--check']:
    test=expand
    replay = certificate()
    if replay.encode('ascii') != Path(__file__).with_name('quartic.txt').read_bytes():
        raise ValueError('certificate mismatch')
    print(replay, end='')
elif len(sys.argv)==1:
    test=difference
    print(certificate(),end='')
else:
    raise SystemExit('expected no arguments or --check')
