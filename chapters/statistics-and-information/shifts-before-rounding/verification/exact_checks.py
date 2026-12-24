"""Exact rational checks of the statements on the mean of n rounded readings (step 1).
Every error is computed from the definition, by integrating over the position u piece by piece,
and compared with the closed form. Domain: the laws and n printed below. No floating point.
Run: python3 exact_checks.py"""
from fractions import Fraction as F
from itertools import product, permutations
from math import floor
import random
H = F(1, 2)
rnd = lambda x: floor(x + H)

def direct(joint):
    """joint: list of (probability, shifts). Returns mean over u in [0,1) of E(mean reading - u)^2, and the largest value at a u of a grid."""
    br = sorted({F(0), F(1)} | {(H - x) % 1 for _, t in joint for x in t})
    tot, sup = F(0), F(0)
    for a, b in zip(br, br[1:]):
        mid = (a + b) / 2
        law = {}
        for p, t in joint:
            v = F(sum(rnd(mid + x) for x in t), len(t)); law[v] = law.get(v, 0) + p
        tot += sum(p * ((v - a)**3 - (v - b)**3) for v, p in law.items()) / 3
        sup = max(sup, *(sum(p * (v - w)**2 for v, p in law.items()) for w in (a, b)))   # convex in u on a piece
    return tot, sup

def iid(law, n):
    out = []
    for t in product(law, repeat=n):
        p = F(1)
        for _, q in t: p *= q
        out.append((p, [x for x, _ in t]))
    return out

def pop(xs, n):
    ps = list(permutations(xs, n)); return [(F(1, len(ps)), list(t)) for t in ps]

def w2(law, c):
    """squared W_2 distance from a finite law to the uniform law on [-c,c]"""
    if c == 0: return sum(p * x * x for x, p in law)
    s, tot = F(0), F(0)
    for x, p in sorted(law):
        a, b = 2*c*s - c - x, 2*c*(s + p) - c - x
        tot += (b**3 - a**3) / (6*c); s += p
    return tot

def B(d): d = d % 1; return F(1, 12) - d*(1 - d)/2

random.seed(7); R = lambda: F(random.randint(-24, 24), 10)
cnt = 0
for n in (2, 3, 4):
    c = F(n-1, 2*n); base = F(2*n-1, 12*n*n)
    for _ in range(12):
        w = [random.randint(1, 5) for _ in range(3)]; law = [(R(), F(a, sum(w))) for a in w]
        e, sup = direct(iid(law, n))
        m = sum(p*x for x, p in law)
        wr = [(x - rnd(x), p) for x, p in law]; mr = sum(p*x for x, p in wr)
        rem = sum(p*(x*x - (x-rnd(x))**2) for x, p in law)/n + (1-F(1, n))*m*m + mr*mr/n + w2([(x-mr, p) for x, p in wr], c)
        assert e == base + rem; assert sup >= F(1, 4*n); cnt += 1
        # joint-law formula on an arbitrary dependent law
        j = [(F(1, 3), [R() for _ in range(n)]) for _ in range(3)]
        f = sum(p*((sum(t)/n)**2 + sum(B(x-y) for x in t for y in t)/n**2) for p, t in j)
        e, sup = direct(j); assert e == f >= F(1, 12*n*n); assert sup >= F(1, 4*n*n); cnt += 1
print("wrapping identity for every law, joint-law formula, worst-case lower bounds:", cnt, "random laws, n = 2,3,4: all equal")
for n in (2, 3):
    for N in range(n, 7):
        c = F(n-1, 2*n); grid = [c*F(2*i-N-1, N-1) for i in range(1, N+1)]
        opt = F(1, 12)*(1 - F((n-1)**2*(N+1), n*n*(N-1)))
        assert direct(pop(grid, n))[0] == opt
        xs = sorted(F(random.randint(-20, 20), 41) for _ in range(N))
        assert direct(pop(xs, n))[0] == opt + sum((x-g)**2 for x, g in zip(xs, grid))/N
print("n draws without replacement from N shifts: optimum and squared-distance identity, n = 2,3, N <= 6: all equal")
for n in range(2, 11):
    t = [F(2*i-n-1, 2*n) for i in range(1, n+1)]
    assert direct([(F(1), t)]) == (F(1, 12*n*n), F(1, 4*n*n))
print("staggered shifts: mean error 1/(12n^2), largest 1/(4n^2), n = 2..10: all equal")
for n in (2, 3, 5):   # iid uniform on [-c,c]: binary readings with P(up) linear between 1/(2n) and 1-1/(2n)
    c = F(n-1, 2*n)
    for k in range(0, 101):
        u = F(k, 100); p = min(F(1), max(F(0), (u - H)/(2*c) + H))
        assert p*(1-p)/n + (p-u)**2 <= F(1, 4*n)
print("uniform on [-c,c]: risk at most 1/(4n) at 101 positions, n = 2,3,5")
# noise uniform on the n points t_i: the shifts t_i are not best; and distinct differences of the Erdos-Turan numbers
for n in (2, 3):
    t = [F(2*i-n-1, 2*n) for i in range(1, n+1)]
    f = lambda x: sum(direct([(F(1), [a+b for a, b in zip(x, z)])])[0] for z in product(t, repeat=n))/n**n
    a, b, z = f(t), f([x/n for x in t]), f([F(0)]*n)
    assert b < a == z
    print(f"noise uniform on the points t_i, n = {n}: shifts t_i {a}, no shifts {z}, shifts t_i/n {b}")
for p in (3, 5, 7, 11, 13):
    a = [2*p*k + k*k % p for k in range(p)]
    seen = {3*(x-y)+d for x in a for y in a if x != y for d in (-1, 0, 1)}
    assert len(seen) == 3*p*(p-1) and not seen & {-1, 0, 1} and max(a) < 2*p*p
print("numbers 2pk + (k^2 mod p): a difference of two readings determines both indices, p = 3, 5, 7, 11, 13")
