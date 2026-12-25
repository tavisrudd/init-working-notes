"""Exact tests (rational arithmetic, fixed seeds) of the statements of the chapter in small cases.
A  joint comparison: P(N(C_i)>=n_i for all i) >= P(Dirichlet groups <= b_i) for random label laws, sum n <= m+1.
B  mean bound for all m, k and demands: (m+1) E max D_i <= E max Gamma(n_i), on random systems of k orders of cells.
C  the exact values 3/2, 11/6 - 3^(-m)/2, 2 - 1/k on the circle; the circle is not optimal for k=4, m=2 and k=7, m=2.
D  finite population: the same comparison with gaps of a random m-subset of a line of N points.
E  the largest share of the rest of a population above the best sampled point: the bound, and equality for N = m+1.
Every line printed ends in ok, or the program stops with an assertion."""
import random
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial

def T(mass, n, m):
    """P(m iid points with label law mass meet the demands n); label = bitmask."""
    items = [(l, w) for l, w in mass.items() if w]
    @lru_cache(None)
    def go(n, m):
        if not any(n): return F(1)
        if m == 0: return F(0)
        return sum(w*go(tuple(max(0, c-(l >> i & 1)) for i, c in enumerate(n)), m-1) for l, w in items)
    return go(tuple(n), m)

def J(n, m, b):
    """P(group i of n_i spacings of m uniform points has sum <= b_i, all i), by inclusion and exclusion."""
    tot = F(0); k = len(n)
    for r in range(k+1):
        for A in combinations(range(k), r):
            s = 1-sum((b[i] for i in A), F(0))
            if s < 0: continue
            for c in product(*[range(n[i]) for i in A]):
                p = m-sum(c)
                if p < 0: continue
                q = F(factorial(m), factorial(p))*(s**p if p else 1)
                for i, ci in zip(A, c): q = q*b[i]**ci/factorial(ci)
                tot += (-1)**r*q
    return tot

def gam(n):
    """E max of independent Gamma(n_i), unit rate, by the race recursion."""
    @lru_cache(None)
    def go(n):
        n = tuple(sorted(x for x in n if x))
        if not n: return F(0)
        return (1+sum(go(n[:i]+(n[i]-1,)+n[i+1:]) for i in range(len(n))))/F(len(n))
    return go(tuple(n))

def integral(f, lo, hi, deg):
    """exact integral of a polynomial of degree <= deg"""
    d = max(deg, 1); xs = [F(i, d) for i in range(d+1)]; tot = F(0)
    for i in range(d+1):
        p = [F(1)]
        for j in range(d+1):
            if j != i:
                p = [((p[t-1] if t else 0)-xs[j]*(p[t] if t < len(p) else 0))/(xs[i]-xs[j]) for t in range(len(p)+1)]
        tot += f(lo+(hi-lo)*xs[i])*sum(c/(t+1) for t, c in enumerate(p))
    return tot*(hi-lo)

def value(orders, m, n, weights=None):
    """(m+1) E max D_i when score i lists cells in orders[i], and by a common uniform coordinate inside a cell."""
    k = len(orders); N = len(orders[0]); s = F(0)
    for a in range(N):
        def f(e):
            mass = {}
            full = [0]*N; part = [0]*N
            for i, o in enumerate(orders):
                for c in o[:a]: full[c] |= 1 << i
                part[o[a]] |= 1 << i
            for c in range(N):
                mass[full[c] | part[c]] = mass.get(full[c] | part[c], 0)+e
                mass[full[c]] = mass.get(full[c], 0)+F(1, N)-e
            return 1-T(mass, n, m)
        s += integral(f, F(0), F(1, N), m)
    return s*(m+1)

rng = random.Random(2169)
# A
cnt = eq = 0
for _ in range(2500):
    k = rng.choice((2, 3, 3, 4)); m = rng.randint(1, 5)
    n = [rng.randint(1, 3) for _ in range(k)]
    if sum(n) > m+1: n = [1]*k
    if k > m+1: continue
    N = rng.randint(3, 9); mass = {}
    lim = rng.choice((1, 2, k))
    for _ in range(N):
        l = sum(1 << i for i in rng.sample(range(k), rng.randint(0, lim)))
        mass[l] = mass.get(l, 0)+F(1, N)
    b = [sum(w for l, w in mass.items() if l >> i & 1) for i in range(k)]
    if 0 in b or 1 in b: continue
    t, j = T(mass, n, m), J(n, m, b); cnt += 1; eq += t == j
    assert t >= j, (mass, n, m, t, j)
print('A joint comparison:', cnt, 'cases,', eq, 'equalities: ok')
# B
cnt = 0; worst = F(0)
for _ in range(500):
    k = rng.randint(1, 5); m = rng.randint(0, 3); N = rng.randint(2, 6)
    n = tuple(rng.randint(1, 3) for _ in range(k)) if rng.random() < .5 else (1,)*k
    v = value([rng.sample(range(N), N) for _ in range(k)], m, n) if max(n) <= m else None
    if v is None: continue
    g = gam(n); cnt += 1; worst = max(worst, v/g); assert v <= g, (n, m, v, g)
print('B mean bound:', cnt, 'systems, largest ratio', float(worst), ': ok')
# C
circle = lambda k: [[(i+t) % k for t in range(k)] for i in range(k)]
def perms(k):
    P = list(permutations(range(k)))     # cells = permutations; label at time b = the first entries
    return P
def perm_value(k, m):
    """label = first a entries of a random permutation, a+1 of them with probability e*k; b = a/k + e"""
    s = F(0)
    for a in range(k):
        def f(e):
            mass = {}
            for size, w in ((a, 1-k*e), (a+1, k*e)):
                for c in combinations(range(k), size):
                    l = sum(1 << i for i in c); mass[l] = mass.get(l, 0)+w/comb(k, size)
            return 1-T(mass, (1,)*k, m)
        s += integral(f, F(0), F(1, k), m)
    return s*(m+1)
for m in range(1, 7):
    assert value(circle(2), m, (1, 1)) == F(3, 2)
    assert value(circle(3), m, (1,)*3) == F(11, 6)-F(1, 2*3**m)
for k in range(2, 8): assert value(circle(k), 1, (1,)*k) == 2-F(1, k)
print('C k=2, k=3 (m<=6) and m=1 (k<=7) on the circle: ok')
c4, p4 = value(circle(4), 2, (1,)*4), perm_value(4, 2); assert c4 < p4 < gam((1,)*4)
print('C k=4 m=2: circle', c4, '< random order', p4, '< H_4', gam((1,)*4), ': ok')
c4, p4 = value(circle(4), 3, (1,)*4), perm_value(4, 3); assert c4 < p4 < gam((1,)*4)
print('C k=4 m=3: circle', c4, '< random order', p4, ': ok')
lines = [{(i+d) % 7 for d in (0, 1, 3)} for i in range(7)]
assert all(any(x in L and y in L for L in lines) for x in range(7) for y in range(7))
def fano(w):     # b = 1 - 3w/7: score i misses exactly the points (p,u) with p in line i, u < w
    mass = {127: 1-w}
    for p in range(7): mass[sum(1 << i for i in range(7) if p not in lines[i])] = w/7
    return 1-T(mass, (1,)*7, 2)
vf = 3*(F(4, 7)+F(3, 7)*integral(fano, F(0), F(1), 2))   # for b <= 4/7 one of the seven is always missed
cf, pf = value(circle(7), 2, (1,)*7), perm_value(7, 2)
assert vf == F(15, 7) and cf < vf <= 3-2/7**.5
print('C k=7 m=2: circle', cf, float(cf), ' random order', pf, float(pf), ' Fano', vf, float(vf), ' bound', 3-2/7**.5, ': ok')
# D
cnt = 0
for _ in range(400):
    N = rng.randint(4, 8); m = rng.randint(2, N-1); k = rng.randint(2, 3)
    n = [rng.randint(1, 2) for _ in range(k)]
    if sum(n) > m: continue
    C = [set(rng.sample(range(N), rng.randint(1, N))) for _ in range(k)]
    if any(len(c) < x for c, x in zip(C, n)): continue
    subs = list(combinations(range(N), m))
    t = sum(all(len(c.intersection(s)) >= x for c, x in zip(C, n)) for s in subs)
    j = 0
    for s in subs:
        g = [y-x-1 for x, y in zip((-1,)+s, s+(N,))]; p = 0; good = True
        for c, x in zip(C, n): good &= sum(g[p:p+x]) <= len(c)-x; p += x
        j += good
    cnt += 1; assert t >= j, (N, m, n, C, t, j)
print('D finite population:', cnt, 'systems: ok')
# E: populations, exact over all m-subsets, random orders
cnt = 0
for _ in range(300):
    N = rng.randint(3, 8); m = rng.randint(1, N-1); k = rng.randint(1, min(m, 4))
    os = [rng.sample(range(N), N) for _ in range(k)]; subs = list(combinations(range(N), m))
    v = F(sum(max(min(o.index(x) for x in s) for o in os) for s in subs), len(subs)*(N-m))
    B = lambda r: comb(r, m) if r >= m else 0
    g = F(sum((-1)**(j-1)*comb(k, j)*B(N-j*a) for a in range(1, N) for j in range(1, k+1)), comb(N, m)*(N-m))
    cnt += 1; assert v <= g and (N > m+1 or g == F(k, m+1))
print('E price in a population:', cnt, 'systems: ok')
