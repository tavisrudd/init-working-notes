"""python3 check_networks.py   Small exact checks that do not use the reductions (standard library, about ten seconds).
1. Bound for core vertices, 0 and 1 inner vertices: every set H of edges and triangular faces of each of the 2 + 5 triangulations of the
   4-gon with labelled terminals, no reduction and no exclusion (edges beside a hyperedge, small degrees, all kept).  The value of
   N_H(q) = sum over ordered splits q^(k+k') [ (E4 - Pf)/(q-2) - P(ij|kl)P(il|jk) ] is found by evaluating at integers q and interpolating in
   s = q-1 by finite differences, not by polynomial division.  Hyperedges are joined through set partitions, not through packed codes.
2. Two networks: the product formula at random rational weights, of either sign of the brackets, and q of all sizes; the covariance form.
3. The gap theorem and its simple form on four small plane graphs at random odds, q >= 1.
4. The bound for core vertices on the wheel with four faces filled by random weights that satisfy the three-terminal inequality, q >= 1.
5. The numbers for the four-cycle at 1/2."""
import random
from fractions import Fraction as F
from itertools import combinations
from math import factorial
rng = random.Random(2127)
def join(blocks, group):
    hit = [b for b in blocks if b & group]; return [b for b in blocks if not b & group] + [frozenset().union(*hit)]
def part(n, els):
    b = [frozenset([v]) for v in range(n)]
    for e in els: b = join(b, frozenset(e))
    return b
def pattern(b):
    s = lambda x, y: any(x in c and y in c for c in b)
    ij, kl, il, jk, ik, jl = s(0,1), s(2,3), s(0,3), s(1,2), s(0,2), s(1,3)
    A = ij and kl and not jk; B = il and jk and not ij
    return (A or B or (ij and jk and kl), ij, kl, il, jk, ik, jl, A, B)
def form(p, r): return p[0] - p[1]*r[2] - p[3]*r[4] + p[5]*r[6], p[7]*r[8]
def poly_s(vals):                       # coefficients in s from the values at s = 0, 1, 2, ...
    d = list(vals); diff = []
    while d: diff.append(d[0]); d = [y - x for x, y in zip(d, d[1:])]
    out = [F(0)]*len(diff); base = [F(1)]
    for k, c in enumerate(diff):
        for i, b in enumerate(base): out[i] += c*b/factorial(k)
        base = [(base[i-1] if i else 0) - k*(base[i] if i < len(base) else 0) for i in range(len(base)+1)]
    return out
tri = [(4, [(0,1,2),(0,2,3)]), (4, [(0,1,3),(1,2,3)]), (5, [(4,0,1),(4,1,2),(4,2,3),(4,3,0)])]
for t, o in (((0,1,2),(0,2,3)), ((0,2,3),(0,1,2)), ((0,1,3),(1,2,3)), ((1,2,3),(0,1,3))):
    tri.append((5, [o] + [(4,)+e for e in combinations(t, 2)]))
tot = nonzero = 0
for n, faces in tri:
    edges = sorted({tuple(sorted(e)) for f in faces for e in combinations(f, 2)}); el = edges + faces; N = len(el)
    st = [part(n, [el[i] for i in range(N) if s >> i & 1]) for s in range(1 << N)]
    pt = [pattern(b) for b in st]; k = [len(b) for b in st]
    for H in range(1 << N):
        U, W = {}, {}; s = H
        while True:
            u, w = form(pt[s], pt[H ^ s]); d = k[s] + k[H ^ s]; U[d] = U.get(d, 0) + u; W[d] = W.get(d, 0) + w
            if s == 0: break
            s = (s - 1) & H
        assert sum(c * 2**d for d, c in U.items()) == 0
        vals = []                      # degree <= 2n; q = 2 is skipped by using q = 3, 4, ... and shifting
        for q in range(3, 3 + 2*n + 1): vals.append(F(sum(c*q**d for d, c in U.items()), q - 2) - sum(c*q**d for d, c in W.items()))
        c3 = poly_s(vals)              # coefficients in q-3
        c = c3[:]                      # shift: q-3 = s-2
        for i in range(len(c)):
            for l in range(len(c) - 2, i - 1, -1): c[l] -= 2*c[l+1]
        assert min(c) >= 0, (faces, H, c)
        tot += 1; nonzero += any(c)
print('1. hypergraphs tested', tot, 'non-zero', nonzero, 'no negative coefficient in q-1')
def merge(n, nets):                    # nets: (corners, five weights); returns partition -> weight
    st = {tuple(map(tuple, [[v] for v in range(n)])): F(1)}
    for (a, b, c), (w0, ab, ac, bc, abc) in nets:
        new = {}
        for p, x in st.items():
            for g, w in (((), w0), ((a,b), ab), ((a,c), ac), ((b,c), bc), ((a,b,c), abc)):
                r = [frozenset(z) for z in p]; r = join(r, frozenset(g)) if g else r
                key = tuple(sorted(tuple(sorted(z)) for z in r)); new[key] = new.get(key, 0) + x*w
        st = new
    return st
def probs(st, q):
    Z = F(0); S = [F(0)]*9; T = {}
    for p, w in st.items():
        w *= q**len(p); Z += w; t = pattern([frozenset(b) for b in p])
        for i in range(9): S[i] += w*t[i]
        for tr in ((0,1,2),(0,1,3),(0,2,3),(1,2,3),(0,1,2,3)):
            if any(set(tr) <= set(b) for b in p): T[tr] = T.get(tr, 0) + w
    return Z, S, T
r = lambda: F(rng.randint(1, 30), rng.randint(1, 30))
for _ in range(400):
    w, v = [r() for _ in range(5)], [r() for _ in range(5)]; q = r()
    if q == 2: continue
    Z, S, _t = probs(merge(4, [((0,1,2), w), ((0,2,3), v)]), q)      # w: 0, ij, ik, jk, ijk;  v: 0, ik, il, kl, ikl
    lhs = (Z*S[0] - S[1]*S[2] - S[3]*S[4] + S[5]*S[6])/(q - 2)
    assert lhs == q**4*(w[0]*w[4] - w[2]*(w[1] + w[3]))*(v[0]*v[4] - v[1]*(v[2] + v[3]))
    cov = lambda none, first, second, both: (lambda s: both/s - (first + both)/s*(second + both)/s)(none + first + second + both)
    if q == 1 or _ < 200:                       # percolation: R is the product of the two covariances
        Z, S, _t = probs(merge(4, [((0,1,2), w), ((0,2,3), v)]), F(1)); P = [x/Z for x in S]
        assert P[1]*P[2] + P[3]*P[4] - P[5]*P[6] - P[0] == cov(w[0], w[2], w[1] + w[3], w[4])*cov(v[0], v[1], v[2] + v[3], v[4])
print('2. two-network identity: 400 random rational cases')
E0 = lambda t: (F(1), t, F(0), F(0), F(0))
worst = None
GR = [(5, [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]), (6, [(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(4,5),(2,5),(3,5)]),
      (6, [(0,4),(1,4),(4,5),(2,5),(3,5),(0,1),(2,3)]), (5, [(0,2),(0,1),(1,2),(2,3),(3,4),(0,4)])]
for _ in range(300):
    n, ed = rng.choice(GR); q = 1 + rng.choice([0, r(), r()/10])
    nets = [((a, b, next(z for z in range(n) if z not in (a, b))), E0(r()*rng.choice([1, 10, F(1, 10)]))) for a, b in ed]
    Z, S, T = probs(merge(n, nets), q); g = lambda *x: T[x]/Z; P = [x/Z for x in S]; t = g(0,1,2,3); A = P[7]
    al, be, ga, de = g(0,1,2), g(0,1,3), g(0,2,3), g(1,2,3)
    assert P[1]*t >= al*be + A*(al + be - t)
    rhs = A/t**2*(al*be*(ga + de - t) + ga*de*(al + be - t) + A*(al + be - t)*(ga + de - t))
    assert P[1]*P[2] - P[5]*P[6] >= rhs >= A*(A + 2*t)
print('3. gap theorem: 300 random cases')
for _ in range(200):
    q = 1 + rng.choice([0, r(), r()/10]); nets = []
    for c in ((4,0,1),(4,1,2),(4,2,3),(4,3,0)):
        x, y, z = (r()*rng.choice([1, 10, F(1, 10)]) for _ in range(3)); nets.append((c, (F(1), x, y, z, x*y + y*z + z*x + rng.choice([F(0), r()]))))
    if q == 2: continue
    Z, S, T = probs(merge(5, nets), q); P = [x/Z for x in S]
    assert (P[0] - P[1]*P[2] - P[3]*P[4] + P[5]*P[6])/(q - 2) >= P[7]*P[8]
print('4. bound for R on the wheel of networks: 200 random cases')
Z, S, T = probs(merge(4, [((0,1,2), E0(F(1))), ((1,2,3), E0(F(1))), ((2,3,0), E0(F(1))), ((3,0,1), E0(F(1)))]), F(1))
P = [x/Z for x in S]; t, a = T[(0,1,2,3)]/Z, T[(0,1,2)]/Z; A = P[7]
assert (P[1], P[5], A, t, a) == (F(9,16), F(7,16), F(1,16), F(5,16), F(6,16))
assert P[1]*P[2] - P[5]*P[6] == F(32,256) and A*(A + 2*t) == F(11,256) and A/t**2*(2*a*a*(2*a - t) + A*(2*a - t)**2) == F(553,6400)
assert P[1]*P[2] + P[3]*P[4] - P[5]*P[6] - P[0] == P[7]*P[8] == F(1,256)
either = P[3] + P[4] - (t + P[8]); assert A*(1 + either + P[8]) == F(29,256) and P[1]*P[2] - P[5]*P[6] >= A*(1 + either + P[8])
print('5. four-cycle at 1/2: gap 32/256, simple bound 11/256, bound for percolation on the three classes 29/256, theorem 553/6400, remainder 1/256')
