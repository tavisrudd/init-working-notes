"""python3 check_identities.py   Exact checks of the three identities (standard library, a second or two).  No proof uses them.
1. Two copies, q = 1, on three plane graphs: the covariance of 0-1 and 2-3 is the probability that 0-1 in w and, in w', both 2 and 3 are
   joined to G(w) but not to each other.  G(w): vertices joined to 0 by the edges that have the explored set of regions on exactly one side.
2. Splitting for q > 2 on the wheel with unequal odds, q = 5/2, 3, 7: E_4 - Pf(P) from the graph against the double sum over sets of regions.
3. Forests: second order of E_2n - Pf(P) against -2 sum w(S)w(S') on a wheel (n = 2) and on a hexagon with a centre (n = 3), the vanishing
   lower orders, and the three formulas for forests with three trees."""
from fractions import Fraction as F
from itertools import product, combinations
import random
def comp(n, ed):
    p = list(range(n))
    for a, b in ed:
        x, y = p[a], p[b]
        if x != y: p = [x if z == y else z for z in p]
    return p
# 1. every graph is given by its bounded faces as vertex cycles; ('out', a) is the region beside the arc from a to a+1
GR = {'wheel': [(0,1,4),(1,2,4),(2,3,4),(3,0,4)], 'two inner vertices': [(0,1,4),(1,2,5,4),(2,3,5),(3,0,4,5)],
      'inner square': [(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7),(4,5,6,7)]}
rng = random.Random(3)
for name, faces in GR.items():
    n = max(map(max, faces)) + 1; side = {}
    for i, f in enumerate(faces):
        for a, b in zip(f, f[1:] + f[:1]): side.setdefault(frozenset((a, b)), []).append(i)
    E = list(side); m = len(E); conf = []
    for a in range(4): side[frozenset((a, (a+1) % 4))].append(('out', a))
    pr = [F(rng.randint(1, 5), 6) for _ in E]
    for bits in product((0, 1), repeat=m):
        w = F(1)
        for b, p in zip(bits, pr): w *= p if b else 1 - p
        conf.append((bits, w, comp(n, [tuple(E[i]) for i in range(m) if bits[i]])))
    P = lambda f: sum(w for _, w, c in conf if f(c))
    cov = P(lambda c: c[0] == c[1] and c[2] == c[3]) - P(lambda c: c[0] == c[1])*P(lambda c: c[2] == c[3])
    dist = {}
    for bits, w, c in conf:
        if c[0] != c[1]: continue
        L = {('out', 0)}; change = True
        while change:
            change = False
            for i in range(m):
                s = side[E[i]]
                if not bits[i] and (s[0] in L) != (s[1] in L): L |= set(s); change = True
        bd = [i for i in range(m) if (side[E[i]][0] in L) != (side[E[i]][1] in L)]; assert all(bits[i] for i in bd)
        cc = comp(n, [tuple(E[i]) for i in bd]); G = frozenset(v for v in range(n) if cc[v] == cc[0]); assert 1 in G
        dist[G] = dist.get(G, 0) + w
    rhs = F(0)
    for G, w in dist.items():
        for _, w2, c in conf:
            t = {c[g] for g in G}
            if c[2] in t and c[3] in t and c[2] != c[3]: rhs += w*w2
    assert cov == rhs; print('1. two copies:', name, m, 'edges, identity exact')
# 2. bounded regions 0..3 beside the rim edges, outer regions 4..7; rim edge a separates a and 4+a, spoke a separates a-1 and a
t = [F(1), F(2,3), F(3), F(1,2), F(2), F(1), F(1,3), F(5)]
G = [(a, (a+1) % 4) for a in range(4)] + [(a, 4) for a in range(4)]
D = [(a, 4+a) for a in range(4)] + [((a-1) % 4, a) for a in range(4)]
pf = lambda m: m[0]*m[1] + m[2]*m[3] - m[4]*m[5]
X = [{4}, {6}, {7}, {5}, {4,5}, {5,6}, {4,6}]      # outer regions to be separated from the other outer ones: 01, 23, 03, 12, 02, 13, all even
def dual(vs, edges, odds, q, wired):
    Z = F(0); S = [F(0)]*7
    for bits in product((0, 1), repeat=len(edges)):
        op = [e for e, b in zip(edges, bits) if b]; w = F(1)
        for o, b in zip(odds, bits): w *= o if b else 1
        c = comp(8, op); cw = comp(8, op + [(4,5),(5,6),(6,7)]) if wired else c
        w *= q**len({cw[v] for v in vs}); Z += w
        if wired:
            for i, x in enumerate(X):
                if not any(c[a] == c[b] for a in x for b in {4,5,6,7} - x): S[i] += w
    return Z, S
for q in (F(5,2), F(3), F(7)):
    Z = e4 = F(0); P = [F(0)]*6
    for bits in product((0, 1), repeat=8):
        w = F(1)
        for o, b in zip(t, bits): w *= o if b else 1
        c = comp(5, [e for e, b in zip(G, bits) if b]); w *= q**len(set(c)); Z += w
        for i, (a, b) in enumerate(((0,1),(2,3),(0,3),(1,2),(0,2),(1,3))): P[i] += w*(c[a] == c[b])
        e4 += w*all(sum(c[x] == l for x in range(4)) % 2 == 0 for l in set(c[:4]))
    P = [x/Z for x in P]; lhs = e4/Z - pf(P); nu = []
    for r in range(5):
        for W in combinations(range(4), r):
            In = set(W) | {4,5,6,7}; Out = set(range(4)) - In
            ei = [(e, q/o) for e, o in zip(D, t) if set(e) <= In]; eo = [(e, q/o) for e, o in zip(D, t) if set(e) <= Out]
            z, S = dual(In, [e for e, _ in ei], [o for _, o in ei], F(2), True); z2, _ = dual(Out, [e for e, _ in eo], [o for _, o in eo], q - 2, False)
            m = [s/z for s in S]; assert m[6] == pf(m); nu.append((z*z2, m, set(W)))
    N = sum(w for w, _, _ in nu); rhs = F(0)
    assert all(sum(w*m[i] for w, m, _ in nu)/N == P[i] for i in range(6))
    for w, m, A in nu:
        for w2, m2, B in nu:
            d = pf([x - y for x, y in zip(m[:6], m2[:6])]); rhs += w*w2*d/2
            if A <= B: assert d >= 0
    assert lhs == rhs/N**2; print('2. splitting: q =', q, 'identity exact, nested pairs nonnegative')
# 3.
def matchings(S):
    if not S: yield 1, (); return
    for i in range(1, len(S)):
        for s, m in matchings(S[1:i] + S[i+1:]): yield (-1)**(i-1)*s, ((S[0], S[i]),) + m
def forests(N, c):                                  # rim 0..N-1 and centre N
    E = [(i, (i+1) % N) for i in range(N)] + [(N, i) for i in range(N)]; st = []
    for mask in range(1 << 2*N):
        op = [i for i in range(2*N) if mask >> i & 1]; p = comp(N + 1, [E[i] for i in op]); k = len(set(p))
        if k == N + 1 - len(op) and k <= 3:
            w = F(1)
            for i in op: w *= c[i]
            st.append((p, k - 1, w))
    ser = lambda S: [sum(w for p, k, w in st if k == o and all(sum(p[s] == l for s in S) % 2 == 0 for l in set(p))) for o in range(3)]
    mul = lambda a, b: [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(3)]
    Z = ser(()); d = ser(range(N))
    for _ in range(N//2 - 1): d = mul(d, Z)
    P = {x: ser(x) for x in combinations(range(N), 2)}
    for s, m in matchings(tuple(range(N))):
        x = [F(1), F(0), F(0)]
        for y in m: x = mul(x, P[y])
        d = [a - s*b for a, b in zip(d, x)]
    par = {}
    for p, k, w in st:
        if all(l in p[:N] for l in set(p)):
            key = frozenset(frozenset(x for x in range(N) if p[x] == l) for l in set(p)); par[key] = par.get(key, 0) + w/Z[0]
    cuts = [(min(S, key=lambda b: 0 not in b), w) for S, w in par.items() if len(S) == 2]
    al = frozenset(range(N)); tot = sum(w*v for (S, w), (U, v) in combinations(cuts, 2) if all(len(x) % 2 for x in (S & U, S - U, U - S, al - S - U)))
    assert [x/Z[0]**(N//2) for x in d] == [0, 0, -2*tot] and tot > 0
    return par
par = forests(4, [F(x) for x in (1, 2, 3, 1, 5, 2, 1, 3)])
g = lambda *b: par[frozenset(map(frozenset, b))]
l41, l12, l23, l34, l24, l13 = g((0,), (1,2,3)), g((1,), (0,2,3)), g((2,), (0,1,3)), g((3,), (0,1,2)), g((0,1), (2,3)), g((0,3), (1,2))
assert g((0,), (1,), (2,3)) == l41*l12 + l41*l24 + l24*l12 + l13*l24
assert g((1,3), (0,), (2,)) == l41*l23 - l13*l24 and g((0,2), (1,), (3,)) == l12*l34 - l13*l24
print('3. forests: four points, expansion and the three weight formulas exact')
forests(6, [F(x) for x in (1, 2, 3, 1, 5, 2, 1, 3, 2, 4, 1, 2)]); print('3. forests: six points, expansion exact')
