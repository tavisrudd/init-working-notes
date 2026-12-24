"""Exact checks for the chapter on stored patterns and hexads. Integers and polynomials with rational coefficients only.

Every statement checked here is proved in the text; this is a second, independent route.
Labels 1..6 are 0..5 in the program: 0..4 on the pentagon, 5 the sixth pattern.
Command: uv run --no-project --with sympy==1.14.0 --with numpy==2.3.5 python check_patterns.py
"""
import itertools as it
from collections import Counter
from math import comb, prod
import numpy as np
import sympy as sp

pairs = lambda k: list(it.combinations(range(k), 2))
C = [[0]*6 for _ in range(6)]
for a, b in pairs(6):
    C[a][b] = C[b][a] = 1 if b == 5 or (a-b) % 5 in (1, 4) else -1
five = np.array([[1, 1]+[-1 if i in r else 1 for r in pairs(5)] for i in range(5)])
pentagon = np.vstack([five, [1, -1]+[C[a][b] for a, b in pairs(5)]])
splits = np.array([[1, 1]+[1 if i in f else -1 for f in it.combinations(range(6), 3) if 0 in f] for i in range(6)])
for S in (five, pentagon, splits):
    assert (S@S.T == 12*np.eye(len(S), dtype=int)).all()
key = lambda S: tuple(sorted(map(tuple, (S*S[0]).T.tolist())))          # system up to signs and order of oscillators
hexad = lambda S: len(set(key(S))) < S.shape[1]                         # two oscillators equal up to sign
print("1 pentagon system and splits orthogonal; hexad:", hexad(pentagon), hexad(splits))

# five patterns, n = 12: s_1 = 1, s_2, s_3 in normal form, every sign vector tried for the fourth and the fifth
V = np.array(list(it.product((1, -1), repeat=12)))
base = np.array([[1]*12, [1]*6+[-1]*6, [1]*3+[-1]*3+[1]*3+[-1]*3])
target = {key(five*np.array(g)[:, None]) for g in it.product((1, -1), repeat=5)}
seen = set()
for v in V[(V@base.T == 0).all(1)]:
    B = np.vstack([base, v])
    for w in V[(V@B.T == 0).all(1)]:
        seen.add(key(np.vstack([B, w])))
print("2 five patterns in twelve oscillators:", len(seen), "systems, all equivalent by signs to the one in the text:", seen <= target)

# sixth and seventh patterns
six = [np.vstack([five, v]) for v in V[(V@five.T == 0).all(1)]]
orbit = {key(np.vstack([pentagon[list(p)], pentagon[5]*g])[:, :]) for p in it.permutations(range(5)) for g in (1, -1)}
print("3 sixth patterns:", len(six), " hexads:", sum(map(hexad, six)), " pentagon systems:", sum(key(S) in orbit for S in six))
k0 = key(pentagon)
grp = [p for p in it.permutations(range(6)) if any(key(pentagon[list(p)]*np.array((1,)+g)[:, None]) == k0 for g in it.product((1, -1), repeat=5))]
print("  symmetries on the labels:", len(grp), " images of an ordered triple:", len({p[:3] for p in grp}))
def hexads_in(S): return [c for c in it.combinations(range(len(S)), 6) if hexad(S[list(c)])]
count = Counter(len(hexads_in(np.vstack([S, v]))) for S in (pentagon, splits) for v in V[(V@S.T == 0).all(1)])
print("  hexads among seven patterns:", dict(count))

# Hadamard matrix of order 12 (Paley)
sq = {x*x % 11 for x in range(1, 11)}
H = np.array([[1]*12]+[[1]+[-1 if a == b or (a-b) % 11 in sq else 1 for b in range(11)] for a in range(11)])
assert (H@H.T == 12*np.eye(12, dtype=int)).all()
hx = set(hexads_in(H))
agree = {tuple(r for r in range(12) if H[r, a]*H[r, b] == e) for a, b in pairs(12) for e in (1, -1)}
cover = Counter(f for h in hx for f in it.combinations(h, 5))
print("4 hexads among", comb(12, 6), "sets of rows:", len(hx), " agreement sets:", hx == agree, " five rows:", len(cover), "times", set(cover.values()))

# relations and the identity of the thirty minors
P6 = pairs(6)
colour = {}
for x in range(5):
    for p in ((x, 5), ((x-1) % 5, (x+1) % 5), ((x-2) % 5, (x+2) % 5)):
        colour[tuple(sorted(p))] = x
A = sp.Matrix([[int(pentagon[a][r]*pentagon[b][r]) for a, b in P6] for r in range(12)])
t = list(sp.symbols('t1:5')); t.append(-sum(t)); D = sp.symbols('D1:7')
assert all(sp.expand(sum(A[r, e]*C[a][b]*t[colour[a, b]] for e, (a, b) in enumerate(P6))) == 0 for r in range(12))
print("5 relations: dimension", 15-A.rank(), ", all of the form C_ab t_colour with sum t = 0")
G = sp.Matrix(6, 6, lambda a, b: D[a] if a == b else C[a][b]*t[colour[min(a, b), max(a, b)]])
terms = [(p, q) for p in P6 for q in P6 if p != q and colour[p] == colour[q]]
rhs = 0
for (a, b), (c, d) in terms:
    assert C[a][c]*C[a][d] == C[b][c]*C[b][d]
    rhs += C[a][c]*C[a][d]*G.extract([a, b, c], [a, b, d]).det(method='berkowitz')
print("  minors:", len(terms), " identity:", sp.expand(sum(D)*sum(G[a, b]**2 for a, b in P6)-6*rhs) == 0)

# arc determinants and quartics
def delta(S, i, j):
    k = [x for x in range(len(S)) if x not in (i, j)]
    W = np.array([S[i]*S[x] for x in k]+[S[j]*S[x] for x in k])
    return sp.Matrix(len(W), len(W), lambda a, b: sp.Rational(int(W[a]@W[b]), S.shape[1])).det()
print("6 delta, five patterns:", {delta(five, i, j) for i, j in pairs(5)}, " six patterns:", {delta(pentagon, i, j) for i, j in pairs(6)})
def quartic(S, i, u):
    o = [j for j in range(len(S)) if j != i]; n = S.shape[1]
    e = [sum(u[a]*u[b]*int(S[o[a]][r]*S[o[b]][r]) for a, b in pairs(len(o))) for r in range(n)]
    dot = lambda v: sum(int(x)*y for x, y in zip(v, e))
    return sp.expand((sum(x**2 for x in e)-(dot([1]*n)**2+sum(dot(S[i]*S[j])**2 for j in o))/sp.Integer(n))/2)
u = sp.symbols('u1:6')
E = [sum(prod(c) for c in it.combinations(u[:4], k)) for k in range(5)]
q5 = sp.Rational(14, 3)*E[2]**2-sp.Rational(32, 3)*E[1]*E[3]+sp.Rational(80, 3)*E[4]
L = [u[k-1]*u[(k+1) % 5]-u[k-2]*u[(k+2) % 5]+(u[(k+1) % 5]-u[k-1])*(u[(k+2) % 5]-u[k-2]) for k in range(5)]
q6 = 6*sum(u[a]**2*u[b]**2 for a, b in pairs(5))+12*sum(prod(u[j] for j in range(5) if j != k) for k in range(5))-sp.Rational(2, 3)*sum(x**2 for x in L)
print("  quartics as in the text:", all(sp.expand(quartic(five, i, u[:4])-q5) == 0 for i in range(5)), sp.expand(quartic(pentagon, 5, u)-q6) == 0)

# the tori of a hexad: sums over triples, and the sign vectors in the span
w, v = sp.symbols('w v')
ok = True
for a, b in P6:
    c = [(1-w)/6+(sp.Rational(1, 2)*(w+v) if i == a else sp.Rational(1, 2)*(w-v) if i == b else 0) for i in range(6)]
    z = [sp.expand(sum(int(splits[i][r])*c[i] for i in range(6))) for r in range(12)]
    ok &= Counter(str(x).lstrip('-') for x in z) == Counter({'1': 2, 'w': 4, 'v': 6})
span = V[(V@splits.T@splits == 12*V).all(1)]
ghost = splits.sum(0)//3-splits
print("7 fifteen tori, constant up to sign on 2, 4, 6 oscillators:", ok, " sign vectors in the span:", len(span),
      "= +-s_i, +-s_i':", {tuple(x) for x in span.tolist()} == {tuple(x) for x in np.vstack([splits, -splits, ghost, -ghost]).tolist()}, " s_i' a hexad:", hexad(ghost) and (ghost@ghost.T == 12*np.eye(6, dtype=int)).all())

# five patterns for other n: all column counts, from the beta_k of the text
def ranks(n):
    nu, out = n//4, set()
    ch = [c for c in it.product((1, -1), repeat=5) if c[0] == 1]
    X = np.array([[1]+[c[i]*c[j] for i, j in pairs(5)] for c in ch])
    for beta in it.product([b for b in range(-nu, nu+1) if (b-nu) % 2 == 0], repeat=5):
        if list(beta) != sorted(beta): continue
        m = [nu+sum(beta[k]*prod(c[:k]+c[k+1:]) for k in range(5)) for c in ch]
        if min(m) >= 0 and all(x % 4 == 0 for x in m): out.add(sp.Matrix(X[[x > 0 for x in m]]).rank())
    return out
print("8 rank of 1 and the products s_i s_j, five patterns:", {n: ranks(n) for n in (8, 12, 16, 20, 28)})
