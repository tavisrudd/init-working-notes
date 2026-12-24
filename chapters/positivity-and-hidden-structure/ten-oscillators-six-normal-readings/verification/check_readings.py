"""Exact checks for the chapter on six readings of ten oscillators (integer polynomial identities), and the printed decimals.

Oscillator 0 stands apart, oscillators 1..9 are the cells (row, column) of a 3x3 grid. States s_1..s_6: rows turned, minus columns turned.
Readings t_1..t_6: sgn(p)*(+1 at the apex and at the cells of the permutation p, -1 elsewhere).
Command: uv run --no-project --with sympy==1.14.0 --with mpmath==1.3.0 python check_readings.py
"""
import itertools as it
from math import prod
import mpmath as mp
import sympy as sp

L = range(6)
cells = list(it.product(range(3), repeat=2))
S = [tuple([1]+[-1 if r == k else 1 for r, c in cells]) for k in range(3)] \
    + [tuple([-1]+[1 if c == k else -1 for r, c in cells]) for k in range(3)]
perms = list(it.permutations(range(3)))
sgn = lambda p: (-1)**sum(p[a] > p[b] for a, b in it.combinations(range(len(p)), 2))
T = [tuple([sgn(p)]+[sgn(p)*(1 if p[r] == c else -1) for r, c in cells]) for p in perms]
C = [[0]*10 for _ in range(10)]
for a in range(1, 10):
    C[0][a] = C[a][0] = 1
    for b in range(1, 10):
        if a != b:
            (r, c), (q, d) = cells[a-1], cells[b-1]
            C[a][b] = 1 if r == q or c == d else -1
dot = lambda x, y: sum(a*b for a, b in zip(x, y))
act = lambda v: tuple(dot(row, v) for row in C)
assert all(act(s) == tuple(3*x for x in s) for s in S) and all(act(t) == tuple(-3*x for x in t) for t in T)
for F in (S, T):
    assert all(sum(v[r] for v in F) == 0 for r in range(10))
    assert all(dot(F[a], F[b]) == (10 if a == b else -2) for a in L for b in L)
assert all(2*C[p][q] == sum(s[p]*s[q] for s in S)-6*(p == q) for p in range(10) for q in range(10))
print("1 network: C s = 3 s, C t = -3 t, both families sum to zero, inner products 10 and -2, C = SS'/2 - 3I")

u = sp.symbols('u1:7')
ones = {(i, r): [j for j in L if j != i and S[i][r] == S[j][r]] for i in L for r in range(10)}
assert all(len(v) == 2 for v in ones.values())
Y = [[sp.expand(sum(T[a][r]*S[i][r]*u[ones[i, r][0]]*u[ones[i, r][1]] for r in range(10))) for a in L] for i in L]
for i in L:
    zero = {u[(i+1) % 6]: -sum(u[j] for j in L if j not in (i, (i+1) % 6))}
    p2, p4 = (sum(u[j]**k for j in L if j != i) for k in (2, 4))
    assert sp.expand((2*sum(y**2 for y in Y[i])-13*p2**2+20*p4).subs(zero)) == 0
print("2 each oscillator has two states, and |Y|^2/4 = (13 p2^2 - 20 p4)/8, for each of the six states")

def bracket(j, k, i):
    vj, vk = ((1, 0) if t == i else (u[t], 1) for t in (j, k))
    return vj[0]*vk[1]-vj[1]*vk[0]
def synthemes(X):
    if not X:
        yield ()
        return
    for k in X[1:]:
        for rest in synthemes(tuple(t for t in X if t not in (X[0], k))):
            yield ((X[0], k),)+rest
SY = list(synthemes(tuple(L)))
pair, eta = {}, {}
for a, b in it.combinations(L, 2):
    hit = [(s, e) for s in SY for e in (1, -1)
           if all(sp.expand(Y[i][a]+Y[i][b]-2*e*prod(bracket(j, k, i) for j, k in s)) == 0 for i in L)]
    assert len(hit) == 1
    pair[a, b], eta[a, b] = hit[0]
assert len(set(pair.values())) == 15
assert all((len(set(p) & set(q)) == 1) == (not set(pair[p]) & set(pair[q])) for p, q in it.combinations(pair, 2))
print("3 pair sums of readings: one table of synthemes and signs for all six states; common reading = no common pair")

V = sp.symbols('p1:7 q1:7')
def J(perm):
    b = lambda j, k: V[perm[j]]*V[6+perm[k]]-V[perm[k]]*V[6+perm[j]]
    ps = lambda a, c: 2*eta[min(a, c), max(a, c)]*prod(b(j, k) for j, k in pair[min(a, c), max(a, c)])
    out = [sp.expand((ps(a, (a+1) % 6)+ps(a, (a+2) % 6)-ps((a+1) % 6, (a+2) % 6))/2) for a in L]
    return out, ps
J0, ps0 = J(list(L))
assert sp.expand(sum(J0)) == 0 and all(sp.expand(J0[a]+J0[b]-ps0(a, b)) == 0 for a, b in pair)
for t in range(5):
    p = list(L)
    p[t], p[t+1] = p[t+1], p[t]
    Jt = J(p)[0]
    image = [next(b for b in L if sp.expand(Jt[a]+J0[b]) == 0) for a in L]
    assert sorted(image) == list(L) and all(image[image[a]] == a != image[a] for a in L)
print("4 the six forms J: sum zero; each adjacent transposition of points acts as minus three disjoint transpositions of readings")

sub = {u[4]: -(u[0]+u[1]+u[2]+u[3])}
D = [[sp.expand((sp.diff(y, u[t])-sp.diff(y, u[4])).subs(sub)) for t in range(4)] for y in Y[5]]
g = [sp.expand((3*y**2).subs(sub)) for y in Y[5]]
m = sum(g)/6
grad = [sp.expand(x-m) for x in g]
n = [sp.expand((-1)**(a+4)*sp.Matrix([D[b]+[1] for b in L if b != a]).det(method='berkowitz')) for a in L]
c = sp.Rational(n[0].subs(dict(zip(u, (1, 3, 7, -5)))), grad[0].subs(dict(zip(u, (1, 3, 7, -5)))))
assert all(sp.expand(n[a]-c*grad[a]) == 0 for a in L)
print("5 Jacobian: normal vector = c * gradient of the third moment, |c| =", abs(c))

at = {t: v for t, v in enumerate((0, 1, 3, 7, 12, 20))}
rule = {i: {} for i in L}
for omit in L:
    X = [a for a in L if a != omit]
    for p in it.permutations(X[1:]):
        if p[0] < p[-1]:
            cyc = (X[0],)+p
            edges = [tuple(sorted((cyc[k], cyc[(k+1) % 5]))) for k in range(5)]
            count = [d for e in edges for d in pair[e]]
            for i in L:
                if all(count.count(d) % 2 == 0 for d in set(count) if i not in d):
                    val = prod((Y[i][a]+Y[i][b]).subs({u[t]: at[t] for t in L}) for a, b in edges)
                    rule[i][cyc] = 1 if val > 0 else -1
assert all(len(r) == 12 and all(sum(o not in cyc for cyc in r) == 2 for o in L) for r in rule.values())
assert len(set().union(*rule.values())) == 72
print("6 pentagons: twelve for each state, two omitting each reading, all 72 used once")

def accepted(y):
    out = []
    for i in L:
        signs = {e*(1 if prod(y[p[k]]+y[p[(k+1) % 5]] for k in range(5)) > 0 else -1) for p, e in rule[i].items()}
        assert len(signs) == 1
        out.append(signs.pop())
    return out
for order in it.permutations(range(1, 6)):
    around = (0,)+order
    pos = {lab: k for k, lab in enumerate(around)}
    psum = lambda a, b: 2*eta[min(a, b), max(a, b)]*prod(pos[j]-pos[k] for j, k in pair[min(a, b), max(a, b)])
    y = [sp.Rational(psum(a, (a+1) % 6)+psum(a, (a+2) % 6)-psum((a+1) % 6, (a+2) % 6), 2) for a in L]
    signs = accepted(y)
    assert tuple(signs[lab] for lab in around) in ((1, -1)*3, (-1, 1)*3)
print("7 in all cyclic orders of six points the states that accept y and those that accept -y alternate")

place = {u[1]: -2, u[2]: -1, u[3]: 0, u[4]: 1, u[5]: 2}
y = [int(v.subs(place)) for v in Y[0]]
phases = [sum(place[u[j]] for j in ones[0, r]) for r in range(10)]
print("8 example: row 1 turned, positions -2,-1,0,1,2 of states 2..6; phases", phases, "; Y", y, "; sums of powers 1,2,3,5:",
      [sum(v**k for v in y) for k in (1, 2, 3, 5)], "; states reached by Y:", [i+1 for i, s in enumerate(accepted(y)) if s > 0],
      "; permutations", [tuple(v+1 for v in p) for p in perms])

e = 1e-12
zed = [S[0][r]*mp.expj(e**.25*phases[r]) for r in range(10)]
print("   readings at eps = 1e-12, divided by sqrt(eps):", [mp.nstr(mp.fdot(T[a], zed).real/e**.5, 4) for a in L])

x = sp.symbols('x1:5')
z = sp.symbols('y1:7')
E = [x[a]*x[b] for a, b in it.combinations(range(4), 2)]          # 12 13 14 23 24 34
DY = sp.Matrix([[sp.diff(q, t) for t in x] for q in E])
f = (z[0]*z[5]-z[1]*z[4], z[0]*z[5]-z[2]*z[3])
G = sp.Matrix([[sp.diff(h, t).subs(dict(zip(z, E)), simultaneous=True) for t in z] for h in f])
ratio = sp.cancel(sp.expand((DY.T*DY).det())/sp.expand((G*G.T).det()))
assert ratio == 4
print("9 products of pairs of four variables: squared Jacobian = 4 * Gram determinant of the two gradients")

mp.mp.dps = 20
P = mp.mpf(1)
for a in range(1, 120):
    P *= mp.gamma(mp.mpf(a)/120)**int(sp.kronecker_symbol(-120, a))
d = P**.25/mp.sqrt(640)
print("10 decimals: f_G(0)", mp.nstr(d, 10), " mean wait", mp.nstr(mp.mpf(32)/25*mp.sqrt(2*mp.pi)*d, 9))
I2 = 3*mp.gamma(mp.mpf(1)/3)**6/(2**(mp.mpf(14)/3)*mp.pi**4)
mp.mp.dps = 12
# One exact integration of Watson's integral, then polar coordinates at its two integrable points.
def h(a, b):
    A, B = 2*mp.sin(a/2)**2, 2*mp.sin(b/2)**2
    return 1/mp.sqrt((2*A+2*B-A*B)*(4-A*B))
tri = lambda t: mp.quad(lambda r: r*h(r*mp.cos(t), r*mp.sin(t)), [0, mp.pi/(mp.cos(t)+mp.sin(t))])
num = 2*mp.quad(tri, [0, mp.pi/4, mp.pi/2])/mp.pi**2
print("   Watson's integral: Gamma form", mp.nstr(I2, 8), " quadrature", mp.nstr(num, 8),
      " mean wait on the four-cube", mp.nstr(mp.pi**1.5/3*I2, 7))
print("all checks passed")
