"""Exact certificates for the fifteen speed-up factors of the ten-oscillator network.

R^9 is the zero-sum subspace of R^10. p_ab = s_a*s_b minus its mean, |p_ab|^2 = 48/5, t_ab = p_ab/|p_ab|.
Q = P K P, with P the projection off the ones vector and K a rational antisymmetric 10x10 matrix.
kappa_ab(Q) = 1/<t_ab,(I+Q)^{-1} t_ab>.

(A) With signs s_a such that s_a.s_b = -2: t_ab.t_cd = -1/4 for pairs that share a state, 1/6 for disjoint pairs; sum of t t^T = (5/3) P.
(B) Rank 15: the Jacobian of K -> (1/kappa_ab) at a rational K has a 15x15 minor that is nonzero modulo a prime.
(C) Equal point: a rational K0 and a contraction estimate prove that some K has |Q t_ab|^2 = 1 for all 15 circles, with a Jacobian
    of rank 15 there.
(D) A weighting of the edges of K6 with zero sums at the vertices, value 0 on a perfect matching and +1 or -1 on the 12 other edges.
(E) The mean of the six Hessians of the energy at the states s_a is (10/3) P.

Theorem "Fifteen speed-up factors", parts (i) and (ii), rests on (B) and (C). The chapter proves (A), (D) and (E) by hand.
All checks are in rational or modular arithmetic. Floating point proposes an integer inverse norm bound checked exactly, displays approximations and, with --find, proposes K0.
Check:  python3 -B check_ten_rates.py                       reads equal_point.json, standard library only
Search: uv run --with numpy python check_ten_rates.py --find    writes equal_point.json again
"""
import itertools, json, sys
from fractions import Fraction as F
from pathlib import Path
HERE = Path(__file__).resolve().parent
g = lambda i, j: 1+3*i+j
S = []
for k in range(3):
    for row in (1, 0):
        s = [1]*10
        for m in range(3): s[g(k, m) if row else g(m, k)] = -1
        S.append(s)
dot = lambda u, v: sum(a*b for a, b in zip(u, v))
# signs with s_a.s_b=-2 for a != b
for a in range(1, 6):
    if dot(S[0], S[a]) > 0: S[a] = [-x for x in S[a]]
assert all(dot(S[a], S[b]) == -2 for a, b in itertools.combinations(range(6), 2))
PAIRS = list(itertools.combinations(range(6), 2))
p = []
for a, b in PAIRS:
    v = [F(x*y) for x, y in zip(S[a], S[b])]; m = sum(v)/10
    p.append([x-m for x in v])
N2 = F(48, 5)
P = [[F(int(i == j))-F(1, 10) for j in range(10)] for i in range(10)]
IU = list(itertools.combinations(range(10), 2))
mul = lambda A, B: [[sum(a*b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
mv = lambda A, v: [dot(r, v) for r in A]
def Kmat(x):
    K = [[F(0)]*10 for _ in range(10)]
    for (i, j), y in zip(IU, x): K[i][j] = F(y); K[j][i] = -F(y)
    return K
def solve(A, B):
    n = len(A); M = [list(r)+list(s) for r, s in zip(A, B)]
    for c in range(n):
        q = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[q] = M[q], M[c]
        iv = 1/M[c][c]; M[c] = [x*iv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                h = M[r][c]; M[r] = [x-h*y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]
def rank_mod(M, q):
    M = [[(x.numerator*pow(x.denominator, -1, q)) % q for x in r] for r in M]; r = 0; piv = []
    for c in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; iv = pow(M[r][c], -1, q); M[r] = [x*iv % q for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: h = M[i][c]; M[i] = [(x-h*y) % q for x, y in zip(M[i], M[r])]
        r += 1; piv.append(c)
        if r == len(M): break
    return r, piv
def quad(x):
    """G_ab = |Q t_ab|^2 and its derivative along each elementary K."""
    Q = mul(mul(P, Kmat(x)), P); G = []; J = []
    for v in p:
        w = mv(Q, v); G.append(dot(w, w)/N2)
        J.append([2*(w[i]*v[j]-w[j]*v[i])/N2 for i, j in IU])   # w in range P, P v = v
    return G, J

def partA():
    for (e, u), (f, v) in itertools.combinations_with_replacement(list(zip(PAIRS, p)), 2):
        k = len(set(e) & set(f))
        assert dot(u, v)/N2 == {2: F(1), 1: F(-1, 4), 0: F(1, 6)}[k]
    assert all(sum(v[i]*v[j] for v in p)/N2 == F(15, 9)*P[i][j] for i in range(10) for j in range(10))
    print('exact A: inner products 1, -1/4, 1/6; sum of t t^T is 5/3 times the projection P')
def partB():
    x = [F(((7*k*k+3*k+1) % 11)-5, 3) for k in range(45)]
    Q = mul(mul(P, Kmat(x)), P)
    A = [[Q[i][j]+int(i == j) for j in range(10)] for i in range(10)]
    At = [list(r) for r in zip(*A)]
    X = list(zip(*solve(A, [list(r) for r in zip(*p)]))); Y = list(zip(*solve(At, [list(r) for r in zip(*p)])))
    # d<t,A^{-1}t> = -<A^{-T}t, dQ A^{-1}t>
    J = [[-(y[i]*z[j]-y[j]*z[i])/N2 for i, j in IU] for z, y in zip(X, Y)]
    q = 1000003; r, piv = rank_mod(J, q)
    print('exact B: rank of the Jacobian modulo', q, 'is', r, 'with the minor on index pairs', [IU[c] for c in piv])
    kap = [1/(dot(v, z)/N2) for v, z in zip(p, X)]
    print('         kappa there, from', float(min(kap)), 'to', float(max(kap)))
    assert r == 15 and len(set(kap)) == 15
def partC(data):
    x = [F(a, data['den']) for a in data['num']]; cols = data['cols']
    G, J = quad(x); Js = [[r[c] for c in cols] for r in J]
    Ji = solve(Js, [[F(int(i == j)) for j in range(15)] for i in range(15)])
    beta2 = sum(y*y for r in Ji for y in r); beta = F(int(float(beta2)**.5)+1); assert beta*beta >= beta2
    r = [1-a for a in G]; eta2 = dot(mv(Ji, r), mv(Ji, r)); rho = F(1, 10**8)
    # Euclidean norms, with |J^-1| bounded by the Frobenius norm; the quadratic part of G along x is at most 2|x|^2 in each
    # coordinate, because |Q t|^2 <= (sum of K_ij^2 over all i, j)/2 = |x|^2 for antisymmetric K; sqrt(15) < 4
    assert eta2 <= (rho/2)**2 and beta*4*2*rho*rho <= rho/2 and beta*4*4*rho <= F(1, 2)
    print('exact C: |Q t|^2 = 1 on all 15 circles has a solution within', float(rho), 'of the rational K0; |J^-1| <=', beta, '; residual step',
          '%.1e' % float(eta2)**.5)
def partD():
    match = {(0, 1), (2, 3), (4, 5)}
    for signs in itertools.product((1, -1), repeat=12):
        n = dict(zip([e for e in PAIRS if e not in match], signs))
        if all(sum(v for e, v in n.items() if a in e) == 0 for a in range(6)): break
    else: raise SystemExit('none')
    vec = [sum(n[e]*v[i] for e, v in zip(PAIRS, p) if e in n) for i in range(10)]
    vals = [dot(vec, v)**2/(dot(vec, vec)*N2) for v in p]
    print('exact D: weighting', n); print('         (n.t)^2 on the 15 circles:', *vals)
    assert max(vals) == F(5, 36) and sorted(vals)[:4] == [0, 0, 0, F(5, 36)]
def partE():
    # coupling matrix, Hessian 3I - diag(s) C diag(s) of the energy at the binary state s
    C = [[0]*10 for _ in range(10)]
    for j in range(1, 10): C[0][j] = C[j][0] = 1
    cells = list(itertools.product(range(3), repeat=2))
    for a, b in itertools.combinations(cells, 2):
        C[g(*a)][g(*b)] = C[g(*b)][g(*a)] = 1 if a[0] == b[0] or a[1] == b[1] else -1
    assert all(mv(C, s) == [3*x for x in s] for s in S) and mul(C, C) == [[9*int(i == j) for j in range(10)] for i in range(10)]
    H = [[F(sum(3*int(i == j)-s[i]*s[j]*C[i][j] for s in S), 6) for j in range(10)] for i in range(10)]
    assert H == [[F(10, 3)*x for x in r] for r in P]
    print('exact E: the mean over the six states of the Hessian of the energy is 10/3 times the projection P')
def find():
    import numpy as np
    pf = np.array([[float(a) for a in v] for v in p])/float(N2)**.5; Pf = np.eye(10)-.1
    rng = np.random.default_rng(1); x = rng.normal(size=45)
    I, Jx = np.array(IU).T
    def GJ(x):
        K = np.zeros((10, 10)); K[I, Jx] = x; K -= K.T; W = (Pf@K@Pf@pf.T).T
        return (W*W).sum(1), 2*(W[:, I]*pf[:, Jx]-W[:, Jx]*pf[:, I])
    for _ in range(200):
        G, J = GJ(x); d = np.linalg.lstsq(J, 1-G, rcond=None)[0]; x = x+d*min(1, .5/np.linalg.norm(d))
    G, J = GJ(x); assert abs(G-1).max() < 1e-12
    cols = []; R = J.copy()                       # greedy pivoted columns
    for _ in range(15):
        c = int((R**2).sum(0).argmax()); cols.append(c); u = R[:, c]/np.linalg.norm(R[:, c]); R = R-np.outer(u, u@R)
    den = 10**14
    return {'num': [round(float(a)*den) for a in x], 'den': den, 'cols': cols}
f = HERE/'equal_point.json'
if '--find' in sys.argv: f.write_text(json.dumps(find())+'\n')
partA(); partB(); partC(json.loads(f.read_text())); partD(); partE(); print('all assertions passed')
