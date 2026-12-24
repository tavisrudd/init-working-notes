"""Exact checks of the examples, the criterion for small matrices and the counts for small games.  No proof uses them.

 examples : the 1 x 2 game and matching pennies, all solutions by substitution, and the root count of their eliminants.
 matrices : x_i(Mx+q)_i = mu_i.  For P_0-matrices of size 2 and 3 a Groebner basis and Sturm sequences count complex and real solutions.
            For matrices with a negative principal minor: two solutions in one orthant and a solution that is not real, for one q and mu.
 games    : the sign vectors that occur among the solutions, for matrix games and for games on graphs, from the space V = p+L.
            For nondegenerate data each of the 2^K sign vectors gets a certificate: a rational point of V with these signs (then a solution exists), or a
            complementary vector w of L in the closed cell with B(p,w) <= 0 (then none exists).  Both are re-checked when found.
            For degenerate data a sign vector without such a w is counted as occurring, by the criterion of the theorem on occupied cells.
The program stops with an error if a check fails.  Usage: uv run --no-project --with sympy python check_small_cases.py
"""
import itertools
import random
from fractions import Fraction as Q
from math import comb, prod

import sympy as sp

R = random.Random(20261223)
sign = lambda v: (v > 0) - (v < 0)


def solve(rows, rhs, n):
    """One solution of rows*x = rhs (or None) and a basis of the kernel."""
    M = [list(map(Q, r)) + [Q(b)] for r, b in zip(rows, rhs)]
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        M[r] = [v / M[r][c] for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                M[i] = [a - M[i][c] * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    ker = []
    for f in (c for c in range(n) if c not in piv):
        v = [Q(0)] * n
        v[f] = Q(1)
        for row, c in zip(M, piv):
            v[c] = -row[f]
        ker.append(v)
    if any(row[n] for row in M[r:]):
        return None, ker
    x = [Q(0)] * n
    for row, c in zip(M, piv):
        x[c] = row[n]
    return x, ker


def census(p, basis):
    """Occupied sign vectors for p + L, L isotropic with the given basis; coordinates 0..K-1 are x, K..2K-1 are y."""
    K = len(basis)
    comb_ = lambda t: [sum((a * b[c] for a, b in zip(t, basis)), Q(0)) for c in range(2 * K)]
    B = lambda v, w: sum(v[k] * w[k + K] + v[k + K] * w[k] for k in range(K))
    assert all(B(b, c) == 0 for b in basis for c in basis)
    occupied, feasible, degenerate, refuters = set(), 0, False, set()
    for I in itertools.product((0, 1), repeat=K):                    # I[k] = 1: x_k = 0, otherwise y_k = 0
        zero = [k + K * (not I[k]) for k in range(K)]
        free = [k + K * I[k] for k in range(K)]
        rows = [[b[c] for b in basis] for c in zero]
        t, ker = solve(rows, [-p[c] for c in zero], K)
        if not ker:
            feasible += 1
            z = [a + b for a, b in zip(p, comb_(t))]
            if any(z[c] == 0 for c in free):
                degenerate = True
                continue
            s = tuple(sign(z[c]) for c in free)
            u, eps = comb_(solve(rows, s, K)[0]), Q(1)
            while any(sign(z[c] + eps * u[c]) != s[c % K] for c in range(2 * K)):
                eps /= 2
            w = [a + eps * b for a, b in zip(z, u)]
            assert all(sign(w[k]) == sign(w[k + K]) == s[k] for k in range(K)) and s not in occupied
            occupied.add(s)
        else:
            degenerate |= t is not None
            span = [comb_(v) for v in ker]
            for Z in itertools.combinations(free, len(ker) - 1):     # vectors of minimal support in L cap C_I
                _, k2 = solve([[v[c] for v in span] for c in Z] or [[0] * len(ker)], [0] * max(1, len(Z)), len(ker))
                if len(k2) != 1:
                    continue
                w = [sum((a * v[c] for a, v in zip(k2[0], span)), Q(0)) for c in range(2 * K)]
                assert any(w) and all(w[k] * w[k + K] == 0 for k in range(K))
                b = B(p, w)
                for e in (1, -1):
                    if e * b <= 0:
                        refuters.add(tuple(e * (sign(w[k]) + sign(w[k + K])) for k in range(K)))
    empty = {s for s in itertools.product((-1, 1), repeat=K) if any(all(a in (0, c) for a, c in zip(r, s)) for r in refuters)}
    assert not occupied & empty
    if not degenerate:
        assert len(occupied) == feasible and len(occupied) + len(empty) == 2 ** K
    return 2 ** K - len(empty), feasible, degenerate


def graph_game(actions, edges, bound=999):
    """The space V for zero-sum games with random integer payoffs on the edges."""
    n, K = len(actions), sum(actions)
    off = [sum(actions[:i]) for i in range(n)]
    A = [[0] * K for _ in range(K)]
    for i, j in edges:
        for a in range(actions[i]):
            for b in range(actions[j]):
                v = R.randint(-bound, bound)
                A[off[i] + a][off[j] + b], A[off[j] + b][off[i] + a] = v, -v
    owner = [i for i in range(n) for _ in range(actions[i])]
    point = lambda x, al: [Q(v) for v in x] + [Q(al[owner[c]] - sum(A[c][k] * x[k] for k in range(K))) for c in range(K)]
    p = point([int(c in off) for c in range(K)], [0] * n)
    basis = []
    for c in range(K):
        if c not in off:
            basis.append(point([int(k == c) - int(k == off[owner[c]]) for k in range(K)], [0] * n))
    basis += [point([0] * K, [int(i == j) for j in range(n)]) for i in range(n)]
    return p, basis, A


def matchable(r, edges):
    i = next((k for k, v in enumerate(r) if v), None)
    if i is None:
        return True
    for e in edges:
        if i in e and r[e[0] + e[1] - i]:
            s = list(r)
            s[i] -= 1
            s[e[0] + e[1] - i] -= 1
            if matchable(s, edges):
                return True
    return False


def predicted(actions, edges):
    return sum(prod(comb(a, k + 1) for a, k in zip(actions, r))
               for r in itertools.product(*map(range, actions)) if matchable(r, edges))


def conditions(A):
    """(G1) and (G2) of the theorem on matrix games, by linear algebra on each submatrix."""
    m, n = len(A), len(A[0])
    subsets = lambda k: [S for r in range(1, k + 1) for S in itertools.combinations(range(k), r)]
    g1 = g2 = True
    for S in subsets(m):
        for T in subsets(n):
            y, ky = solve([[A[i][j] for j in T] + [-1] for i in S] + [[1] * len(T) + [0]], [0] * len(S) + [1], len(T) + 1)
            x, _ = solve([[A[i][j] for i in S] + [-1] for j in T] + [[1] * len(S) + [0]], [0] * len(T) + [1], len(S) + 1)
            if len(S) == len(T):
                g1 &= not ky
            else:
                g2 &= x is None or y is None
    return g1, g2


# examples
for beta, y in ((Q(-1, 3), (Q(2, 3), Q(1, 3))), (Q(2, 3), (Q(-1, 3), Q(4, 3)))):
    assert y[0] * -beta == Q(2, 9) and y[1] * (1 - beta) == Q(4, 9) and sum(y) == 1
t, s, u = sp.symbols('t sigma u')
w2 = 1 + 4 * t ** 2                                                  # u = 1 - sigma^2, rho = 2 t sigma/u
assert sp.expand(sp.numer(sp.together(u * (1 - 4 * t ** 2 * (1 - u) / u ** 2) + 4 * t ** 2)) - (u ** 2 + 8 * t ** 2 * u - 4 * t ** 2)) == 0
W = sp.symbols('w')
for e in (1, -1):
    root = -4 * t ** 2 + 2 * e * t * W
    assert sp.expand(root ** 2 + 8 * t ** 2 * root - 4 * t ** 2).subs(W ** 2, w2).expand() == 0
    assert sp.expand(1 - root - W * (W - 2 * e * t)).subs(W ** 2, w2).expand() == 0
r = sp.sqrt(sp.Rational(5, 8))
for sg, rh in ((0, 0), (r, 2 * r), (-r, -2 * r), (2 * r, -r), (-2 * r, r)):
    assert sp.simplify(sp.Rational(3, 4) * sg - rh * (1 - sg ** 2)) == 0 == sp.simplify(-sp.Rational(3, 4) * rh - sg * (1 - rh ** 2))
f = sp.Poly(sp.symbols('v') ** 3 + sp.symbols('v') - 1)
assert f.count_roots() == 1 and f.is_sqf
print('examples: 1 x 2 game and matching pennies confirmed; w^3+w=1 has one real root')

# matrices
X, T_ = sp.symbols('x0:3'), sp.Symbol('T')


def minors(M):
    n = len(M)
    return [sp.Matrix(M).extract(list(J), list(J)).det() for k in range(1, n + 1) for J in itertools.combinations(range(n), k)]


def count(M, q, mu):
    """Numbers of complex and real solutions, by a separating linear form."""
    n = len(M)
    F = [sp.expand(X[i] * (sum(M[i][j] * X[j] for j in range(n)) + q[i]) - mu[i]) for i in range(n)]
    G = sp.groebner(F + [T_ - sum((1, 3, 11)[i] * X[i] for i in range(n))], *X[:n], T_, order='lex')
    if G.exprs == [1]:
        return 0, 0
    g = sp.Poly(G.exprs[-1], T_)
    assert g.is_sqf and [sp.Poly(h, *X[:n]).total_degree() for h in G.exprs[:-1]] == [1] * n
    return g.degree(), g.count_roots()


nonzero = lambda k: R.choice((-1, 1)) * R.randint(1, k)
tally = {}
for n, want in ((2, 12), (3, 12)):
    done = 0
    while done < want:
        M = [[R.randint(-3, 3) for _ in range(n)] for _ in range(n)]
        d = minors(M)
        if min(d) < 0 or (done % 2 == 0) != (min(d) == 0):            # half of them with a zero minor, half P-matrices
            continue
        c = count(M, [nonzero(9) for _ in range(n)], [R.randint(1, 9) for _ in range(n)])
        assert c[0] == c[1] <= 2 ** n and (min(d) == 0 or c[0] == 2 ** n)
        key = (n, bool(min(d) > 0), int(c[0]))
        tally[key] = tally.get(key, 0) + 1
        done += 1
for (n, P, c), k in sorted(tally.items()):
    print(f'matrices: size {n}, {"P-matrix" if P else "P_0-matrix with a zero minor"}: {c} complex solutions, all real, in {k} cases')
assert count([[1, 3, 0], [3, 1, 0], [0, 0, 1]], [1, -2, 3], [1, 2, 1]) == (8, 4)
print('matrices: [[1,3,0],[3,1,0],[0,0,1]] with q = (1,-2,3), mu = (1,2,1): 8 complex solutions, 4 of them real')
done = 0
while done < 30:
    n = R.choice((2, 3))
    M = [[R.randint(-5, 5) for _ in range(n)] for _ in range(n)]
    if min(minors(M)) >= 0:
        continue
    for _ in range(100000):
        v = [R.randint(-40, 40) for _ in range(n)]
        e = [sum(a * b for a, b in zip(row, v)) for row in M]
        if all(a * b < 0 for a, b in zip(v, e)):
            break
    else:
        continue
    x, y = [abs(a) for a in v], [abs(a) for a in e]
    q = [y[i] - sum(M[i][j] * x[j] for j in range(n)) for i in range(n)]
    val = lambda z: [z[i] * (sum(M[i][j] * z[j] for j in range(n)) + q[i]) for i in range(n)]
    a, b = [i + Q(j, 2) for i, j in zip(x, v)], [i - Q(j, 2) for i, j in zip(x, v)]
    assert val(a) == val(b) and min(val(a) + a + b) > 0
    assert all(x[k] * e[k] + y[k] * v[k] == 0 and x[k] * y[k] - Q(v[k] * e[k], 4) > 0 for k in range(n))
    done += 1
print(f'matrices: {done} with a negative minor: two solutions in the positive orthant, and one that is not real')

# matrix games
for m, n, trials in ((1, 2, 40), (2, 2, 150), (2, 3, 60)):
    top, tab = comb(m + n, n) - 1, {}
    for _ in range(trials):
        p, basis, A = graph_game((m, n), [(0, 1)], 2)
        N, feasible, _ = census(p, basis)
        g1, g2 = conditions([row[m:] for row in A[:m]])
        assert N <= feasible <= top and (feasible == top) == g1 and (N == top) == (g1 and g2)
        tab[N] = tab.get(N, 0) + 1
    print(f'matrix games {m} x {n}, entries in [-2,2]: bound {top}; numbers of solutions', dict(sorted(tab.items())))

# games on graphs
complete = lambda n: list(itertools.combinations(range(n), 2))
path = lambda n: [(i, i + 1) for i in range(n - 1)]
for name, actions, edges, want in (
        ('path, 3 players', (2,) * 3, path(3), 12), ('path, 4 players', (2,) * 4, path(4), 29),
        ('star, 4 players', (2,) * 4, [(0, 1), (0, 2), (0, 3)], 28),
        ('complete, 3 players', (2,) * 3, complete(3), 14), ('complete, 4 players', (2,) * 4, complete(4), 41),
        ('edge', (2, 3), [(0, 1)], 9), ('triangle', (2, 2, 3), complete(3), 28), ('path, middle first', (3, 2, 2), [(0, 1), (0, 2)], 25)):
    N, _, degenerate = census(*graph_game(actions, edges)[:2])
    assert not degenerate and N == predicted(actions, edges) == want
    print(f'graph games: {name}, actions {actions}: {N} solutions, as predicted')
print('all checks passed')
