"""Numerical check (floating point, not a proof) of the network lemmas and of the information bound.

For random weighted graphs, paths, stars, grids, dumbbells and hub chains it tests
 1. the identity t = 2(1-1/n) - L r, with t_a = sum_b c_ab R_ab and r_a = (L^+)_aa;
 2. the lemma S(x,y) = sum_e c_e R_e |g_u - g_v| <= (2 log n + 5)/lambda_2 for all x, y, with g = L^+(e_x - e_y);
 3. on trees, S(x,y) = R(x,y);
 4. for pairs on a uniform path with the two-mode weights of Figure 1 of arXiv:2211.12868, the least mean number of samples allowed by the
    information bound, sup_h Var_D(h) / sum_e Q_e p_e (1-p_e) (h_u-h_v)^2, against (n-1)^2, 1/lambda(Q) and n^2/lambda(Q).
Usage: python check_lemmas.py (needs numpy); seconds; the output must equal check_lemmas.txt.
"""
import numpy as np

rng = np.random.default_rng(20261223)


def lap(n, E, c):
    L = np.zeros((n, n))
    for (u, v), w in zip(E, c):
        L[u, u] += w; L[v, v] += w; L[u, v] -= w; L[v, u] -= w
    return L


def grid(k):
    E = [(i * k + j, i * k + j + 1) for i in range(k) for j in range(k - 1)] + [(i * k + j, i * k + k + j) for i in range(k - 1) for j in range(k)]
    return k * k, E


def rand_graph(n, p):
    E = [(i, int(rng.integers(i))) for i in range(1, n)]
    E += [(i, j) for i in range(n) for j in range(i) if rng.random() < p and (i, j) not in E]
    return n, E


def dumbbell(k):
    E = [(i, j) for i in range(k) for j in range(i)] + [(k + i, k + j) for i in range(k) for j in range(i)] + [(0, k)]
    return 2 * k, E


def hubs(m, l):
    n, E = l + 1 + m * l, []
    for i in range(l):
        for j in range(m):
            a = l + 1 + i * m + j
            E += [(i, a), (i + 1, a)]
    return n, E


cases = [('path 60', 60, [(i, i + 1) for i in range(59)], True), ('star 60', 60, [(0, i) for i in range(1, 60)], True)]
for name, (n, E) in [('grid 9x9', grid(9)), ('grid 14x14', grid(14)), ('dumbbell 2x25', dumbbell(25)), ('hub chain 12,8', hubs(12, 8)), ('complete 40', (40, [(i, j) for i in range(40) for j in range(i)]))]:
    cases.append((name, n, E, False))
for k in range(6):
    n, E = rand_graph(int(rng.integers(20, 90)), [0, .02, .05, .1, .3, 0][k])
    cases.append((f'random {n},{len(E)}', n, E, len(E) == n - 1))
worst = 0
print('graph                weights    id. error  max S*lambda/(2 log n+5)  max S/R_max  (lemma: second number <= 1)')
for name, n, E, tree in cases:
    for wname, c in [('equal', np.ones(len(E))), ('spread', np.exp(rng.normal(0, 2.5, len(E))))]:
        L = lap(n, E, c)
        lam = np.linalg.eigvalsh(L)[1]
        P = np.linalg.pinv(L, rcond=1e-13, hermitian=True)
        r = np.diag(P)
        u, v = np.array(E).T
        Re = r[u] + r[v] - 2 * P[u, v]
        t = np.zeros(n)
        np.add.at(t, u, c * Re); np.add.at(t, v, c * Re)
        err = np.abs(t - (2 * (1 - 1 / n) - L @ r)).max()
        D = (P[u] - P[v])                       # rows: edges, columns: vertices
        S = np.zeros((n, n))
        for x in range(n):
            S[x] = (c * Re) @ np.abs(D[:, [x]] - D)
        R = r[:, None] + r[None] - 2 * P
        val = S.max() * lam / (2 * np.log(n) + 5)
        worst = max(worst, val)
        if tree:
            assert np.abs(S - R).max() < 1e-6 * R.max()
        print(f'{name:20s} {wname:8s} {'< 1e-6' if err < 1e-6 else 'LARGE':>10s} {val:14.3f} {S.max() / R.max():18.3f}{"   tree: S = R" if tree else ""}')
print(f'largest value of S*lambda/(2 log n + 5): {worst:.3f}')
print('two modes on a path, uniform pairs:   n   information bound   (n-1)^2   1/lambda   n^2/lambda')
for n in (8, 16, 32, 64, 128):
    d = np.array([2.0 ** -min(i, n - 1 - i) for i in range(n)]); d /= d.sum()
    E = [(i, i + 1) for i in range(n - 1)]
    q = np.full(n - 1, 1 / (n - 1))
    p = d[:-1] / (d[:-1] + d[1:])
    # sup_h Var_D(h)/sum k_e (dh)^2 : with dh = y, Var = y' G y
    F = np.cumsum(d)[:-1]
    G = np.minimum.outer(F, F) - np.outer(F, F)
    k = q * p * (1 - p)
    val = np.linalg.eigvalsh(G / np.sqrt(np.outer(k, k)))[-1]
    lam = 2 / (n - 1) * (1 - np.cos(np.pi / n))
    print(f'{n:40d} {val:14.1f} {(n-1)**2:12d} {1/lam:12.0f} {n*n/lam:14.0f}')
