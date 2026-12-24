"""Exact checks for the section on triangle-free strongly regular graphs. Standard library, a few seconds. No proof uses them.
  1. The matrix of the full stars, S_k = (k^2+k) I + 2k A + mu A_2, and the decomposition of the kernel, on K_{3,3}, K_{4,4}, the Petersen
     and the Clebsch graph and on the graph (77,16,0,4), built from the 77 hexads of the Steiner system S(3,6,22).
  2. For all k <= 200 and mu <= k: k^2 > 4 k_2 exactly if mu >= 4 or k = mu = 3, and then r_- <= mu/(2k).
  3. Graph (77,16,0,4): the matrix S of the pairs at distance 2 with their four common neighbours, at a = 2 and a = 9/5, against
     60(a^2+2) I + 30a A + (a^2+6) A_2; the weights of K_r at rational a in and next to [sqrt 3, 2].
Run: python3 -B check_triangle_free.py"""
from fractions import Fraction as F
from itertools import combinations


def graph(n, edge):
    return [{j for j in range(n) if j != i and edge(i, j)} for i in range(n)]


def collect(n, vectors):
    """sum of h h^T over sparse vectors h"""
    S = [[0] * n for _ in range(n)]
    for h in vectors:
        for u, x in h:
            for w, y in h:
                S[u][w] += x * y
    return S


def equals(S, adj, i, a, a2):
    n = len(adj)
    return all(S[u][w] == (i if u == w else a if w in adj[u] else a2) for u in range(n) for w in range(n))


code = [0]
for i in range(12):
    g = 0b101011100011 << i                    # binary Golay code of length 23, then a parity position
    g = g << 1 | bin(g).count("1") % 2
    code += [c ^ g for c in code]
hexads = [w >> 2 for w in code if bin(w).count("1") == 8 and w & 3 == 3]
assert len(hexads) == 77
pairs = list(combinations(range(5), 2))
graphs = {
    'K_{3,3}': graph(6, lambda i, j: (i - j) % 2),
    'K_{4,4}': graph(8, lambda i, j: (i - j) % 2),
    'Petersen': graph(10, lambda i, j: not set(pairs[i]) & set(pairs[j])),
    'Clebsch': graph(16, lambda i, j: bin(i ^ j).count("1") == 1 or i ^ j == 15),
    '(77,16,0,4)': graph(77, lambda i, j: not hexads[i] & hexads[j])}
for name, adj in graphs.items():
    n, k = len(adj), len(adj[0])
    mu = len(adj[0] & adj[next(j for j in range(1, n) if j not in adj[0])])
    assert all(len(s) == k for s in adj)
    assert all(len(adj[x] & adj[y]) == (0 if y in adj[x] else mu) for x, y in combinations(range(n), 2))
    S = collect(n, ([(c, k)] + [(x, 1) for x in adj[c]] for c in range(n)))
    assert equals(S, adj, k * k + k, 2 * k, mu)
    k2 = F(k * (k - 1), mu)
    assert n == 1 + k + k2
    for m in range(1, 60):
        r = F(m, 60)
        z, y, x = r * r / mu, r * (1 - 2 * k * r / mu), 1 - k * r + k2 * r * r
        assert (z * (k * k + k) + y * k + x, 2 * k * z + y, mu * z) == (1, r, r * r)
    print('1', name, 'parameters', (n, k, 0, mu), 'star matrix and decomposition agree')

for k in range(2, 201):
    for mu in range(1, k + 1):
        big = k * mu > 4 * (k - 1)
        assert big == (mu >= 4 or k == mu == 3)
        if big:                                # r_- <= m := mu/(2k): p(m) <= 0, or m is at least the vertex k/(2 k_2)
            k2, m = F(k * (k - 1), mu), F(mu, 2 * k)
            assert k2 * m * m - k * m + 1 <= 0 or m >= k / (2 * k2)
print('2 the condition on k and mu, and r_- <= mu/(2k), for all k <= 200')

adj = graphs['(77,16,0,4)']
apart = [(x, y) for x, y in combinations(range(77), 2) if y not in adj[x]]
assert len(apart) == 2310
for a in (F(2), F(9, 5)):
    S = collect(77, ([(x, a), (y, a)] + [(u, 1) for u in adj[x] & adj[y]] for x, y in apart))
    assert equals(S, adj, 60 * (a * a + 2), 30 * a, a * a + 6)
for m in range(150, 230):
    a = F(m, 100)
    r = (a * a + 6) / (30 * a)
    s = r / (30 * a)
    rest = 1 - 60 * s * (a * a + 2)
    assert (60 * s * (a * a + 2) + rest, 30 * a * s, s * (a * a + 6)) == (1, r, r * r)
    assert (rest >= 0) == (3 <= a * a <= 4)
print('3 graph (77,16,0,4): matrix of the pairs with their common neighbours, and the weights for a in [3/2, 23/10)')
print('all checks passed')
