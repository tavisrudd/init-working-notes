"""Exact checks on Cayley graphs, with integers and Fractions. For a finite graph q* > 1 is equivalent to strict negative type,
that is, to positive definiteness of the integer matrix d(x,z)+d(y,z)-d(x,y) on the vertices other than z.
1. All symmetric generating sets of 17 groups of order at most 12, and all connected circulant graphs with 3 to 15 vertices:
   strict negative type occurs exactly for complete graphs and odd cycles.
2. The generating sets {a,b,c,a^-1 b,a^-1 c} of F_3 and {s,t,st} of Z/2 * Z, with inverses: every edge at 1 lies in a translate
   of the diamond, the translates through 1 meet only in 1, and the ball of radius 3 has only diamonds and subgraphs of
   diamonds as blocks."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import networkx as nx


def strict(G):
    V = list(G); d = dict(nx.all_pairs_shortest_path_length(G)); z = V[0]; W = V[1:]
    M = [[F(d[x][z] + d[y][z] - d[x][y]) for y in W] for x in W]
    for k in range(len(W)):                       # Gaussian elimination: all pivots positive
        if M[k][k] <= 0: return False
        for i in range(k + 1, len(W)):
            f = M[i][k] / M[k][k]
            for j in range(k, len(W)): M[i][j] -= f * M[k][j]
    return True


def cyc(*ns):                                     # product of cyclic groups
    E = list(product(*[range(n) for n in ns]))
    return E, lambda a, b: tuple((x + y) % n for x, y, n in zip(a, b, ns))


def dihedral(n):
    E = [(i, e) for i in range(n) for e in (0, 1)]
    return E, lambda a, b: ((a[0] + (-1) ** a[1] * b[0]) % n, (a[1] + b[1]) % 2)


def quaternion():                                 # i^a j^e with j^2 = i^2, j i = i^-1 j
    E = [(i, e) for i in range(4) for e in (0, 1)]
    return E, lambda a, b: ((a[0] + (-1) ** a[1] * b[0] + 2 * a[1] * b[1]) % 4, (a[1] + b[1]) % 2)


def alt4():
    E = [p for p in permutations(range(4)) if sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)) % 2 == 0]
    return E, lambda p, q: tuple(p[q[i]] for i in range(4))


groups = {'Z2': cyc(2), 'Z3': cyc(3), 'Z4': cyc(4), 'Z2^2': cyc(2, 2), 'Z5': cyc(5), 'Z6': cyc(6), 'S3': dihedral(3), 'Z7': cyc(7),
          'Z8': cyc(8), 'Z4xZ2': cyc(4, 2), 'Z2^3': cyc(2, 2, 2), 'D4': dihedral(4), 'Q8': quaternion(), 'Z9': cyc(9),
          'Z3^2': cyc(3, 3), 'D5': dihedral(5), 'A4': alt4()}
for name, (E, m) in groups.items():
    e = next(x for x in E if all(m(x, y) == y for y in E)); inv = {x: next(y for y in E if m(x, y) == e) for x in E}
    orb = sorted({tuple(sorted((x, inv[x]))) for x in E if x != e}); tot = bad = wrong = 0
    for k in range(1, len(orb) + 1):
        for c in combinations(orb, k):
            S = set().union(*c); G = nx.Graph([(x, m(x, s)) for x in E for s in S])
            if len(G) == len(E) and nx.is_connected(G):
                n = len(E); D = G.degree(e); g = strict(G); tot += 1; bad += not g
                wrong += g != (D == n - 1 or (D == 2 and n % 2 == 1))
    print(f'{name:6} order {len(E)}: {tot} generating sets, {bad} not of strict negative type, {wrong} exceptions')

wrong = tested = 0
for n in range(3, 16):
    for k in range(1, n // 2 + 1):
        for c in combinations(range(1, n // 2 + 1), k):
            G = nx.Graph([(x, (x + s) % n) for x in range(n) for s in c])
            if not nx.is_connected(G): continue
            tested += 1; deg = G.degree(0); wrong += strict(G) != (deg == n - 1 or (deg == 2 and n % 2 == 1))
print('circulant graphs, 3..15 vertices:', tested, 'tested,', wrong, 'exceptions')


def red(w, inv2):                                 # reduced words; letters in inv2 are involutions
    out = []
    for x, s in w:
        if out and out[-1][0] == x and (x in inv2 or out[-1][1] == -s): out.pop()
        else: out.append((x, 1 if x in inv2 else s))
    return tuple(out)


def invw(w): return tuple((x, -s) for x, s in reversed(w))


def test(name, phi, inv2):
    H = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]  # diamond, middle edge 01
    mul = lambda u, v: red(u + v, inv2)
    S = {red(mul(invw(phi[i]), phi[j]), inv2) for i, j in H}; S |= {red(invw(s), inv2) for s in S}
    T = {frozenset(mul(red(invw(p), inv2), r) for r in phi) for p in phi}
    local = S | {()} <= set().union(*T) and all(A & B == {()} for A, B in combinations(T, 2))
    ball = {()}
    for _ in range(3): ball |= {mul(g, s) for g in ball for s in S}
    G = nx.Graph([(g, mul(g, s)) for g in ball for s in S if mul(g, s) in ball])
    D = nx.Graph(H); types = set()
    for B in nx.biconnected_components(G):
        K = G.subgraph(B); sub = len(K) <= 4 and any(nx.is_isomorphic(K, D.subgraph(c)) for c in combinations(range(4), len(K)))
        types.add((len(K), K.number_of_edges(), sub))
    print(name, '|S| =', len(S), 'translates at 1:', len(T), 'tree-like at 1:', local,
          'blocks (vertices, edges, inside a diamond):', sorted(types))


a, b, c = (('a', 1),), (('b', 1),), (('c', 1),)
test('F_3    ', [(), a, b, c], set())
s, t = (('s', 1),), (('t', 1),)
test('Z2 * Z ', [(), s, t, s + t], {'s'})
