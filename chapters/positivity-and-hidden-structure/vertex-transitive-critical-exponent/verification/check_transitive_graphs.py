"""Exact check of the theorem on finite vertex-transitive graphs, on 27 named graphs.
q* > 1 is strict negative type: the integer matrix d(x,z)+d(y,z)-d(x,y), x,y != z, is positive definite.
A graph is refuted by its first nonpositive pivot, in exact rational arithmetic.
Domain: the Petersen, Coxeter, Tutte-Coxeter, dodecahedral and icosahedral graphs, and line graphs and complements of some;
generalised Petersen graphs GP(n,k) with k^2 = +-1 mod n and n <= 13; L(K_6) and its complement; the Petersen graph and K_4 with
each vertex replaced by a triangle (cliques and a perfect matching); complete graphs and cycles as controls.
Transitivity is verified for each graph by isomorphism search."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher


def strict(G):
    V = list(G); d = dict(nx.all_pairs_shortest_path_length(G)); z, W = V[0], V[1:]
    M = [[F(d[x][z] + d[y][z] - d[x][y]) for y in W] for x in W]
    for k in range(len(W)):
        if M[k][k] <= 0: return False
        for i in range(k + 1, len(W)):
            if M[i][k]:
                f = M[i][k] / M[k][k]
                for j in range(k, len(W)): M[i][j] -= f * M[k][j]
    return True


def transitive(G):
    H = nx.convert_node_labels_to_integers(G); K = H.copy()
    nx.set_node_attributes(H, {v: v == 0 for v in H}, 'r')
    for w in K:
        nx.set_node_attributes(K, {v: v == w for v in K}, 'r')
        if not GraphMatcher(H, K, node_match=lambda a, b: a['r'] == b['r']).is_isomorphic(): return False
    return True


def gp(n, k):
    G = nx.Graph()
    for i in range(n): G.add_edges_from([(('o', i), ('o', (i + 1) % n)), (('o', i), ('i', i)), (('i', i), ('i', (i + k) % n))])
    return G


def coxeter():                        # triples of Z_7 that are not lines of the Fano plane, adjacent if disjoint
    T = [frozenset(c) for c in combinations(range(7), 3) if not any(set(c) == {i, (i + 1) % 7, (i + 3) % 7} for i in range(7))]
    return nx.Graph([(a, b) for a, b in combinations(T, 2) if not a & b])


def truncate(G):                      # vertex -> clique on its darts
    T = nx.Graph([((u, v), (v, u)) for u, v in G.edges()])
    for v in G: T.add_edges_from(combinations([(v, w) for w in G[v]], 2))
    return T


P, L6, C = nx.petersen_graph(), nx.line_graph(nx.complete_graph(6)), coxeter()
fam = {'Petersen': P, 'co-Petersen': nx.complement(P), 'line graph of Petersen': nx.line_graph(P), 'L(K6)': L6, 'co-L(K6)': nx.complement(L6),
       'Coxeter': C, 'line graph of Coxeter': nx.line_graph(C), 'Tutte-Coxeter': nx.LCF_graph(30, [-13, -9, 7, -7, 9, 13], 5),
       'dodecahedron': nx.dodecahedral_graph(), 'icosahedron': nx.icosahedral_graph(), 'truncated Petersen': truncate(P),
       'truncated K4': truncate(nx.complete_graph(4))}
for n in range(3, 14):
    for k in range(1, (n + 1) // 2):
        if gcd(n, k) == 1 and k * k % n in (1, n - 1) and (n, k) != (5, 2):   # GP(5,2) is the Petersen graph
            fam[f'GP({n},{k})'] = gp(n, k)
bad = 0
for name, G in fam.items():
    t = transitive(G); s = strict(G); deg = len(G[next(iter(G))])
    bad += not t or s != (deg == len(G) - 1 or (deg == 2 and len(G) % 2 == 1))
    print(f'{name:24} n={len(G):3} degree={deg} transitive={t} strict negative type={s}')
ctrl = all(strict(nx.complete_graph(n)) for n in range(2, 14)) and all(strict(nx.cycle_graph(n)) == (n % 2 == 1) for n in range(4, 14))
print('controls:', ctrl, '| graphs:', len(fam), '| exceptions to the theorem:', bad)
