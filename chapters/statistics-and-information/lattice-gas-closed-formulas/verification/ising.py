"""Numbers of complex solutions of the inverse Ising problem on small graphs, by Groebner bases.

For a graph with n vertices the program solves s Z = 1, s z_v dZ/dz_v = p_v for (s, z), where
Z is the Ising polynomial with couplings J, over the field with 1000003 elements. J and p are
pseudorandom with a fixed seed. Singular gives the number of solutions with multiplicity.
Each number is computed for two data sets. If they differ, three more are taken and the largest
value is kept, since special data can only lose solutions. A count modulo one prime at random data is
evidence for the number at generic complex data, not proof.
For the strong-coupling limit, Z is replaced by the sum of the monomials of the up-closed sets of an acyclic
orientation, and the counts are added over all acyclic orientations.

Domain: all connected graphs with 2 to 5 vertices; the ring with 6 vertices; two vertices joined
to four others, with and without the edge between the two.

Replay: nix shell nixpkgs#singular --command uv run --no-project --with networkx==3.6.1 python ising.py
The output must equal ising.txt. It was made with Singular 4.4.1.
"""
from itertools import permutations, product
from math import factorial, prod
import random
import subprocess

import networkx as nx

PRIME = 1000003
rng = random.Random(20261223)
repeated = 0


def solutions(terms, n):
    """One count, for the polynomial with the given (state, coefficient) pairs."""
    names = [f'x({i})' for i in range(1, n + 1)]
    z = '+'.join('*'.join([str(c)] + [names[i] for i in range(n) if s[i]]) for s, c in terms)
    lines = [f'ring r={PRIME},(s,x(1..{n})),dp;', f'poly Z={z};', 'ideal I=s*Z-1;']
    lines += [f'I=I,s*{x}*diff(Z,{x})-{rng.randrange(2, PRIME - 1)};' for x in names]
    lines += ['ideal g=std(I);', 'print(vdim(g));', 'quit;']
    run = subprocess.run(['Singular', '-q'], input='\n'.join(lines) + '\n', capture_output=True, text=True, check=True)
    return int(run.stdout.split()[-1])


def count(make, n):
    global repeated
    first, second = solutions(make(), n), solutions(make(), n)
    if first == second:
        return first
    repeated += 1
    return max([first, second] + [solutions(make(), n) for _ in range(3)])


def ising(graph):
    vertices = sorted(graph)
    n, where = len(vertices), {v: i for i, v in enumerate(vertices)}

    def make():
        coupling = {e: rng.randrange(2, PRIME - 1) for e in sorted(graph.edges())}
        return [(s, prod((j for (u, v), j in coupling.items() if s[where[u]] != s[where[v]]), start=1) % PRIME)
                for s in product((0, 1), repeat=n)]
    return count(make, n)


def orientations(graph):
    """The acyclic orientations, as relations of the partial order on 0..n-1."""
    vertices = sorted(graph)
    edges = [(vertices.index(a), vertices.index(b)) for a, b in sorted(graph.edges())]
    for flips in product((0, 1), repeat=len(edges)):
        d = nx.DiGraph()
        d.add_nodes_from(range(len(vertices)))
        d.add_edges_from(e if keep else e[::-1] for e, keep in zip(edges, flips))
        if nx.is_directed_acyclic_graph(d):
            yield sorted(nx.transitive_closure_dag(d).edges())


orders = {}


def chamber(n, relations):
    key = n, min(tuple(sorted((q[a], q[b]) for a, b in relations)) for q in permutations(range(n)))
    if key not in orders:
        terms = [(s, 1) for s in product((0, 1), repeat=n) if all(s[a] <= s[b] for a, b in key[1])]
        orders[key] = count(lambda: terms, n)
    return orders[key]


def complete(graph):
    return graph.number_of_edges() == len(graph) * (len(graph) - 1) // 2


rows = []
for g in nx.graph_atlas_g():
    if 2 <= len(g) <= 5 and nx.is_connected(g):
        relations = list(orientations(g))
        rows.append((g, len(relations), sum(chamber(len(g), r) for r in relations), ising(g)))


def lookup(h):
    return next(d for g, _, _, d in rows if nx.is_isomorphic(g, h))


def look(h):
    return next((a, s, d) for g, a, s, d in rows if nx.is_isomorphic(g, h))


def book(m, edge):
    g = nx.complete_bipartite_graph(2, m)
    if edge:
        g.add_edge(0, 1)
    return g


blocks = {g: [g.subgraph(b) for b in nx.biconnected_components(g)] for g, _, _, _ in rows}
print('connected graphs with 2 to 5 vertices:', len(rows))
print('a <= sum over orientations <= D <= n!:',
      sum(not a <= s <= d <= factorial(len(g)) for g, a, s, d in rows), 'exceptions')
print('D = a exactly if every block is complete:',
      sum((d == a) != all(complete(b) for b in blocks[g]) for g, a, s, d in rows), 'exceptions')
print('D = n! exactly for complete graphs:',
      sum((d == factorial(len(g))) != complete(g) for g, a, s, d in rows), 'exceptions')
print('D is the product over the blocks:',
      sum(d != prod(lookup(b) for b in blocks[g]) for g, a, s, d in rows), 'exceptions')
print('rings with 3 to 6 vertices, D:', *[ising(nx.cycle_graph(n)) for n in range(3, 7)])
print('two vertices joined to m others, m = 1 to 4, D:', *[ising(book(m, False)) for m in range(1, 5)])
print('the same with the edge between the two, D:', *[ising(book(m, True)) for m in range(1, 5)])
print('four-cycle, (a, sum over orientations, D):', *look(nx.cycle_graph(4)))
print('K_4 minus an edge, (a, sum over orientations, D):', *look(book(2, True)))
print('counts that needed further data:', repeated)
