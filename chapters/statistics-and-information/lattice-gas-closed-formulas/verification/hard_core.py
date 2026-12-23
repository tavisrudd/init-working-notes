"""Degrees of hard-core lattice gases on small graphs, by counting points over finite fields.

The degree of a gas with polynomial Z in n variables is (-1)^(n+1) times the Euler
characteristic of {Z = 0} in the torus. For each graph the program counts the points of
{Z = 0} with nonzero coordinates over the fields with q elements, for several primes q,
finds the polynomial N(q) of degree at most n through the first n + 1 counts, tests it at
the remaining primes, and takes N(1) for the Euler characteristic.
N(1) is the Euler characteristic when the count is this polynomial for all large q. The
program tests this at one or two further primes only, so the numbers are evidence, not proof.

Domain: all connected graphs with 1 to 5 vertices, the ring with 6 vertices, and the
complexes of all proper subsets of k points for k = 2 to 5. Nothing is random.

Replay: uv run --no-project --with networkx==3.6.1 --with numpy==2.5.5 python hard_core.py
The output must equal hard_core.txt.
"""
from fractions import Fraction
from itertools import combinations
from math import prod

import networkx as nx
import numpy as np

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]


def zeros(faces, n, q):
    """Points of the torus over F_q where the sum of the monomials of the faces vanishes."""
    # Write Z = A + zB with z the last variable, and count the patterns of (A, B).
    grid = np.meshgrid(*[np.arange(1, q, dtype=np.int64)] * (n - 1), indexing='ij') if n > 1 else []
    a = np.zeros([q - 1] * (n - 1), dtype=np.int64)
    b = a.copy()
    for face in faces:
        monomial = np.ones_like(a)
        for v in face:
            if v < n - 1:
                monomial = monomial * grid[v] % q
        if n - 1 in face:
            b = (b + monomial) % q
        else:
            a = (a + monomial) % q
    return int(((a != 0) & (b != 0)).sum() + (q - 1) * ((a == 0) & (b == 0)).sum())


def degree(faces, n):
    counts = [zeros(faces, n, q) for q in PRIMES]
    nodes = range(n + 1)

    def interpolated(x):
        return sum(counts[i] * prod((Fraction(x - PRIMES[j], PRIMES[i] - PRIMES[j]) for j in nodes if j != i),
                                    start=Fraction(1)) for i in nodes)

    tested = range(n + 1, len(PRIMES))
    assert len(tested) >= 1
    if any(interpolated(PRIMES[j]) != counts[j] for j in tested):
        raise SystemExit(f'not a polynomial count: {faces}')
    value = (-1) ** (n + 1) * interpolated(1)
    assert value.denominator == 1
    return int(value)


def independent_sets(graph):
    return [s for r in range(len(graph) + 1) for s in combinations(sorted(graph), r)
            if graph.subgraph(s).number_of_edges() == 0]


graphs = [g for g in nx.graph_atlas_g() if 1 <= len(g) <= 5 and nx.is_connected(g)]
wrong = dict(chordal=0, multipartite=0, separator=0, hole=0)
tested = dict(chordal=0, multipartite=0, separator=0, hole=0)
found = {}


def record(name, good):
    tested[name] += 1
    wrong[name] += not good


for g in graphs:
    found[g] = degree(independent_sets(g), len(g))


def lookup(h):
    """The degree of an induced subgraph; the product over components if it is not connected."""
    pieces = [h.subgraph(c) for c in nx.connected_components(h)]
    return prod(next(d for g, d in found.items() if nx.is_isomorphic(g, p)) for p in pieces)


for g, d in found.items():
    record('chordal', (d == 1) == nx.is_chordal(g))
    holes = [k for k in range(4, len(g) + 1) for s in combinations(g, k)
             if nx.is_connected(g.subgraph(s)) and all(x == 2 for _, x in g.subgraph(s).degree())]
    if holes:
        record('hole', d >= max(holes) // 2)
    co = nx.complement(g)
    parts = [len(c) for c in nx.connected_components(co)]
    if co.number_of_edges() == sum(a * (a - 1) // 2 for a in parts):
        record('multipartite', d == prod(parts) - sum(a - 1 for a in parts))
    for r in range(1, len(g)):
        for k in combinations(g, r):
            sides = list(nx.connected_components(g.subgraph(set(g) - set(k))))
            clique = g.subgraph(k).number_of_edges() == r * (r - 1) // 2
            if clique and len(sides) > 1:
                one = sides[0] | set(k)
                two = set(g) - sides[0]
                record('separator', d == lookup(g.subgraph(one)) * lookup(g.subgraph(two)))

print('connected graphs with 1 to 5 vertices:', len(graphs))
print('degree 1 exactly for chordal graphs:', tested['chordal'], 'graphs,', wrong['chordal'], 'exceptions')
print('product over a clique separator:', tested['separator'], 'separations,', wrong['separator'], 'exceptions')
print('complete multipartite formula:', tested['multipartite'], 'graphs,', wrong['multipartite'], 'exceptions')
print('half the length of the longest hole is a lower bound:', tested['hole'], 'graphs,', wrong['hole'], 'exceptions')
print('rings with 3 to 6 vertices:', *[degree(independent_sets(nx.cycle_graph(n)), n) for n in range(3, 7)])
print('proper subsets of k points, k = 2 to 5:',
      *[degree([s for r in range(k) for s in combinations(range(k), r)], k) for k in range(2, 6)])
