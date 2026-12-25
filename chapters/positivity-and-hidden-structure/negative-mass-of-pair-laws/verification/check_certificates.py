"""Exact checks of the signed recipes and residue sums of the chapter. Python standard library, rational arithmetic, no solver.

certificates.json lists, for three graphs, weighted configurations. A word such as 1325 is a walk in the graph; it stands for the lift of its last
vertex that is reached from a fixed lift of its first vertex. The words of one block have the same first letter, and '|' separates blocks.

A. Walks.  For each term the program counts the edges by the class of their displacement (reduced walk up to automorphisms and reversal, or
   'apart' if the ends are in different blocks) and adds the columns. An edge class must get its number of edges, every other class 0. These are
   the tables of the chapter. Then it averages over the automorphism group and tests the law of the displacement edge by edge.
B. Laws.  For random compatible families of two-letter laws with rational entries and unequal marginals (fixed seed) it builds the signed joint
   law itself, by multiplying the pair laws along the walks, and compares every pair marginal with the family.
C. Residues.  For the triangle with a triangle on each edge and k = 2..7 it finds the exact range of the function S by running over all points.

Run: python3 -B check_certificates.py     (a few seconds; the last line is 'failures 0')
"""
import itertools
import json
import random
from fractions import Fraction as Q
from pathlib import Path

failures = 0


def test(ok, text):
    global failures
    failures += not ok
    print(('ok    ' if ok else 'FAIL  ') + text)


def reduced(walk):
    out = []
    for a in walk:
        if len(out) > 1 and out[-2] == a:
            out.pop()
        else:
            out.append(a)
    return ''.join(out)


def automorphisms(vertices, edges):
    maps = (dict(zip(vertices, image)) for image in itertools.permutations(vertices))
    return [g for g in maps if all(frozenset(g[a] for a in e) in edges for e in edges)]


def apply(g, walk):
    return ''.join(g[a] for a in walk)


def lifts(term, vertices, edges):
    """vertex -> (block, walk); checks that the term is a configuration."""
    place = {}
    for number, block in enumerate(term.split(' | ')):
        words = block.split()
        assert len({w[0] for w in words}) == 1
        for w in words:
            assert w[-1] not in place and all(frozenset(step) in edges for step in zip(w, w[1:]))
            place[w[-1]] = number, w
    assert sorted(place) == sorted(vertices)
    return place


def displacement(place, a, b):
    (i, v), (j, w) = place[a], place[b]
    return reduced(v[::-1] + w[1:]) if i == j else 'apart'


def walks(name, data, vertices, edges, group):
    names = data['edges']
    least = lambda walk: min(apply(g, w) for w in (walk, walk[::-1]) for g in group)
    rows = []
    for _, term in data['terms']:
        place, row = lifts(term, vertices, edges), {}
        for a, b in names:
            d = displacement(place, a, b)
            key = 'apart ' + least(a + b) if d == 'apart' else least(d)
            row[key] = row.get(key, 0) + 1
        rows.append(row)
    columns = sorted({k for row in rows for k in row}, key=lambda k: (len(k), k))
    weights = [Q(w) for w, _ in data['terms']]
    print('  weight ' + ' '.join(columns))
    for (w, term), row in zip(data['terms'], rows):
        print(f'  {w:>6} ' + ' '.join(str(row.get(k, 0)).rjust(len(k)) for k in columns) + '   ' + term)
    sums = {k: sum(w * row.get(k, 0) for w, row in zip(weights, rows)) for k in columns}
    print('  sum    ' + ' '.join(str(sums[k]).rjust(len(k)) for k in columns))
    size = {k: sum(least(e) == k for e in names) for k in columns}
    test(all(sums[k] == size[k] for k in columns), f'{name}: column sums')
    exact = True
    for a, b in names:
        law = {}
        for w, (_, term) in zip(weights, data['terms']):
            place = lifts(term, vertices, edges)
            for g in group:
                back = {y: x for x, y in g.items()}
                d = displacement(place, back[a], back[b])
                d = d if d == 'apart' else apply(g, d)
                law[d] = law.get(d, 0) + w / len(group)
        exact &= {d: x for d, x in law.items() if x} == {a + b: 1}
    negative = -sum(w for w in weights if w < 0)
    test(exact and sum(weights) == 1 and negative == Q(data['bound']),
         f'{name}: law of the displacement of each edge after averaging over {len(group)} automorphisms; price at most {negative}')


def family(vertices, names, rng):
    one = {v: Q(rng.randint(2, 7), 9) for v in vertices}
    pair = {}
    for a, b in names:
        low, high = max(Q(0), one[a] + one[b] - 1), min(one[a], one[b])
        both = low + (high - low) * Q(rng.randint(0, 6), 6)
        table = {(1, 1): both, (1, 0): one[a] - both, (0, 1): one[b] - both, (0, 0): 1 - one[a] - one[b] + both}
        pair[a + b] = table
        pair[b + a] = {(y, x): p for (x, y), p in table.items()}
    return {v: (1 - p, p) for v, p in one.items()}, pair


def block_law(words, one, pair):
    """Joint law of the variables of a block: a sum over the letters at all vertices of the tree of prefixes."""
    nodes = sorted({w[:i] for w in words for i in range(1, len(w) + 1)}, key=len)
    law = {}
    for letters in itertools.product((0, 1), repeat=len(nodes)):
        at = dict(zip(nodes, letters))
        p = one[nodes[0]][at[nodes[0]]]
        for t in nodes[1:]:
            p *= pair[t[-2:]][at[t[:-1]], at[t]] / one[t[-2]][at[t[:-1]]]
        key = tuple((w[-1], at[w]) for w in words)
        law[key] = law.get(key, 0) + p
    return law


def laws(name, data, vertices, group, rng):
    one, pair = family(vertices, data['edges'], rng)
    total = {e: dict.fromkeys(itertools.product((0, 1), repeat=2), Q(0)) for e in data['edges']}
    for weight, term in data['terms']:
        for g in group:
            joint = {(): Q(1)}
            for block in term.split(' | '):
                law = block_law([apply(g, w) for w in block.split()], one, pair)
                joint = {x + y: p * q for x, p in joint.items() for y, q in law.items()}
            for x, p in joint.items():
                value = dict(x)
                for a, b in total:
                    total[a + b][value[a], value[b]] += Q(weight) * p / len(group)
    return all(total[e][z] == pair[e][z] for e in data['edges'] for z in total[e])


def residues(k):
    """Exact range of S on the triangle with a triangle on each edge, over Z/2k."""
    size = 2 * k
    head = lambda c: 0 if c == 0 else size - c % k
    # c = x_w - x_u - l; the third variable is free, so each value of c gives a least and a greatest t.
    values = [[head(c) + (y - 1) % k + (c - y) % k for y in range(size)] for c in range(size)]
    low, high = [min(v) for v in values], [max(v) for v in values]
    triples = [(a, b, (a + b + k) % size) for a in range(size) for b in range(size)]
    return min(sum(low[c] for c in t) for t in triples), max(sum(high[c] for c in t) for t in triples)


def main():
    rng = random.Random(7)
    certificates = json.loads((Path(__file__).parent / 'certificates.json').read_text())
    for name, data in certificates.items():
        vertices = [str(i + 1) for i in range(data['vertices'])]
        edges = {frozenset(e) for e in data['edges']}
        group = automorphisms(vertices, edges)
        print(f'{name}: {len(vertices)} vertices, {len(edges)} edges')
        walks(name, data, vertices, edges, group)
        runs = 1 if name == 'K33' else 3
        test(all(laws(name, data, vertices, group, rng) for _ in range(runs)), f'{name}: signed joint laws of {runs} random families')
    for k in range(2, 8):
        low, high = residues(k)
        test(low == 5 * k - 3 and high <= 9 * k - 3, f'residues, k = {k}: S between {low} and {high}, price at least {Q(low, 4 * k)}')
    print(f'failures {failures}')


main()
