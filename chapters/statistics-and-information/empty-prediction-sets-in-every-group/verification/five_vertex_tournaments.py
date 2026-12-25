"""Baber's hypergraph of a tournament, on five vertices. Standard library only, complete enumeration.

An edge is a set of four vertices that consists of a cyclic triangle and a vertex that beats all of it or loses to all of it.
The program runs through all 2^6 tournaments on four vertices and counts those that are an edge (16 of 64, density 1/4), and through
all 2^10 tournaments on five vertices and lists the numbers of edges that occur (0 and 2 only).
Replay: python3 -B five_vertex_tournaments.py     (less than a second)
"""
from collections import Counter
from itertools import combinations, product


def tournaments(n):
    pairs = list(combinations(range(n), 2))
    for bits in product((0, 1), repeat=len(pairs)):
        yield {(i, j) if b else (j, i) for (i, j), b in zip(pairs, bits)}


def is_edge(beats, four):
    for d in four:
        a, b, c = [v for v in four if v != d]
        cyclic = {(a, b), (b, c), (c, a)} <= beats or {(b, a), (c, b), (a, c)} <= beats
        if cyclic and sum((d, v) in beats for v in (a, b, c)) in (0, 3):
            return True
    return False


four = sum(is_edge(t, range(4)) for t in tournaments(4))
five = Counter(sum(is_edge(t, f) for f in combinations(range(5), 4)) for t in tournaments(5))
assert four == 16 and set(five) == {0, 2}
print("four vertices: %d of 64 tournaments are edges" % four)
print("five vertices: numbers of edges", dict(sorted(five.items())))
