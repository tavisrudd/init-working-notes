"""Partitions of all assignments into designs, tested from stored data. Standard library only, a few seconds.

Nothing is searched for: every family is read from design_partitions.json or given by a formula, and is
tested from the definitions. Points are written 0, ..., 9, A in the data.

1 six units: the two sets of ten near-balanced splits.
2 seven units, three treated: the 30 planes of order two, the eight that are disjoint from a given one Q,
  the ten planes that cover every triple twice, the six cells of Colbourn and Rosa,
  and seven cells of five.
3 two equal arms: the partitions for four, eight and twelve units.
4 three arms of three: the 280 splits of nine units and the 1680 assignments.
5 q treated of q^2 units: the partitions into affine planes of orders three and five.
6 the two tests that are valid without a partition: varying size, and re-draws that look at the statistic.
"""
import json
from collections import Counter
from itertools import combinations, permutations, product

DATA = json.load(open('design_partitions.json'))
number = {c: i for i, c in enumerate('0123456789A')}
blocks = lambda text: [frozenset(number[c] for c in word) for word in text.split()]
subsets = lambda n, k: set(map(frozenset, combinations(range(n), k)))


def meet(family, sizes):
    """Any two members of the family are different and share a number of points that is in sizes."""
    return len(set(family)) == len(family) and all(len(a & b) in sizes for a, b in combinations(family, 2))


def partition(cells, whole):
    count = Counter(x for cell in cells for x in cell)
    return set(count) == whole and set(count.values()) == {1}


def balanced_cells(n, designs):
    """The construction in the proof on two equal arms: the first copy of a block takes the half with the last unit."""
    units, used, cells = frozenset(range(n)), set(), []
    for design in designs:
        cell = []
        for block in design:
            half = block | {n - 1}
            cell.append(units - half if block in used else half)
            used.add(block)
        cells.append(cell)
    assert partition(cells, subsets(n, n // 2))
    assert all(len(cell) == n - 1 and meet(cell, {n // 4}) for cell in cells)
    return len(cells)


# 1
cells = [[x for x in subsets(6, 3) if (5 in x) == side] for side in (True, False)]
assert partition(cells, subsets(6, 3)) and all(len(c) == 10 and meet(c, {1, 2}) for c in cells)
print('6 units: the 20 splits are two sets of ten pairwise near-balanced ones')

# 2
Q = [frozenset((x + t) % 7 for x in (1, 2, 4)) for t in range(7)]
planes = {frozenset(frozenset(p[x] for x in line) for line in Q) for p in permutations(range(7))}
assert all(meet(list(D), {1}) for D in planes)
common = Counter(len(D & set(Q)) for D in planes)
assert len(planes) == 30 and common == {7: 1, 1: 14, 3: 7, 0: 8}
eight = [D for D in planes if not D & set(Q)]
assert all(len(D & R) == 1 for D, R in combinations(eight, 2))
pairs = Counter(frozenset(i for i, D in enumerate(eight) if x in D) for x in subsets(7, 3) - set(Q))
assert set(pairs) == set(map(frozenset, combinations(range(8), 2))) and set(pairs.values()) == {1}
print('7 units: 30 planes; 14, 7, 8 of them share 1, 3, 0 lines with Q; the 28 other triples are the pairs of the last eight')
P = blocks(DATA['fano_plane_P'])
minus = [frozenset(-x % 7 for x in line) for line in Q]
moved = [[frozenset((x + t) % 7 for x in line) for line in P] for t in range(7)]
assert set(map(frozenset, [minus] + moved)) == set(eight)
ten = [Q, Q, minus] + moved
assert Counter(x for D in ten for x in D) == {x: 2 for x in subsets(7, 3)}
print('7 units: Q twice, -Q and the seven translates of P cover each of the 35 triples twice')
cells = [blocks(c) for c in DATA['seven_units_six_cells']]
assert partition(cells, subsets(7, 3)) and all(meet(c, {0, 1}) for c in cells)
print('7 units: 35 triples in six cells with overlap at most one, sizes', *map(len, cells))
five = [[frozenset((x + t) % 7 for x in b) for b in blocks('012 045 036 134 246')] for t in range(7)]
assert partition(five, subsets(7, 3)) and all(len(c) == 5 and meet(c, {1}) for c in five)
print('7 units: 35 triples in seven cells of five with overlap one')

# 3
print('4 units:', balanced_cells(4, [[frozenset({i}) for i in range(3)]] * 2), 'cells of 3 balanced splits')
print('8 units:', balanced_cells(8, ten), 'cells of 7 balanced splits')
designs = [[frozenset((x + t) % 7 if x < 7 else x for x in block) for block in blocks(D)]
           for D in DATA['designs_11_5_2'] for t in range(7)]
assert partition(designs, subsets(11, 5)) and all(len(D) == 11 and meet(D, {2}) for D in designs)
print('11 points:', len(designs), 'symmetric (11,5,2) designs, each of the 462 sets of five in one of them')
print('12 units:', balanced_cells(12, designs + designs), 'cells of 11 balanced splits')

# 4
turn = lambda block, t: frozenset((x + t) % 7 if x < 7 else x for x in block)
nine = [[frozenset(turn(b, t) for b in blocks(split.replace('/', ' '))) for split in plane.split()]
        for plane in DATA['nine_units_planes'] for t in range(7)]
splits = {frozenset((a, b, c)) for a, b, c in combinations(subsets(9, 3), 3) if not (a & b or a & c or b & c)}
assert len(splits) == 280 and partition(nine, splits)
assert all(len(b & c) == 1 for plane in nine for d, e in combinations(plane, 2) for b in d for c in e)
print('9 units:', len(nine), 'planes, each of the 280 splits into three triples in one of them')
labelled = []
for plane in nine:
    for names in permutations(range(3)):
        cell = []
        for split in plane:
            arm = {u: name for name, b in zip(names, sorted(split, key=sorted)) for u in b}
            cell.append(tuple(arm[u] for u in range(9)))
        assert all(len(set(zip(x, y))) == 9 for x, y in combinations(cell, 2))
        labelled.append(cell)
assert partition(labelled, {x for x in product(range(3), repeat=9) if all(x.count(a) == 3 for a in range(3))})
print('9 units:', len(labelled), 'cells of 4 balanced assignments to three arms, each of the 1680 assignments in one of them')

# 5
systems = [[turn(b, t) for b in blocks(DATA['triple_system_nine'])] for t in range(7)]
assert partition(systems, subsets(9, 3)) and all(len(D) == 12 and meet(D, {0, 1}) for D in systems)
print('9 units, 3 treated:', len(systems), 'affine planes of order three, each of the 84 triples in one of them')
# Point (x, y) of the plane over the integers mod 5 is x + 5y. A word moves point z to the position of its letter z in the alphabet.
lines = [[x + 5 * ((m * x + b) % 5) for x in range(5)] for m in range(5) for b in range(5)] + [[b + 5 * y for y in range(5)] for b in range(5)]
maps = [[(a * (z % 5) + b * (z // 5) + s) % 5 + 5 * ((c * (z % 5) + d * (z // 5) + t) % 5) for z in range(25)]
        for a, b, c, d, s, t in [(2, 0, 0, 3, 0, 0), (0, 1, 4, 0, 0, 0), (1, 1, 2, 3, 0, 0), (1, 0, 0, 1, 1, 0), (1, 0, 0, 1, 0, 1)]]
images = [{} for _ in maps]


def image(k, line):
    if line not in images[k]:
        images[k][line] = frozenset(maps[k][z] for z in line)
    return images[k][line]


family = {frozenset(frozenset(ord(word[z]) - 65 for z in line) for line in lines) for word in DATA['order_five_relabellings']}
todo = list(family)
while todo:
    plane = todo.pop()
    for k in range(len(maps)):
        new = frozenset(image(k, line) for line in plane)
        if new not in family:
            family.add(new)
            todo.append(new)
assert partition(family, subsets(25, 5)) and all(len(D) == 30 and meet(list(D), {0, 1}) for D in family)
print('25 units, 5 treated:', len(family), 'affine planes of order five, each of the 53130 sets of five in one of them')

# 6
compared = {1: {1, 2}, 2: {1, 2, 3}, 3: {3}}
for values in product(range(3), repeat=3):               # every order of three points, with ties
    T = dict(zip((1, 2, 3), values))
    p = {x: (sum(T[y] >= T[x] for y in S), len(S)) for x, S in compared.items()}
    for c, m in p.values():                              # Pr(p <= c/m) <= c/m
        assert sum(a * m <= c * b for a, b in p.values()) * m <= 3 * c
print('3 points: the test with sets of sizes 2, 3, 1 is valid for every statistic')
near = [sum(1 << (x + s) % 13 for s in (1, 5, 8, 12)) for x in range(13)]


def peels(A, r):
    """Points with fewer than r neighbours can be removed one after another until nothing is left."""
    while A:
        x = next((x for x in range(13) if A >> x & 1 and (near[x] & A).bit_count() < r), None)
        if x is None:
            return False
        A &= ~(1 << x)
    return True


largest = [max(A.bit_count() for A in range(1 << 13) if peels(A, r)) for r in (1, 2)]
assert largest == [4, 8] and not any(near[x] & near[y] for x in range(13) for y in range(13) if near[x] >> y & 1)
print('integers mod 13: no triangle, largest independent set 4, largest forest 8')
print('all partitions checked')
