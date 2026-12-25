"""Exact checks for signed local models of no-signalling boxes and for the functionals in the lower bounds.
Standard library only, rational arithmetic, fixed seed. No proof depends on it.

1. The signed model of the box of Popescu and Rohrlich with weights 3/16 and -1/16.
2. The models D[p] + N C[p] - N C[q] for random boxes with s and t settings.
3. The combination of four patterns for three settings a side, and its path table.
4. The range of the functional for two settings against t, over all points.
5. The equations b_y = a_x + 2^i: the largest number that hold at one point, over all points.
Replay: python3 -B check_boxes.py
"""
import itertools
import random
from collections import Counter
from fractions import Fraction as Q

rng = random.Random(5)
half = Q(1, 2)


def random_box(s, t, k):
    """A random no-signalling box: independent outcomes, then random moves that keep all single distributions.

    The box is p[x, y][a][b].
    """
    alice = [weights(k) for _ in range(s)]
    bob = [weights(k) for _ in range(t)]
    box = {}
    for x, y in itertools.product(range(s), range(t)):
        table = [[alice[x][a] * bob[y][b] for b in range(k)] for a in range(k)]
        for _ in range(4):                       # moves that keep both marginals
            a, c = rng.sample(range(k), 2)
            b, d = rng.sample(range(k), 2)
            step = min(table[a][d], table[c][b]) * rng.choice((half, 1))
            table[a][b] += step
            table[c][d] += step
            table[a][d] -= step
            table[c][b] -= step
        box[x, y] = table
    return box, alice, bob


def weights(k):
    numbers = [rng.randint(1, 5) for _ in range(k)]
    return [Q(n, sum(numbers)) for n in numbers]


def pr_box():
    box = {(x, y): [[half if (a ^ b) == x * y else Q(0) for b in (0, 1)] for a in (0, 1)] for x in (0, 1) for y in (0, 1)}
    return box, [[half, half]] * 2, [[half, half]] * 2


def model(trees, box, alice, bob):
    """The distribution T[p] on points. A tree is a list of (node, label, marked, neighbour), neighbours first.

    A label is ('a', x) or ('b', y). The result maps a point, as a sorted tuple of (label, outcome), to its weight.
    """
    total = {(): Q(1)}
    for tree in trees:
        law = {(): Q(1)}
        label = {node: name for node, name, _, _ in tree}
        order = [node for node, _, _, _ in tree]
        for node, name, _, parent in tree:
            single = alice[name[1]] if name[0] == 'a' else bob[name[1]]
            new = {}
            for values, weight in law.items():
                for outcome, mass in enumerate(single):
                    if parent is not None:
                        old, before = label[parent], values[order.index(parent)]
                        assert old[0] != name[0]
                        if name[0] == 'b':
                            mass = box[old[1], name[1]][before][outcome] / alice[old[1]][before]
                        else:
                            mass = box[name[1], old[1]][outcome][before] / bob[old[1]][before]
                    if mass:
                        new[values + (outcome,)] = weight * mass
            law = new
        read = {}
        for values, weight in law.items():
            key = tuple((name, value) for (_, name, marked, _), value in zip(tree, values) if marked)
            read[key] = read.get(key, 0) + weight
        total = {tuple(sorted(k + m)): v * w for k, v in total.items() for m, w in read.items()}
    return total


def add(total, factor, law):
    for point, weight in law.items():
        total[point] = total.get(point, 0) + factor * weight


def pair_table(law, x, y, k):
    table = [[Q(0)] * k for _ in range(k)]
    for point, weight in law.items():
        values = dict(point)
        table[values['a', x]][values['b', y]] += weight
    return table


def is_model(law, box, k):
    return all(pair_table(law, x, y, k) == box[x, y] for x, y in box)


def negative(law):
    return -sum(w for w in law.values() if w < 0)


def double_star(s, t, x0, y0, joined):
    a = [(('a', x0), ('a', x0), True, None)] + [(('b', y), ('b', y), True, ('a', x0)) for y in range(t) if y != y0]
    b = [(('b', y0), ('b', y0), True, ('a', x0) if joined else None)]
    b += [(('a', x), ('a', x), True, ('b', y0)) for x in range(s) if x != x0]
    return [a + b] if joined else [a, b]


def guess(box, alice, bob, s, t, k):
    """The box q: the average over x' != x, y' != y of the chains x, y', x', y."""
    result = {}
    for x, y in box:
        table = [[Q(0)] * k for _ in range(k)]
        for x1, y1 in itertools.product(range(s), range(t)):
            if x1 != x and y1 != y:
                for a, b1, a1, b in itertools.product(range(k), repeat=4):
                    table[a][b] += box[x, y1][a][b1] * box[x1, y1][a1][b1] * box[x1, y][a1][b] \
                        / (bob[y1][b1] * alice[x1][a1]) / ((s - 1) * (t - 1))
        result[x, y] = table
    return result


def check_pr():
    box, _, _ = pr_box()
    law = {}
    for a1, a2, b1, b2 in itertools.product((0, 1), repeat=4):
        holds = sum((a ^ b) == x * y for x, a in enumerate((a1, a2)) for y, b in enumerate((b1, b2)))
        assert holds in (1, 3)
        law[tuple(sorted({('a', 0): a1, ('a', 1): a2, ('b', 0): b1, ('b', 1): b2}.items()))] = Q(3, 16) if holds == 3 else Q(-1, 16)
    assert is_model(law, box, 2) and negative(law) == half
    print('box of Popescu and Rohrlich: weights 3/16 and -1/16 are a signed model, negative weight 1/2, violation 2')


def check_upper():
    for s, t, k in ((2, 2, 2), (2, 2, 3), (2, 3, 2), (2, 4, 2), (3, 3, 2), (3, 4, 2)):
        size = Q((s - 1) * (t - 1), s + t - 2)
        found = []
        for box, alice, bob in [random_box(s, t, k) for _ in range(3)] + ([pr_box()] if (s, t, k) == (2, 2, 2) else []):
            q = guess(box, alice, bob, s, t, k)
            law = {}
            for x0, y0 in itertools.product(range(s), range(t)):
                add(law, Q(1, s * t), model(double_star(s, t, x0, y0, True), box, alice, bob))
                add(law, size / (s * t), model(double_star(s, t, x0, y0, False), box, alice, bob))
                add(law, -size / (s * t), model(double_star(s, t, x0, y0, False), q, alice, bob))
            assert is_model(law, box, k) and negative(law) <= size
            found.append(negative(law))
        print(f'{s} x {t} settings, {k} outcomes: {len(found)} boxes, all pairs exact, negative weight <= {size}')


# The four patterns: each tree lists (node, setting, marked, neighbour). Settings 1, 2, 3 of Alice and 1', 2', 3' of Bob.
PATTERNS = [
    (Q(5, 21), [[(0, "1", 1, None), (1, "1'", 1, 0), (2, "2'", 1, 0), (3, "3'", 1, 0), (4, "2", 1, 1), (5, "3", 1, 1)]]),
    (Q(20, 21), [[(0, "3'", 1, None), (1, "2", 1, 0), (2, "1'", 1, 1), (3, "1", 1, 2), (4, "2'", 1, 3), (5, "3", 1, 4)]]),
    (Q(16, 21), [[(0, "3", 1, None), (1, "1'", 1, 0), (2, "2'", 1, 0)], [(3, "3'", 1, None), (4, "1", 1, 3), (5, "2", 1, 3)]]),
    (Q(-20, 21), [[(0, "3", 1, None), (1, "3'", 0, 0), (2, "1", 1, 1), (3, "1'", 0, 2), (4, "2", 0, 3), (5, "2'", 1, 4),
                   (6, "2", 0, 1), (7, "1'", 1, 6)], [(8, "2", 1, None), (9, "1'", 0, 8), (10, "1", 0, 9), (11, "3'", 1, 10)]]),
]


def path_row(trees):
    """Numbers of pairs of marked nodes at distance 1, 3, 5, and in different trees. Labels on a path must be different."""
    parent = {n: p for tree in trees for n, _, _, p in tree}
    label = {n: name for tree in trees for n, name, _, _ in tree}
    marked = [n for tree in trees for n, _, m, _ in tree if m]
    assert sorted(label[n] for n in marked) == ["1", "1'", "2", "2'", "3", "3'"]

    def up(n):
        return [n] if parent[n] is None else [n] + up(parent[n])
    count = Counter()
    for u, v in itertools.product(marked, repeat=2):
        if "'" not in label[u] and "'" in label[v]:
            left, right = up(u), up(v)
            meet = next((n for n in left if n in right), None)
            if meet is None:
                count[0] += 1
                continue
            path = left[:left.index(meet) + 1] + right[:right.index(meet)][::-1]
            assert len({label[n] for n in path}) == len(path)
            count[len(path) - 1] += 1
    return [count[1], count[3], count[5], count[0]]


def check_three():
    rows = [path_row(trees) for _, trees in PATTERNS]
    sums = [sum(w * row[i] for (w, _), row in zip(PATTERNS, rows)) for i in range(4)]
    assert rows == [[5, 4, 0, 0], [5, 3, 1, 0], [4, 0, 0, 5], [0, 4, 1, 4]] and sums == [9, 0, 0, 0]
    assert sum(w for w, _ in PATTERNS) == 1
    print('three settings a side: path table', rows, 'weighted sums', *sums)
    for _ in range(2):
        box, alice, bob = random_box(3, 3, 2)
        law = {}
        for f, g in itertools.product(itertools.permutations(range(3)), repeat=2):
            for weight, trees in PATTERNS:
                named = [[(n, ('b', g[int(name[0]) - 1]) if "'" in name else ('a', f[int(name) - 1]), m, p)
                          for n, name, m, p in tree] for tree in trees]
                add(law, weight / 36, model(named, box, alice, bob))
        assert is_model(law, box, 2) and negative(law) <= Q(20, 21)
    print('three settings a side, 2 outcomes: 2 boxes, all pairs exact, negative weight <= 20/21, violation <=', 1 + 2 * Q(20, 21))


def check_two():
    """By translation a_1 = 0. For given a_2 each b_y can be optimised alone, so this covers all points."""
    for t, M in ((2, 2), (2, 3), (2, 6), (3, 2), (3, 3), (3, 5), (4, 2), (4, 4), (5, 3)):
        group = list(itertools.product(range(M), range(t)))
        c = {j: (M - 1, j % t) for j in range(3, t + 1)}
        low, high = [], []
        for h in group:
            terms = [[b[0] + (h[0] - b[0]) % M for b in group], [(-b[0] - 2) % M + (b[0] - h[0]) % M for b in group]]
            terms += [[M * ((b != c[j]) + (b != h)) for b in group] for j in c]
            low.append(sum(map(min, terms)))
            high.append(sum(map(max, terms)))
        L, U, K = (t - 1) * M - 2, (2 * t - 1) * M - 2, M * t
        assert (min(low), max(high)) == (L, U)
        value = Q(L + U, U - L)
        assert value == 3 - Q(2, t) - Q(4, K)
        print(f'2 x {t} settings, {K} outcomes: range {L} to {U}, value 0 on the box, violation >= {value} < {3 - Q(2, t)}')


def check_equations():
    """By translation a_1 = 0. For given a_2, ..., a_s each b_y can be optimised alone."""
    for s, t in ((2, 2), (2, 3), (3, 2), (2, 4), (3, 3)):
        size = 2 ** (s * t)
        shifts = [[2 ** (x * t + y) for y in range(t)] for x in range(s)]
        most = 0
        for rest in itertools.product(range(size), repeat=s - 1):
            a = (0,) + rest
            most = max(most, sum(max(Counter((a[x] + shifts[x][y]) % size for x in range(s)).values()) for y in range(t)))
        assert most == s + t - 1
        print(f'{s} x {t} equations modulo {size}: at most {most} hold at a point, game ratio {Q(s * t, most)}, violation >= {2 * Q(s * t, most) - 1}')


check_pr()
check_upper()
check_three()
check_two()
check_equations()
print('failures 0')
