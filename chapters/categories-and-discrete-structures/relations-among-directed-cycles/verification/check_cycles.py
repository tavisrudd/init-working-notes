"""Exact tests of the statements on relations among directed cycles, for small digraphs.

    python3 -B check_cycles.py

A digraph is a list of edges (tail, head). A cycle is a frozenset of edge indices. For each digraph the program
  1. lists all directed cycles without repeated vertices;
  2. finds the weak double cycles: for each pair of cycles it contracts contractible edges of their union and tests whether a
     bidirected k-cycle remains whose two long cycles are the given pair;
  3. checks A + A' = B_1 + ... + B_k and reduces these relations over the integers, with pivots 1 and -1 only. If their number
     is the rank (cycles) - (edges) + (vertices) - 1 of all relations, they generate every integer relation;
  4. compares independence with the reduction by loops and contractible edges, done in two different orders;
  5. compares weights with every cycle of weight 1 modulo 2, 3 and 5 with the condition that q divides k - 2 for all k found.
Standard library only, exact arithmetic. No proof depends on it.
"""
import itertools
import random


def cycles(edges):
    out = {}
    for i, (a, b) in enumerate(edges):
        out.setdefault(a, []).append((b, i))
    found = []

    def go(start, x, seen, used):
        for y, i in out.get(x, []):
            if y == start:
                found.append(frozenset(used + [i]))
            elif y > start and y not in seen:
                go(start, y, seen | {y}, used + [i])
    for s in out:
        go(s, s, {s}, [])
    return found


def strongly_connected(n, edges):
    def reach(pairs):
        seen, todo = {0}, [0]
        while todo:
            x = todo.pop()
            for a, b in pairs:
                if a == x and b not in seen:
                    seen.add(b)
                    todo.append(b)
        return len(seen) == n
    return reach(edges) and reach([(b, a) for a, b in edges])


def contract(edges, order, loops=False):
    """Contract contractible edges of {index: (tail, head)} while there are any; delete loops too if asked."""
    edges = dict(edges)
    while True:
        moves = [i for i, (a, b) in edges.items() if a != b and
                 (sum(x == a for x, _ in edges.values()) == 1 or sum(y == b for _, y in edges.values()) == 1)]
        if loops:
            moves += [i for i, (a, b) in edges.items() if a == b]
        if not moves:
            return edges
        a, b = edges.pop(order(moves))
        edges = {i: (a if x == b else x, a if y == b else y) for i, (x, y) in edges.items()}


def double_cycle(edges, one, two):
    """k if the union of the two cycles is a weak k-double cycle with these long cycles, else 0."""
    core = contract({i: edges[i] for i in one | two}, min)
    vertices = {x for e in core.values() for x in e}
    k = len(vertices)
    if k < 2 or len(core) != 2 * k:
        return 0
    long_one = {core[i]: i for i in one if i in core}
    long_two = {core[i]: i for i in two if i in core}
    # Each long cycle passes through every vertex once, they share no edge, and one is the other reversed.
    if len(long_one) != k or len(long_two) != k or set(long_one.values()) & set(long_two.values()):
        return 0
    if {(b, a) for a, b in long_one} != set(long_two) or {a for a, _ in long_one} != vertices:
        return 0
    return k


def unit_rank(rows):
    """Number of independent rows found by elimination over the integers with pivots 1 and -1 only."""
    basis = []
    for row in rows:
        for p, b in basis:
            if row[p]:
                f = row[p] * b[p]
                row = [x - f * y for x, y in zip(row, b)]
        p = next((i for i, x in enumerate(row) if abs(x) == 1), None)
        if p is not None:
            basis.append((p, row))
    return len(basis)


def solvable(cyc, m, q):
    """Whether some weights modulo the prime q give every cycle weight 1."""
    rows = [[int(i in c) for i in range(m)] + [1] for c in cyc]
    done = 0
    for col in range(m):
        p = next((r for r in range(done, len(rows)) if rows[r][col] % q), None)
        if p is None:
            continue
        rows[done], rows[p] = rows[p], rows[done]
        inv = pow(rows[done][col], -1, q)
        rows[done] = [x * inv % q for x in rows[done]]
        for r in range(len(rows)):
            if r != done and rows[r][col]:
                f = rows[r][col]
                rows[r] = [(x - f * y) % q for x, y in zip(rows[r], rows[done])]
        done += 1
    return all(row[m] % q == 0 for row in rows[done:])


def test(n, edges):
    """(failures, rank, set of k, whether the relations with k = 2 or those with k >= 3 suffice)."""
    m, cyc = len(edges), cycles(edges)
    place = {c: i for i, c in enumerate(cyc)}
    rank, bad, rows, ks = len(cyc) - m + n - 1, 0, [], []
    for one, two in itertools.combinations(cyc, 2):
        k = double_cycle(edges, one, two)
        if not k:
            continue
        inside = [c for c in cyc if c <= one | two and c not in (one, two)]
        row = [0] * len(cyc)
        row[place[one]] = row[place[two]] = 1
        for c in inside:
            row[place[c]] = -1
        balanced = all((e in one) + (e in two) == sum(e in c for c in inside) for e in range(m))
        bad += len(inside) != k or not balanced
        rows.append(row)
        ks.append(k)
    bad += unit_rank(rows) != rank
    for order in (min, max):
        bad += (not contract(dict(enumerate(edges)), order, loops=True)) != (rank == 0)
    bad += (not rows) != (rank == 0)
    for q in (2, 3, 5):
        bad += solvable(cyc, m, q) != all((k - 2) % q == 0 for k in ks)
    without = [unit_rank([r for r, k in zip(rows, ks) if (k == 2) != drop]) == rank for drop in (True, False)]
    return bad, rank, set(ks), without


def three_vertices():
    pairs = [(a, b) for a in range(3) for b in range(3) if a != b]
    for mult in itertools.product(range(3), repeat=6):
        yield 3, [e for e, k in zip(pairs, mult) for _ in range(k)]


def two_hamiltonian(n):
    for p in itertools.permutations(range(1, n)):
        d = (0,) + p
        yield n, [(i, (i + 1) % n) for i in range(n)] + [(d[i], d[(i + 1) % n]) for i in range(n)]


def four_vertices():
    pairs = [(a, b) for a in range(4) for b in range(4) if a != b]
    for bits in range(1 << 12):
        yield 4, [e for i, e in enumerate(pairs) if bits >> i & 1]


def random_digraphs(count, rng):
    for _ in range(count):
        n = rng.choice((5, 6))
        yield n, [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randint(n + 2, 2 * n + 1))]


def main():
    failures = 0
    families = [
        ('3 vertices, multiplicities at most 2', three_vertices()),
        ('4 vertices, no parallel edges', four_vertices()),
        ('two Hamiltonian cycles, 5 vertices', two_hamiltonian(5)),
        ('two Hamiltonian cycles, 6 vertices', two_hamiltonian(6)),
        ('random, 5 or 6 vertices, loops and parallel edges', random_digraphs(20000, random.Random(20261224))),
    ]
    for name, family in families:
        count = bad = top = short = no_two = no_more = 0
        seen = set()
        for n, edges in family:
            if not strongly_connected(n, edges):
                continue
            b, rank, ks, (without_two, without_more) = test(n, edges)
            count, bad, top = count + 1, bad + b, max(top, rank)
            no_two += not without_two
            no_more += not without_more
            seen |= ks
        failures += bad
        print(f'{name}: {count} strongly connected digraphs, largest rank {top}, k in {sorted(seen)}, failures {bad}')
        print(f'  control: relations missing in {no_two} digraphs without k = 2, in {no_more} without k >= 3')

    # The example that needs saturation: vertices 1, 2, 3, 4 are 0, 1, 2, 3 here.
    edges = [(0, 1), (1, 0), (0, 2), (1, 2), (3, 0), (3, 1), (2, 3), (2, 3)]
    cyc = cycles(edges)
    full = frozenset(range(8))
    parts = [d for r in (1, 2, 3, 4) for d in itertools.combinations(cyc, r)
             if sum(map(len, d)) == 8 and frozenset().union(*d) == full]
    sizes = sorted(map(len, parts))
    isolated = sum(all(not set(d) & set(e) for e in parts if e != d) for d in parts)
    spanning = sum(double_cycle(edges, a, b) > 0 and a | b == full for a, b in itertools.combinations(cyc, 2))
    good = (len(cyc), sizes, isolated, spanning) == (9, [2, 2, 3, 3], 2, 0)
    failures += not good
    print(f'saturation example: {len(cyc)} cycles, decompositions of sizes {sizes}, '
          f'{isolated} share no cycle with another, {spanning} weak double cycles on all edges')
    print(f'failures {failures}')


main()
