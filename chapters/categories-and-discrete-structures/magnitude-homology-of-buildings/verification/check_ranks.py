"""Ranks of magnitude homology from the definition, against the formulas of the chapter.

For a graph with distance d and a vertex x, all chains (x, x_1, ..., x_k) of length l <= L are listed.  The differential
deletes a stop that lies on a geodesic between its neighbours.  It keeps the last point, so the complex splits by last points.
Its Betti numbers are computed over the fields with 2, 3 and 32003 elements and must agree with the predicted ranks:
  - Coxeter groups and buildings: sequences J_1 >= J_2 >= ... of nonempty spherical sets, weighted by the numbers of opposite chambers;
  - arrangement: sequences F_1 <= F_2 <= ... of proper faces of the chamber;
  - generalised polygons: the coefficients of (1 + q u t) / ((1 - u t)(1 - q^m u^2 t^m)).
Standard library only, integer arithmetic only.  No proof depends on it.
"""
import itertools

PRIMES = (2, 3, 32003)
failures = 0


def rank(rows, p):
    """Rank of a sparse matrix over the field with p elements; rows are dictionaries."""
    pivots = {}
    for row in rows:
        row = {k: v % p for k, v in row.items() if v % p}
        while row:
            c = min(row)
            if c not in pivots:
                inv = pow(row[c], -1, p)
                pivots[c] = {k: v * inv % p for k, v in row.items()}
                break
            f = row[c]
            for k, v in pivots[c].items():
                n = (row.get(k, 0) - f * v) % p
                if n:
                    row[k] = n
                else:
                    row.pop(k, None)
    return len(pivots)


def betti(x, points, d, L):
    """The ranks {(k, l): rank} over each field, from the definition.  d returns None for a distance above L."""
    near = {y: [(z, d(y, z)) for z in points if z != y and d(y, z) is not None] for y in points}
    chains = {}
    stack = [((x,), 0)]
    while stack:
        c, l = stack.pop()
        chains.setdefault((l, c[-1]), {}).setdefault(len(c) - 1, []).append(c)
        stack += [(c + (z,), l + s) for z, s in near[c[-1]] if l + s <= L]
    number = sum(len(v) for part in chains.values() for v in part.values())
    out = {p: {} for p in PRIMES}
    for (l, _), part in chains.items():
        rows = {}
        for k, cs in part.items():
            rows[k] = []
            for c in cs:
                row = {}
                for i in range(1, k):
                    a, b, e = d(c[i - 1], c[i]), d(c[i], c[i + 1]), d(c[i - 1], c[i + 1])
                    if e is not None and a + b == e:
                        row[c[:i] + c[i + 1:]] = (-1) ** i
                rows[k].append(row)
        for p in PRIMES:
            r = {k: rank(rows[k], p) for k in rows}
            for k, cs in part.items():
                b = len(cs) - r[k] - r.get(k + 1, 0)
                if b:
                    out[p][k, l] = out[p].get((k, l), 0) + b
    return out, number


def nested(items, below, L):
    """Sequences i_1, i_2, ... with each i_(j+1) in below(i_j).  An item is (rank, length, weight)."""
    table = {}

    def walk(allowed, k, l, w):
        table[k, l] = table.get((k, l), 0) + w
        for i in allowed:
            r, s, q = items[i]
            if l + s <= L:
                walk(below(i), k + r, l + s, w * q)
    walk(list(items), 0, 0, 1)
    return table


def report(name, got, want, number, L):
    global failures
    good = all(got[p] == want for p in PRIMES)
    failures += not good
    print(('ok ' if good else 'BAD'), f'{name}: {number} chains of length at most {L}')
    print('    ' + ' '.join(f'({k},{l}):{want[k, l]}' for k, l in sorted(want)))


# Coxeter groups, as integer matrices from a generalised Cartan matrix.

def coxeter(cartan, L):
    n = len(cartan)
    one = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    gens = [tuple(tuple(int(i == j) - (cartan[s][j] if i == s else 0) for j in range(n)) for i in range(n)) for s in range(n)]
    mul = lambda a, b: tuple(tuple(sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)) for i in range(n))
    length, word, queue = {one: 0}, {one: ()}, [one]
    for g in queue:
        if length[g] < L:
            for s in range(n):
                h = mul(g, gens[s])
                if h not in length:
                    length[h], word[h] = length[g] + 1, word[g] + (s,)
                    queue.append(h)
    return one, gens, mul, length, word


def spherical(cartan, q, L):
    """{J: (|J|, length of w_J, product of q along w_J)} for the spherical J with length of w_J at most L.

    w_J is the element of W_J all of whose products with s in J are shorter."""
    _, gens, mul, length, word = coxeter(cartan, L)
    found = {}
    for g, w in word.items():
        J = frozenset(w)
        if J and all(length.get(mul(g, gens[s]), L + 1) < length[g] for s in J):
            weight = 1
            for s in w:
                weight *= q[s]
            found[J] = (len(J), len(w), weight)
    return found


def predicted(cartan, q, L):
    items = spherical(cartan, q, L)
    return nested(items, lambda J: [K for K in items if K <= J], L)


def group(name, cartan, L):
    one, gens, mul, length, word = coxeter(cartan, L)
    inverse = {}
    for g, w in word.items():
        h = one
        for s in reversed(w):
            h = mul(h, gens[s])
        inverse[g] = h
    points = list(length)
    dist = {(i, j): length.get(mul(inverse[g], h)) for i, g in enumerate(points) for j, h in enumerate(points)}
    got, number = betti(0, range(len(points)), lambda a, b: dist[a, b], L)
    report(name, got, predicted(cartan, [1] * len(cartan), L), number, L)


# Finite graphs.

def distances(n, edges):
    adjacent = [set() for _ in range(n)]
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    table = []
    for s in range(n):
        row, queue = {s: 0}, [s]
        for x in queue:
            for y in adjacent[x]:
                if y not in row:
                    row[y] = row[x] + 1
                    queue.append(y)
        table.append(row)
    return table


def graph(name, n, edges, want, L, x=0):
    table = distances(n, edges)
    got, number = betti(x, range(n), lambda a, b: table[a][b] if table[a][b] <= L else None, L)
    report(name, got, want, number, L)


def flags(incidences):
    """Edges between incident pairs that share one member."""
    return [(i, j) for (i, a), (j, b) in itertools.combinations(enumerate(incidences), 2) if a[0] == b[0] or a[1] == b[1]]


def polygon(m, q, L):
    """Coefficients of (1 + q u t) / ((1 - u t)(1 - q^m u^2 t^m))."""
    table = {}
    for i in range(L // m + 1):
        for j in range(L - m * i + 1):
            key = (2 * i + j, m * i + j)
            table[key] = table.get(key, 0) + q ** (m * i) * (1 if j == 0 else 1 + q)
    return table


def arrangement(name, normals, L):
    """Central arrangement in 3-space.  Faces are sign vectors, found from the integer points of a cube."""
    sign = lambda t: (t > 0) - (t < 0)
    vectors = {tuple(sign(sum(a * b for a, b in zip(v, x))) for v in normals) for x in itertools.product(range(-3, 4), repeat=3)}
    chambers = sorted(v for v in vectors if 0 not in v)

    def codim(face):
        zero = [normals[i] for i, s in enumerate(face) if s == 0]
        return rank([dict(enumerate(v)) for v in zero], 32003)
    leq = lambda f, g: all(a == 0 or a == b for a, b in zip(f, g))
    shapes = {}
    for x, c in enumerate(chambers):
        faces = {f: (codim(f), f.count(0), 1) for f in vectors if f != c and leq(f, c)}
        shapes.setdefault(len(faces), (x, nested(faces, lambda f: [g for g in faces if leq(f, g)], L)))
    dist = [[sum(a != b for a, b in zip(s, t)) for t in chambers] for s in chambers]
    for size, (x, want) in sorted(shapes.items()):
        got, number = betti(x, range(len(chambers)), lambda a, b: dist[a][b], L)
        walls = sum(1 for k in vectors if leq(k, chambers[x]) and k.count(0) == 1)
        report(f'{name}, {len(chambers)} chambers, from a chamber with {walls} walls', got, want, number, L)


A2, A3 = [[2, -1], [-1, 2]], [[2, -1, 0], [-1, 2, -1], [0, -1, 2]]
B2, FREE = [[2, -2], [-1, 2]], [[2, -2], [-2, 2]]
group('hexagon, the group S_3', A2, 8)
group('the group S_4', A3, 6)
group('the group B_3', [[2, -1, 0], [-1, 2, -1], [0, -2, 2]], 5)
group('affine group of type A_2, all m = 3', [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]], 5)
group('group with m = 2, 3, infinity', [[2, -1, 0], [-1, 2, -2], [0, -2, 2]], 5)
group('right-angled group with m = 2, 2, infinity', [[2, 0, 0], [0, 2, -2], [0, -2, 2]], 6)
graph('four points at distance 1', 4, itertools.combinations(range(4), 2), predicted([[2]], [3], 6), 6)
fano = [(p % 7, i) for i in range(7) for p in (i, i + 1, i + 3)]
graph('flags of the projective plane of order 2', 21, flags(fano), predicted(A2, [2, 2], 5), 5)
grid = [((r, c), ('row', r)) for r in range(3) for c in range(3)] + [((r, c), ('column', c)) for r in range(3) for c in range(3)]
graph('flags of the 3 x 3 grid, q = 2 and 1', 18, flags(grid), predicted(B2, [2, 1], 6), 6)
tree, ends = [(0, 1)], [0, 1]
while len(tree) < 1 + 4 + 8 + 16 + 32:
    v = ends.pop(0)
    for _ in range(2):
        tree.append((v, len(tree) + 1))
        ends.append(len(tree))
graph('edges of the tree with all degrees 3', len(tree), [(i, j) for (i, a), (j, b) in itertools.combinations(enumerate(tree), 2)
                                                        if set(a) & set(b)], predicted(FREE, [2, 2], 4), 4)
arrangement('four general planes', [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)], 6)
graph('points and lines of the projective plane of order 2', 14, [(p, 7 + i) for p, i in fano], polygon(3, 2, 6), 6)
graph('points and lines, m = 2, q = 2', 6, [(a, 3 + b) for a in range(3) for b in range(3)], polygon(2, 2, 6), 6)
print('failures', failures)
