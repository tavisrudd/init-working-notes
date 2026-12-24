"""Finite checks for the chapter on twelve groups. Exact integer arithmetic, standard library only.

1. For each of the twelve groups and every connection set S: alpha * omega = |G|, and whether X(S) or its complement
   has an induced cycle of odd length at least 5. By the strong perfect graph theorem X(S) is perfect iff there is none.
   Cayley graphs are vertex-transitive, so cliques, cocliques and cycles through the identity suffice.
2. For Q8 x Z2: the sets with such a cycle are exactly those with one of t, tz that are full, half and empty at i, j, k.
3. For the dihedral group of order 8 and S = {s, sr, r^2}: the vertices e, r^2, rs, r, s form an induced 5-cycle.
4. Witnesses for the orders 12 and 18: the clique numbers 2 and 3, and the odd product.
5. The two single graphs: alpha and omega.
"""
import itertools


def table(elements, product):
    place = {x: i for i, x in enumerate(elements)}
    mul = [[place[product(a, b)] for b in elements] for a in elements]
    points = range(len(elements))
    assert mul[0] == list(points)
    assert all(mul[mul[a][b]][c] == mul[a][mul[b][c]] for a in points for b in points for c in points)
    return elements, mul, [row.index(0) for row in mul]


def abelian(*orders):
    return table(list(itertools.product(*map(range, orders))),
                 lambda a, b: tuple((x + y) % n for x, y, n in zip(a, b, orders)))


def quaternion(a, b):
    """Elements (sign, unit) with the units 1, i, j, k numbered 0 to 3."""
    sign, u, v = a[0] ^ b[0], a[1], b[1]
    if u and v:
        return (sign ^ 1, 0) if u == v else (sign ^ ((v - u) % 3 != 1), 6 - u - v)
    return sign, u or v


def extension(first, second, act, square):
    """Pairs (u, h) with u in Z_first x Z_second and h in Z_2, which acts by the two signs and has the given square."""
    def product(a, b):
        s = act if a[2] else (1, 1)
        q = square if a[2] and b[2] else 0
        return (a[0] + s[0] * b[0]) % first, (a[1] + s[1] * b[1] + q) % second, a[2] ^ b[2]
    return table([(u, v, h) for h in (0, 1) for u in range(first) for v in range(second)], product)


def graph(group, connection):
    mul, inverse = group[1], group[2]
    assert 0 not in connection and all(inverse[s] in connection for s in connection)
    return [sum(1 << mul[x][s] for s in connection) for x in range(len(mul))]


def complement(adj):
    return [(1 << len(adj)) - 1 ^ row ^ 1 << v for v, row in enumerate(adj)]


def clique_number(adj):
    """Largest clique through vertex 0, which is a largest clique of a vertex-transitive graph."""
    def grow(candidates, size):
        best = size
        while candidates:
            low = candidates & -candidates
            candidates ^= low
            best = max(best, grow(candidates & adj[low.bit_length() - 1], size + 1))
        return best
    return grow(adj[0], 1)


def odd_hole(adj):
    """An induced cycle of odd length at least 5 through vertex 0, or None."""
    def extend(path, banned):
        for u in range(1, len(adj)):
            if adj[path[-1]] >> u & 1 and not banned >> u & 1:
                if adj[u] & 1:
                    if len(path) >= 4 and len(path) % 2 == 0:
                        return path + [u]
                else:
                    found = extend(path + [u], banned | adj[path[-1]] | 1 << u)
                    if found:
                        return found
        return None
    for u in range(1, len(adj)):
        if adj[0] >> u & 1:
            found = extend([0, u], 1 | 1 << u)
            if found:
                return found
    return None


def connection_sets(group):
    pairs = sorted({tuple(sorted({x, group[2][x]})) for x in range(1, len(group[1]))})
    for mask in range(1 << len(pairs)):
        yield {x for i, pair in enumerate(pairs) if mask >> i & 1 for x in pair}


Q8 = [(s, u) for u in range(4) for s in (0, 1)]
TWELVE = {
    '1': abelian(1), 'Z2': abelian(2), 'Z3': abelian(3), 'Z4': abelian(4), 'Z2^2': abelian(2, 2),
    'Z2 x Z4': abelian(2, 4), 'Z2^3': abelian(2, 2, 2), 'Z3^2': abelian(3, 3), 'Q8': table(Q8, quaternion),
    'Q8 x Z2': table([(q, h) for h in (0, 1) for q in Q8], lambda a, b: (quaternion(a[0], b[0]), a[1] ^ b[1])),
    'Z6': abelian(6),
    'S3': table(list(itertools.permutations(range(3))), lambda a, b: tuple(a[i] for i in b)),
}

print('1. group: connection sets, with alpha*omega != |G|, imperfect')
imperfect = {}
for name, group in TWELVE.items():
    count = bad = 0
    imperfect[name] = []
    for S in connection_sets(group):
        adj = graph(group, S)
        other = complement(adj)
        count += 1
        bad += clique_number(adj) * clique_number(other) != len(adj)
        if odd_hole(adj) or odd_hole(other):
            imperfect[name].append(S)
    print(f'   {name}: {count}, {bad}, {len(imperfect[name])}')

group = TWELVE['Q8 x Z2']
at = group[0].index


def described(S):
    states = sorted((at(((0, u), 0)) in S) + (at(((0, u), 1)) in S) for u in (1, 2, 3))
    return (at(((0, 0), 1)) in S) != (at(((1, 0), 1)) in S) and states == [0, 1, 2]


print('2. imperfect sets of Q8 x Z2 are those described:',
      imperfect['Q8 x Z2'] == [S for S in connection_sets(group) if described(S)])


def induced_cycle(group, connection, cycle):
    adj, n = graph(group, connection), len(cycle)
    return all((adj[cycle[a]] >> cycle[b] & 1) == ((a - b) % n in (1, n - 1))
               for a in range(n) for b in range(n) if a != b)


# r^v s^h is the triple (0, v, h).
D4 = extension(1, 4, (1, -1), 0)
at, mul = D4[0].index, D4[1]
r, s = at((0, 1, 0)), at((0, 0, 1))
r2 = mul[r][r]
S = {s, mul[s][r], r2}
adj = graph(D4, S)
print('3. order 8: induced 5-cycle', induced_cycle(D4, S, [0, r2, mul[r][s], r, s]),
      'alpha', clique_number(complement(adj)), 'omega', clique_number(adj))

print('4. witnesses')
for name, act, square in (('Z12', 1, 3), ('Z2 x Z6', 1, 0), ('D6', -1, 0), ('Dic3', -1, 3)):
    K = extension(1, 6, (1, act), square)
    at, mul, inverse = K[0].index, K[1], K[2]
    c, y, z = at((0, 1, 0)), at((0, 0, 1)), at((0, 3, 0))
    T = {c, inverse[c], y, mul[y][z]}
    word = 0
    for g in (y, mul[y][z] if mul[y][y] == 0 else y, c, c, c):
        word = mul[word][g]
    print(f'   {name}: omega {clique_number(graph(K, T))}, odd product is e: {word == 0}')
for name, act in (('Z3 x Z6', (1, 1)), ('Z3 x S3', (1, -1)), ('Z3^2 : Z2', (-1, -1))):
    K = extension(3, 3, act, 0)
    T = {K[0].index(x) for x in ((0, 1, 0), (0, 2, 0), (0, 0, 1), (1, 1, 1), (1, 2, 1), (2, 1, 1), (2, 2, 1))}
    print(f'   {name}: omega {clique_number(graph(K, T))}, sum of f {3 + len(T)}/3')

print('5. single graphs')
for name, K, half in (('Z4^2', abelian(4, 4), ((1, 0), (0, 1), (1, 1))),
                      ('Z3 x Z6', abelian(3, 6), ((0, 2), (1, 0), (1, 1), (1, 5)))):
    S = {g for x in half for g in (K[0].index(x), K[2][K[0].index(x)])}
    adj = graph(K, S)
    print(f'   {name}: alpha {clique_number(complement(adj))}, omega {clique_number(adj)}')
