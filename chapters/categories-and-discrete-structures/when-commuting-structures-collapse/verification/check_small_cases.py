"""Exact checks in small cases for the chapter on commuting structures. Python standard library only; no proof depends on it.

1. Three points: all commuting pairs of an operation p with p(x,x,y) = y = p(y,x,x) and a commutative idempotent binary operation g.
2. Three points: all commuting pairs of a majority operation and a commutative idempotent binary operation g.
3. Small groups: all binary operations that satisfy f(x,x) = x and commute with the multiplication; how many are commutative, and how
   many are semilattice operations. Such an operation is f(x,y) = u(x)v(y) with endomorphisms u, v whose images commute elementwise.

Run: python3 -B check_small_cases.py     It must print check_small_cases.txt and end with "failures 0".
"""
from itertools import permutations, product

FAILURES = 0


def expect(text, found, wanted):
    global FAILURES
    FAILURES += found != wanted
    print(f'{text}: {found}' + ('' if found == wanted else f', expected {wanted}'))


P = range(3)
TRIPLES = list(product(P, repeat=3))


def binary_operations():
    """The 27 commutative idempotent binary operations on three points."""
    for values in product(P, repeat=3):
        g = {(a, a): a for a in P}
        for (a, b), c in zip([(0, 1), (0, 2), (1, 2)], values):
            g[a, b] = g[b, a] = c
        yield g


def commuting_partners(g, fixed):
    """All ternary operations that extend `fixed` and commute with g, by backtracking."""
    f, free = dict(fixed), [t for t in TRIPLES if t not in fixed]
    laws = [(s, t, tuple(g[a, b] for a, b in zip(s, t))) for s in TRIPLES for t in TRIPLES]

    def consistent():
        return all(f[r] == g[f[s], f[t]] for s, t, r in laws if s in f and t in f and r in f)

    def extend(i):
        if i == len(free):
            yield dict(f)
            return
        for value in P:
            f[free[i]] = value
            if consistent():
                yield from extend(i + 1)
        del f[free[i]]
    if consistent():
        yield from extend(0)


difference = {t: v for x, y in product(P, repeat=2) for t, v in [((x, x, y), y), ((y, x, x), y)]}
majority = {t: x for x, y in product(P, repeat=2) for t in [(x, x, y), (x, y, x), (y, x, x)]}
pairs = [(p, g) for g in binary_operations() for p in commuting_partners(g, difference)]
expect('three points: commuting pairs (p, g)', len(pairs), 1)
expect('three points: that pair is x-y+z and 2x+2y modulo 3',
       all(p[x, y, z] == (x - y + z) % 3 and g[x, y] == (2 * x + 2 * y) % 3 for p, g in pairs for x, y, z in TRIPLES), True)
expect('three points: commuting pairs (majority, g)',
       sum(1 for g in binary_operations() for _ in commuting_partners(g, majority)), 0)


def cyclic(n):
    return [[(a + b) % n for b in range(n)] for a in range(n)]


def direct(s, t):
    m = len(t)
    return [[s[a // m][b // m] * m + t[a % m][b % m] for b in range(len(s) * m)] for a in range(len(s) * m)]


def generated(*generators):
    """The multiplication table of a permutation group; element 0 is the identity."""
    elements = [tuple(range(len(generators[0])))]
    for x in elements:
        elements += [y for y in {tuple(x[i] for i in g) for g in generators} if y not in elements]
    index = {x: i for i, x in enumerate(elements)}
    return [[index[tuple(x[i] for i in y)] for y in elements] for x in elements]


def endomorphisms(m):
    """All endomorphisms, from the images of a generating set, each checked on the whole table."""
    n, words, generators = len(m), {0: ()}, []
    for x in range(n):
        if x not in words:
            generators.append(x)
            words, queue = {0: ()}, [0]
            for y in queue:
                for i, g in enumerate(generators):
                    if m[y][g] not in words:
                        words[m[y][g]] = words[y] + (i,)
                        queue.append(m[y][g])
    for images in product(range(n), repeat=len(generators)):
        h = [0] * n
        for x, word in words.items():
            for i in word:
                h[x] = m[h[x]][images[i]]
        if all(h[m[x][g]] == m[h[x]][h[g]] for x in range(n) for g in generators):
            yield h


def operations(m):
    """Numbers of idempotent, of commutative idempotent and of semilattice operations that commute with the multiplication m."""
    n, count = range(len(m)), [0, 0, 0]
    maps = list(endomorphisms(m))
    for u, v in product(maps, repeat=2):
        if any(m[u[x]][v[x]] != x for x in n) or any(m[a][b] != m[b][a] for a in set(u) for b in set(v)):
            continue
        f = [[m[u[x]][v[y]] for y in n] for x in n]
        commutative = all(f[x][y] == f[y][x] for x in n for y in n)
        associative = all(f[f[x][y]][z] == f[x][f[y][z]] for x in n for y in n for z in n)
        count[0] += 1
        count[1] += commutative
        count[2] += commutative and associative
    return tuple(count)


def even(p):
    return sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p))) % 2 == 0


S3 = generated((1, 0, 2), (1, 2, 0))
D4 = generated((1, 2, 3, 0), (0, 3, 2, 1))
Q8 = generated((1, 2, 3, 0, 5, 6, 7, 4), (4, 7, 6, 5, 2, 1, 0, 3))
A5 = generated((1, 2, 3, 4, 0), (1, 2, 0, 3, 4))
assert [len(g) for g in (S3, D4, Q8, A5)] == [6, 8, 8, 60]
assert sum(Q8[x][x] == 0 for x in range(8)) == 2 and len(A5) == sum(map(even, permutations(range(5))))
# For a cyclic group of order n: the coefficients (r, 1-r); r = 1/2 exists and is unique for odd n. For Z3 x Z3: 3^4 matrices r.
wanted = {f'Z{n}': (cyclic(n), (n, n % 2, 0)) for n in range(2, 10)}
wanted.update({'Z2 x Z2': (direct(cyclic(2), cyclic(2)), (16, 0, 0)), 'Z3 x Z3': (direct(cyclic(3), cyclic(3)), (81, 1, 0)),
               'S3': (S3, (2, 0, 0)), 'D4': (D4, None), 'Q8': (Q8, None), 'A5': (A5, (2, 0, 0))})
for name, (table, numbers) in wanted.items():
    found = operations(table)
    if numbers is None:  # only the last two numbers are predicted: the group is not abelian
        numbers = (found[0], 0, 0)
    expect(f'{name}: idempotent, commutative and semilattice operations', found, numbers)
print('failures', FAILURES)
