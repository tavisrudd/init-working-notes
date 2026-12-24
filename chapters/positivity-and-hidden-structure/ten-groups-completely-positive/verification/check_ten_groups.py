"""Exact checks for the chapter on ten groups (integers and Fractions, standard library only).

1  the witnesses for Z_3^3, He_3, Z_6 and S_3: positive semidefinite by exact elimination, and the clique numbers;
2  the triangle-free generating sets: no product of two elements in S, an odd closed walk, and they generate;
3  the extreme rays of the cone for the ten groups and Z_6, by the double description method,
   and a search for a subset B with ray proportional to 1_B * 1_B~;
4  Z_6 and S_3: clique number times coclique number is 6 for every Cayley graph.
Usage: python3 -I check_ten_groups.py
"""
import itertools
from fractions import Fraction as F
from math import gcd


def abelian(*ms):
    return list(itertools.product(*map(range, ms))), lambda a, b: tuple((x + y) % m for x, y, m in zip(a, b, ms))


def heisenberg():
    return list(itertools.product(range(3), repeat=3)), lambda a, b: ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3, (a[2] + b[2] + a[0] * b[1]) % 3)


def perms(*gens):
    mul = lambda p, q: tuple(p[i] for i in q)
    els = [tuple(range(len(gens[0])))]
    for x in els:
        els += [y for y in dict.fromkeys(mul(x, g) for g in gens) if y not in els]
    return els, mul


def quaternion(k):
    def q(p, r):
        a, b, c, d = p
        e, f, g, h = r
        return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
    units = [tuple(s * (i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
    return [(u, t) for u in units for t in itertools.product(range(2), repeat=k)], \
        lambda a, b: (q(a[0], b[0]), tuple(x ^ y for x, y in zip(a[1], b[1])))


class Group:
    def __init__(self, els, mul):
        self.els, self.mul = els, mul
        self.e = next(x for x in els if mul(x, x) == x)
        self.inv = {x: next(y for y in els if mul(x, y) == self.e) for x in els}
        self.classes = [(self.e,)] + sorted({tuple(sorted({x, self.inv[x]})) for x in els if x != self.e})

    def matrix(self, f):
        return [[F(f.get(self.mul(self.inv[x], y), 0)) for y in self.els] for x in self.els]


def psd(m):
    left = list(range(len(m)))
    while left:
        p = next((i for i in left if m[i][i]), None)
        if p is None:
            return all(m[i][j] == 0 for i in left for j in left)
        if m[p][p] < 0:
            return False
        left.remove(p)
        for i in left:
            c = m[i][p] / m[p][p]
            for j in left:
                m[i][j] -= c * m[p][j]
    return True


def clique_number(g, s):
    """Largest clique of the Cayley graph of s; by transitivity one may assume that it contains e."""
    adj = {x: {g.mul(x, t) for t in s} for x in g.els}

    def grow(cand, size):
        best = size
        while cand and size + len(cand) > best:
            x = cand.pop()
            best = max(best, grow([y for y in cand if y in adj[x]], size + 1))
        return best
    return grow(list(adj[g.e]), 1)


def witnesses():
    def symmetric(g, values):
        f = {g.e: F(1)}
        for x, v in values.items():
            f[x] = f[g.inv[x]] = F(v)
        return f
    z333, he3 = Group(*abelian(3, 3, 3)), Group(*heisenberg())
    f = symmetric(z333, {(0, 1, 0): '2/5', (1, 0, 0): '2/5', (1, 0, 1): '2/5', (1, 2, 2): '2/5', (1, 0, 2): '1/5', (1, 1, 0): '1/5', (1, 1, 1): '1/5'})
    h = symmetric(he3, {(0, 0, 1): '1/4', (1, 0, 0): '1/4', (1, 0, 1): '1/4', (1, 1, 2): '1/2', (1, 2, 2): '1/2'})
    for name, g, f in (('Z3^3', z333, f), ('He3', he3, h)):
        w, total = clique_number(g, set(f) - {g.e}), sum(f.values())
        assert psd(g.matrix(f)) and total > w
        print(f'1 {name}: positive semidefinite, sum {total}, clique number {w}')
    z6 = [[(4, 3, 1, 0, 1, 3)[(j - i) % 6] for j in range(6)] for i in range(6)]
    s3 = Group(*perms((1, 0, 2), (0, 2, 1)))
    s, t = (1, 0, 2), (0, 2, 1)
    word, r = [s3.e], s3.mul(s3.mul(s, t), s)
    for i in range(5):
        word.append(s3.mul(word[-1], (s, t)[i % 2]))
    value = lambda x: 4 if x == s3.e else 0 if x == r else 3 if s3.inv[x] == x else 1
    assert len(set(word)) == 6 and [[value(s3.mul(s3.inv[x], y)) for y in word] for x in word] == z6
    assert psd([[F(x) for x in row] for row in z6])
    print('1 Z6: positive semidefinite; S3: the same matrix')


def triangle_free():
    s, t = (0, 3, 2, 1), (1, 0, 3, 2)
    d4 = Group(*perms(s, t))
    st = d4.mul(s, t)
    cases = {'Z5': (Group(*abelian(5)), [(1,)]), 'Z7': (Group(*abelian(7)), [(1,)]), 'Z9': (Group(*abelian(9)), [(1,)]),
             'Z8': (Group(*abelian(8)), [(1,), (4,)]), 'D4': (d4, [s, t, d4.mul(st, st)]),
             'Z4^2': (Group(*abelian(4, 4)), [(1, 0), (0, 1), (2, 2)]),
             'Z2^2xZ4': (Group(*abelian(2, 2, 4)), [(0, 0, 1), (1, 0, 0), (0, 1, 0), (1, 1, 2)]),
             'Z2^4': (Group(*abelian(2, 2, 2, 2)), [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1)])}
    for name, (g, gens) in cases.items():
        s = {y for x in gens for y in (x, g.inv[x])}
        assert g.e not in s and not any(g.mul(x, y) in s for x in s for y in s)
        seen = {(g.e, 0)}
        todo = list(seen)
        for x, parity in todo:
            for y in s:
                new = (g.mul(x, y), 1 - parity)
                if new not in seen:
                    seen.add(new)
                    todo.append(new)
        assert len(seen) == 2 * len(g.els)      # connected and not bipartite
        print(f'2 {name}: size {len(s)}, triangle-free, connected, not bipartite')


def double_description(rows, dim):
    """Extreme rays of the cone {f : r.f >= 0 for r in rows}; the first dim rows are the unit vectors."""
    rays = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
    used = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
    dot = lambda r, x: sum(a * b for a, b in zip(r, x))
    for row in rows:
        zero = {x: {i for i, r in enumerate(used) if dot(r, x) == 0} for x in rays}
        plus, minus = [x for x in rays if dot(row, x) > 0], [x for x in rays if dot(row, x) < 0]
        new = []
        for x in plus:
            for y in minus:
                common = zero[x] & zero[y]
                if not any(common <= zero[u] for u in rays if u not in (x, y)):
                    a, b = dot(row, x), -dot(row, y)
                    v = [b * p + a * q for p, q in zip(x, y)]
                    c = gcd(*v)
                    new.append(tuple(p // c for p in v))
        rays = [x for x in rays if dot(row, x) >= 0] + new
        used.append(row)
    return rays


def inequalities(g, characters):
    """One row for each real-valued symmetrised irreducible character, divided by its degree."""
    return sorted({tuple(sum(chi(x) for x in c) for c in g.classes) for chi in characters})


def abelian_characters(ms):
    """2 Re chi is an integer for exponents 1, 2, 3, 4, 6."""
    double_cos = {F(0): 2, F(1, 2): -2, F(1, 3): -1, F(2, 3): -1, F(1, 4): 0, F(3, 4): 0, F(1, 6): 1, F(5, 6): 1}
    for y in itertools.product(*map(range, ms)):
        yield lambda x, y=y: double_cos[sum(F(a * b, m) for a, b, m in zip(x, y, ms)) % 1]


def quaternion_characters(k):
    for y in itertools.product(range(2), repeat=k):
        sign = lambda t, y=y: (-1) ** sum(a * b for a, b in zip(t, y))
        for i, j in itertools.product((1, -1), repeat=2):
            yield lambda x, s=sign, v=(1, i, j, i * j): s(x[1]) * v[next(n for n in range(4) if x[0][n])]
        yield lambda x, s=sign: s(x[1]) * x[0][0]


def subset_rays(g):
    """The functions 1_B * 1_B~ up to scale, for the subsets B that contain e."""
    index = {x: i for i, c in enumerate(g.classes) for x in c}
    others = [x for x in g.els if x != g.e]
    found = set()
    table = {(x, y): index[g.mul(g.inv[x], y)] for x in g.els for y in g.els}
    for mask in range(1 << len(others)):
        b = [g.e] + [x for i, x in enumerate(others) if mask >> i & 1]
        count = [0] * len(g.classes)
        for x in b:
            for y in b:
                count[table[x, y]] += 1
        value = [n // len(c) for n, c in zip(count, g.classes)]
        d = gcd(*value)
        found.add(tuple(n // d for n in value))
    return found


def rays():
    groups = [('1', (1,)), ('Z2', (2,)), ('Z3', (3,)), ('Z4', (4,)), ('Z2^2', (2, 2)), ('Z2xZ4', (2, 4)), ('Z2^3', (2, 2, 2)), ('Z3^2', (3, 3)), ('Z6', (6,))]
    cases = [(name, Group(*abelian(*ms)), abelian_characters(ms)) for name, ms in groups]
    cases[8:8] = [('Q8' + 'xZ2' * k, Group(*quaternion(k)), quaternion_characters(k)) for k in (0, 1)]
    expected = [1, 2, 2, 4, 5, 12, 16, 6, 10, 37, 6]
    for (name, g, characters), number in zip(cases, expected):
        found = double_description(inequalities(g, characters), len(g.classes))
        missing = [r for r in found if r not in subset_rays(g)] if name == 'Z6' else sorted(set(found) - subset_rays(g))
        assert len(found) == len(set(found)) == number
        assert missing == ([(4, 3, 1, 0)] if name == 'Z6' else [])
        print(f'3 {name}: {number} extreme rays, not from one subset: {missing}')


def products():
    for name, g in (('Z6', Group(*abelian(6))), ('S3', Group(*perms((1, 0, 2), (0, 2, 1))))):
        rest = g.classes[1:]
        for n in range(1 << len(rest)):
            s = {x for i, c in enumerate(rest) if n >> i & 1 for x in c}
            assert clique_number(g, s) * clique_number(g, set(g.els) - s - {g.e}) == 6
        print(f'4 {name}: clique number times coclique number is 6 for all {1 << len(rest)} Cayley graphs')


witnesses()
triangle_free()
rays()
products()
print('all checks passed')
