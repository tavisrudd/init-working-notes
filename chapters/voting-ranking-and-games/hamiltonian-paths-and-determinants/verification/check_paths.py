"""Exact checks for the comparison of Hamiltonian paths with sqrt(det(I+2A)).  Integers and fractions only, standard library.

A tournament is a list a, where bit w of a[v] is 1 if v beats w.  H counts Hamiltonian paths, R = sqrt(det(I+2A)).
"Semidegrees" are the in- and out-degrees.  Every check is an assertion, and the program stops with an error if one fails.
Command: python3 check_paths.py ; the output must equal check_paths.txt
"""
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt
import random


def bits(m):
    while m:
        yield (m & -m).bit_length() - 1
        m &= m - 1


def starts(a):
    """table[s][v] = number of Hamiltonian paths of the vertex set s that start at v"""
    n = len(a)
    t = [[0] * n for _ in range(1 << n)]
    for s in range(1, 1 << n):
        for v in bits(s):
            r = s ^ 1 << v
            t[s][v] = sum(t[r][w] for w in bits(r & a[v])) if r else 1
    return t


def paths(a):
    return sum(starts(a)[-1])


def det(m):
    m = [[Fraction(x) for x in r] for r in m]
    n, d = len(m), Fraction(1)
    for k in range(n):
        p = next((i for i in range(k, n) if m[i][k]), None)
        if p is None:
            return Fraction(0)
        if p != k:
            m[k], m[p], d = m[p], m[k], -d
        d *= m[k][k]
        for i in range(k + 1, n):
            f = m[i][k] / m[k][k]
            if f:
                m[i] = [x - f * y for x, y in zip(m[i], m[k])]
    return d


def root(a, vs=None):
    vs = list(range(len(a))) if vs is None else list(vs)
    d = det([[1 if v == w else 2 * (a[v] >> w & 1) for w in vs] for v in vs])
    q = isqrt(int(d))
    assert d == q * q and q % 2 == 1
    return q


def components(a):
    n = len(a)
    reach = [1 << v for v in range(n)]
    for _ in range(n):
        for v in range(n):
            for w in bits(reach[v]):
                reach[v] |= a[w]
    return {frozenset(w for w in bits(reach[v]) if reach[w] >> v & 1) for v in range(n)}


def canon(a):
    """least code over a colour refinement with branching: equal exactly for isomorphic tournaments"""
    n, best = len(a), None

    def go(c):
        nonlocal best
        while True:
            sig = [(c[v], tuple(sorted(c[w] for w in bits(a[v])))) for v in range(n)]
            ranks = {s: i for i, s in enumerate(sorted(set(sig)))}
            k, c = len(set(c)), [ranks[s] for s in sig]
            if len(ranks) == k:
                break
        cells = [(c.count(x), x) for x in set(c) if c.count(x) > 1]
        if not cells:
            t = [0] * n
            for v in range(n):
                t[c[v]] = sum(1 << c[w] for w in bits(a[v]))
            best = min(best or t, t)
            return
        x = min(cells)[1]
        for v in range(n):
            if c[v] == x:
                go([2 * y + (w != v) for w, y in enumerate(c)])
    go([0] * n)
    return tuple(best)


def extend(a, m):
    n = len(a)
    return [a[v] | (0 if m >> v & 1 else 1 << n) for v in range(n)] + [m]


def strong(a):
    s, t = sorted(x.bit_count() for x in a), 0
    for q in range(1, len(a)):
        t += s[q - 1]
        if t == q * (q - 1) // 2:
            return False
    return True


# 1. The 3-cycle and the four tournaments with four vertices.
print('1. order 3 and 4: name, H, R')
for name, arcs, n, want in [('3-cycle', '12 23 31', 3, (3, 3)), ('chain of four', '12 13 14 23 24 34', 4, (1, 1)),
                            ('one player above a 3-cycle', '41 42 43 12 23 31', 4, (3, 3)), ('one player below a 3-cycle', '14 24 34 12 23 31', 4, (3, 3)),
                            ('strong', '12 23 34 13 24 41', 4, (5, 1))]:
    a = [0] * n
    for x, y in arcs.split():
        a[int(x) - 1] |= 1 << int(y) - 1
    assert (paths(a), root(a)) == want
    print('  ', name, *want)

qr7 = [sum(1 << (v + s) % 7 for s in (1, 2, 4)) for v in range(7)]
assert (paths(qr7), root(qr7)) == (189, 49)
print('   residues modulo 7 189 49')

# 2. All tournaments with at most seven vertices up to isomorphism.
types = {1: [(0,)]}
for n in range(2, 8):
    types[n] = sorted({canon(extend(a, m)) for a in types[n - 1] for m in range(1 << n - 1)})
assert [len(types[n]) for n in range(1, 8)] == [1, 1, 2, 4, 12, 56, 456]
print('2. H >= R, with equality exactly if all strong components have one or three vertices: number of types and of equality cases')
for n, l in types.items():
    eq = 0
    for a in l:
        h, r = paths(a), root(a)
        assert h >= r and (h == r) == all(len(c) in (1, 3) for c in components(a))
        eq += h == r
    print('   n =', n, len(l), eq)

# 3. The path identity, the two recursions, and the lemmas on the slack, for all types with two to six vertices.
count = dict.fromkeys(['vertices', 'untied', 'nested', 'regular', 'tied'], 0)
for n in range(2, 7):
    for a in types[n]:
        full, st = (1 << n) - 1, starts(a)
        H = [sum(x) for x in st]
        H[0] = 1
        R = [root(a, bits(s)) if s else 1 for s in range(1 << n)]
        hams = [p for p in permutations(range(n)) if all(a[x] >> y & 1 for x, y in zip(p, p[1:]))]
        D = [sum(1 << u for u in range(n) if a[u] >> v & 1) for v in range(n)]
        d = [x.bit_count() for x in D]
        least = [v for v in range(n) if d[v] == min(d)]
        is_strong, slack = strong(a), {}
        for v in range(n):
            total = st[full][v]
            for u in bits(D[v]):
                rest = [x for x in range(n) if x not in (u, v)]
                e = sum(sum(not D[u] >> x & 1 and D[v] >> y & 1 for x, y in zip(s, s[1:]))
                        for s in permutations(rest) if all(a[x] >> y & 1 for x, y in zip(s, s[1:])))
                stuck = sum(0 < p.index(u) < n - 2 and p[p.index(u) + 1] == v and a[p[p.index(u) + 2]] >> p[p.index(u) - 1] & 1 for p in hams)
                total += (d[u] - d[v] + 2) * H[full ^ 1 << u ^ 1 << v] + e + stuck
            assert total == H[full]
            assert R[full] <= R[full ^ 1 << v] + 2 * sum(R[full ^ 1 << u ^ 1 << v] for u in bits(D[v]))
            slack[v] = H[full] - H[full ^ 1 << v] - 2 * sum(H[full ^ 1 << u ^ 1 << v] for u in bits(D[v]))
            count['vertices'] += 1
            if v in least and all(d[u] > d[v] for u in bits(D[v])):
                assert slack[v] >= 0 and (slack[v] > 0 or not is_strong)
                count['untied'] += 1
            for u in range(n):
                if u != v:
                    X = (D[u] ^ D[v]) & ~(1 << u | 1 << v)
                    F = lambda Q: Q[full ^ 1 << u ^ 1 << v] + 2 * sum(Q[full ^ 1 << u ^ 1 << x] for x in bits(X))
                    assert R[full] <= F(R)
                    if u in least and a[u] >> v & 1 and not D[v] & ~(1 << u) & ~D[u]:
                        assert H[full] >= F(H) and (H[full] > F(H) or not is_strong or n < 4)
                        count['nested'] += 1
        if len(least) == n:
            s = sum(H[full ^ 1 << x ^ 1 << y] for x, y in combinations(range(n), 2))
            assert R[full] * d[0] <= s <= H[full] * d[0] and (s < H[full] * d[0] or n < 5)
            count['regular'] += 1
        if all((D[u] & D[v]).bit_count() <= 1 for v in least for u in least if a[u] >> v & 1):
            assert sum(slack[v] for v in least) >= 0
            count['tied'] += 1
print('3. identity, recursions and lemmas for two to six vertices, cases met:', count)

# 4. Strong tournaments with few paths.  A strong one with n >= 4 vertices comes from a strong one with n-1 vertices by adding a vertex, and H does not fall.
#    Same method as lowpaths.rs, other program.  This covers what the orders 11 and 12 need: H >= 167 at orders 9 and 10 if all semidegrees are at least 2.
B = 166
print('4. strong types with H <=', B, ': order, number, least H, number with all semidegrees at least 2')
level = [canon([2, 4, 1])]
for n in range(4, 11):
    new = set()
    for a in level:
        st, rev = starts(a), starts([sum(1 << w for w in range(n - 1) if a[w] >> v & 1) for v in range(n - 1)])
        full = (1 << n - 1) - 1
        two = [[0] * (n - 1) for _ in range(n - 1)]  # two[x][y]: pairs of disjoint paths covering a, one ending at x, one starting at y
        for s in range(1, full):
            for x in bits(s):
                if rev[s][x]:
                    for y in bits(full ^ s):
                        two[x][y] += rev[s][x] * st[full ^ s][y]
        for m in range(1, full):
            out, into = list(bits(m)), list(bits(full ^ m))
            h = sum(st[full][y] for y in out) + sum(rev[full][x] for x in into) + sum(two[x][y] for x in into for y in out)
            if h <= B:
                new.add(canon(extend(a, m)))
    level = sorted(new)
    hs = [paths(a) for a in level]
    assert max(hs) <= B and all(strong(a) for a in level)
    good = sum(all(2 <= x.bit_count() <= n - 3 for x in a) for a in level)
    assert n < 9 or good == 0
    print('  ', n, len(level), min(hs), good)

# 5. The bound for thirteen and fourteen vertices when T-u-v is not strong.
print('5. source component P with six vertices, all in-degrees at least 2')
least_value = {}
for a in types[6]:
    n = 6
    need = [4 - (n - 1 - x.bit_count()) for x in a]
    if max(need) > 2 or not strong(a):
        continue
    s = starts(a)[-1]
    for U in range(1 << n):
        for V in range(1 << n):
            if any((U >> p & 1) + (V >> p & 1) < need[p] for p in range(n)):
                continue
            G = lambda x, y: sum(s[p] * (y.bit_count() - (y >> p & 1)) for p in bits(x))
            for au, av in [(3, 6), (4, 5), (5, 4), (6, 3), (5, 5)]:
                f = av * G(U, V) + au * G(V, U) + (1 + au) * sum(s[p] for p in bits(V))
                least_value[au, av] = min(f, least_value.get((au, av), f))
print('   least value of a_v G(u,v) + a_u G(v,u) + (1+a_u) K by (a_u, a_v):', least_value)
assert min(least_value.values()) * 15 > 7921
five = [a for a in types[5] if all(x.bit_count() == 2 for x in a)]
assert len(five) == 1 and starts(five[0])[-1] == [3] * 5

# 6. The family F_k.
row = []
for k in range(6):
    n = 2 * k + 1
    a = [sum(1 << j for j in range(i + 1, n)) for i in range(n)]
    for i in range(0, n - 2, 2):
        a[i] ^= 1 << i + 2
        a[i + 2] |= 1 << i
    h, r = paths(a), root(a)
    assert h == 3 ** k and r == (2 ** (k + 2) - (-1) ** k) // 3
    row.append((h, r))
print('6. F_k for k = 0 to 5, (H, R):', row)

# 7. Random tournaments: E[H]^2 >= det(J+s) for random rational s.
random.seed(1)
for n in (3, 4, 5, 6):
    for _ in range(20):
        s = [[Fraction(0)] * n for _ in range(n)]
        for i, j in combinations(range(n), 2):
            s[i][j] = Fraction(random.randint(-6, 6), 6)
            s[j][i] = -s[i][j]
        mean = Fraction(0)
        for p in permutations(range(n)):
            q = Fraction(1)
            for x, y in zip(p, p[1:]):
                q *= (1 + s[x][y]) / 2
            mean += q
        d = det([[1 + s[i][j] for j in range(n)] for i in range(n)])
        assert mean ** 2 >= d >= 0 and (n % 2 or d == det(s))
print('7. expected number of paths against sqrt(det(J+s)): 80 random matrices s, orders 3 to 6')
print('all checks passed')
