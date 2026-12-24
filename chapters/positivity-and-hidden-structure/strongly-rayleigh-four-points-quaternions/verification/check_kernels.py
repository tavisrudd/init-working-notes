"""Exact checks for the examples and the dimension count. Python standard library, a few seconds.

A  The example with coins on 2, 3, 4 points: with K = 1/2 + s S, the determinant of every principal submatrix equals the probability
   P(T in X), computed from the law of X. All odd powers of s vanish, so the numbers are in Q(sqrt 3).
B  On four points the complex matrices of the required form have det S equal to 1 or 9, and not 0 as required.
C  The kernel on six points: S^2 = 5, and the minors of K = (1 + S/sqrt 5)/2 of sizes 1, 2, 3, 4 are 1/2, 1/5, 1/20, 0.
D  Ranks of the derivative of the map from Hermitian matrices to their principal minors at one matrix, modulo the prime 10^9+9. A rank modulo
   a prime is a lower bound for the generic rank, so the upper bounds 6 (real, 3 points), 13 (complex, 4 points) and 30 (quaternions, 5 points)
   in the dimension count are attained.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb
import random


class R3:
    """a + b sqrt(3) with rational a, b."""
    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    def __add__(self, o):
        return R3(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return R3(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return R3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __neg__(self):
        return R3(-self.a, -self.b)

    def __eq__(self, o):
        return (self.a, self.b) == (o.a, o.b)


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def cycles(T):
    """Permutations of T as (sign, list of cycles); each cycle starts at its first element in T."""
    for p in permutations(range(len(T))):
        seen, out = set(), []
        for a in range(len(T)):
            if a not in seen:
                c = [a]
                seen.add(a)
                b = p[a]
                while b != a:
                    c.append(b)
                    seen.add(b)
                    b = p[b]
                out.append([T[t] for t in c])
        yield (-1) ** (len(T) - len(out)), out


def moore(S, T, one, zero):
    """Moore determinant of S on T: signed sum over permutations of products of real parts of cycles."""
    total = zero
    for sign, cs in cycles(T):
        term = one if sign == 1 else -one
        for c in cs:
            q = (one, zero, zero, zero)
            for t in range(len(c)):
                q = mul(q, S[c[t]][c[(t + 1) % len(c)]])
            term = term * q[0]
        total = total + term
    return total


def part_a():
    o, z, h, r = R3(1), R3(0), R3(Q(1, 2)), R3(0, Q(1, 2))
    points = {2: [(z, z, z, z)], 3: [(z, z, z, z), (z, o, z, z)], 4: [(z, z, z, z), (z, o, z, z), (z, h, r, z)]}
    for n, a in points.items():
        unit, zero = (o, z, z, z), (z, z, z, z)
        S = [[zero] * n for _ in range(n)]
        for i in range(1, n):
            S[0][i] = S[i][0] = unit
            for j in range(1, n):
                S[i][j] = tuple(u - v for u, v in zip(a[j-1], a[i-1]))
        for i in range(n):
            for j in range(n):
                assert S[i][j] == conj(S[j][i])
                if i != j:
                    assert mul(S[i][j], S[j][i]) == unit
        s2 = Q(1, 2 * n * (n - 1))
        minors = {T: moore(S, T, o, z) for m in range(n + 1) for T in combinations(range(n), m)}
        law = {k: Q(comb(n - 2, k - 1), 2 ** (n - 2) * comb(n, k)) for k in range(1, n)}
        for T in minors:
            total = Q(0)
            for m in range(len(T) + 1):
                e = sum((minors[U] for U in combinations(T, m)), z)
                assert e.b == 0 and (m % 2 == 0 or e.a == 0)
                if m % 2 == 0:
                    total += Q(1, 2) ** (len(T) - m) * s2 ** (m // 2) * e.a
            prob = sum(law[k] * comb(n - len(T), k - len(T)) for k in law if k >= len(T))
            assert total == prob == Q(1, 2 ** len(T)) * (1 - Q(len(T) * (len(T) - 1), n * (n - 1)))
    print("A ok: the kernels for 2, 3 and 4 points give all inclusion probabilities")


def part_b():
    found = set()
    for signs in ((a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)):
        S = [[(0, 0, 0, 0)] * 4 for _ in range(4)]
        for j in range(1, 4):
            S[0][j] = S[j][0] = (1, 0, 0, 0)
        for (i, j), e in zip(((1, 2), (2, 3), (3, 1)), signs):
            S[i][j], S[j][i] = (0, e, 0, 0), (0, -e, 0, 0)
        found.add(moore(S, (0, 1, 2, 3), 1, 0))
    assert found == {1, 9}
    print("B ok: the complex candidates on 4 points have det S in", sorted(found))


def part_c():
    S = [[(0, 0, 0, 0)] * 6 for _ in range(6)]
    for a in range(5):
        S[5][a] = S[a][5] = (1, 0, 0, 0)
        for step, q in ((1, (0, 1, 0, 0)), (2, (0, 0, 1, 0))):
            S[a][(a + step) % 5], S[(a + step) % 5][a] = q, conj(q)
    for i in range(6):
        for j in range(6):
            entry = tuple(map(sum, zip(*(mul(S[i][k], S[k][j]) for k in range(6)))))
            assert entry == ((5 if i == j else 0), 0, 0, 0)
    minors = {T: moore(S, T, 1, 0) for m in range(5) for T in combinations(range(6), m)}
    want = {1: Q(1, 2), 2: Q(1, 5), 3: Q(1, 20), 4: Q(0)}
    for m, value in want.items():
        for T in combinations(range(6), m):
            e = [sum(minors[U] for U in combinations(T, r)) for r in range(m + 1)]
            assert all(e[r] == 0 for r in range(1, m + 1, 2))
            assert Q(1, 2 ** m) * sum(Q(e[r], 5 ** (r // 2)) for r in range(0, m + 1, 2)) == value
    print("C ok: S^2 = 5, and the minors of K of sizes 1 to 4 are", *want.values())


P = 10 ** 9 + 9


def rank(rows):
    rows, r = [row[:] for row in rows], 0
    for c in range(len(rows[0])):
        k = next((i for i in range(r, len(rows)) if rows[i][c] % P), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        inverse = pow(rows[r][c], -1, P)
        for i in range(r + 1, len(rows)):
            if rows[i][c]:
                f = rows[i][c] * inverse % P
                rows[i] = [(u - f * v) % P for u, v in zip(rows[i], rows[r])]
        r += 1
    return r


def jacobian(n, d):
    """Rank at a fixed matrix, by differentiating every cycle product."""
    rnd, K, index = random.Random(1), {}, {}
    for i in range(n):
        for j in range(i, n):
            q = tuple(rnd.randrange(P) if t < (1 if i == j else d) else 0 for t in range(4))
            K[i, j], K[j, i] = q, conj(q)
            for t in range(1 if i == j else d):
                index[i, j, t] = len(index)
    reduce = lambda q: tuple(x % P for x in q)
    rows = []
    for m in range(1, n + 1):
        for T in combinations(range(n), m):
            row = [0] * len(index)
            for sign, cs in cycles(T):
                data = []
                for c in cs:
                    edges = [(c[t], c[(t + 1) % len(c)]) for t in range(len(c))]
                    before, after = [(1, 0, 0, 0)], [(1, 0, 0, 0)]
                    for e in edges:
                        before.append(reduce(mul(before[-1], K[e])))
                    for e in reversed(edges):
                        after.append(reduce(mul(K[e], after[-1])))
                    data.append((edges, before, after[::-1]))
                for which, (edges, before, after) in enumerate(data):
                    factor = sign
                    for other, (_, b, _) in enumerate(data):
                        if other != which:
                            factor = factor * b[-1][0] % P
                    for t, (i, j) in enumerate(edges):
                        for u in range(1 if i == j else d):
                            unit = [0] * 4
                            unit[u] = 1 if i <= j or u == 0 else -1
                            value = mul(mul(before[t], unit), after[t + 1])[0]
                            col = index[min(i, j), max(i, j), u]
                            row[col] = (row[col] + factor * value) % P
            rows.append(row)
    return rank(rows)


def part_d():
    got = [jacobian(n, d) for n, d in ((3, 1), (3, 2), (4, 2), (4, 4), (5, 4))]
    assert got == [6, 7, 13, 15, 30]
    print("D ok: ranks: real 3 points 6, complex 3 points 7, complex 4 points 13, quaternions 4 points 15, quaternions 5 points 30")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
