"""Check of the stored tight edge colourings.  Integers only, no solver, standard library.

A solution for (r, m, k) lives on K_{rm+1}.  M[a][x] in {0..k-1} is the partition that vertex a uses over the point x of F_r^2,
and D[a][b] is the index of the line D_ab of F_r^2.
P  k explicit orthogonal partitions of m^2 points into m lines of m points, every pair of lines tested: from finite fields if m is a
   prime power, from the cyclic square if m = 6.  For m = 10, 12, 14, 15, 18, 20 the text cites published sets of Latin squares, and
   only S is tested here.
S  conditions (1), (2), (3) of the lemma on split lines, for every vertex and every edge.
E  for the cases in P: the exact law of the colour of two edges: one common colour for all shifts and lines, and all (rm)^2 colours equally often.
   Then one random draw of all sources: one common colour at every edge, and a proper colouring of K_{rm+1}.
C  the sets of four classes for n = 25, 26 and 27 <= n <= 400: 24 distinct differences.
N  the share of the d <= 10^6 with d = 1, 2 mod 4 that are not sums of two squares; the constant 14e(2r-1) <= r^2.
Run: python3 check_solutions.py     (a few seconds; the output must equal check_solutions.txt)
"""
import itertools as I, json, math, os, random
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
random.seed(5)


def field(q):
    """Addition and multiplication on 0..q-1, for primes and q = 9."""
    if q == 9:                                             # F_3[i], i^2 = -1, element 3u + v = u i + v
        add = lambda a, b: ((a // 3 + b // 3) % 3) * 3 + (a % 3 + b % 3) % 3
        mul = lambda a, b: ((a // 3 * (b % 3) + a % 3 * (b // 3)) % 3) * 3 + (a % 3 * (b % 3) - (a // 3) * (b // 3)) % 3
        return add, mul
    assert all(q % i for i in range(2, q))
    return lambda a, b: (a + b) % q, lambda a, b: a * b % q


def from_squares(m, squares):
    maps = [lambda i, j: i, lambda i, j: j] + [lambda i, j, s=s: s[i][j] for s in squares]
    return [[frozenset(i * m + j for i in range(m) for j in range(m) if g(i, j) == c) for c in range(m)] for g in maps]


def partitions(m):
    if m == 6:
        return from_squares(6, [[[(i + j) % 6 for j in range(6)] for i in range(6)]])
    add, mul = field(m)
    return from_squares(m, [[[add(mul(s, i), j) for j in range(m)] for i in range(m)] for s in range(1, m)])


def test_partitions(P, m):
    for p in P:
        assert len(p) == m and all(len(l) == m for l in p) and len(frozenset().union(*p)) == m * m
    for p, q in I.combinations(P, 2):
        assert all(len(u & v) == 1 for u in p for v in q)


def line(r, code):
    if r == 2:
        F = ((0, 0), (0, 1), (1, 0), (1, 1))
        return frozenset(F[i] for i in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))[code])
    c, j = divmod(code, r)
    return frozenset((x, (c * x + j) % r) for x in range(r)) if c < r else frozenset((j, y) for y in range(r))


def conditions(s, r, m, k):
    n = r * m + 1
    F = [(x, y) for x in range(r) for y in range(r)]
    assert len(s["M"]) == len(s["D"]) == n and all(len(row) == r * r for row in s["M"]) and all(len(row) == n for row in s["D"])
    assert all(type(c) is int and 0 <= c < k for row in s["M"] for c in row)
    M = [dict(zip(F, row)) for row in s["M"]]
    D = {(a, b): line(r, s["D"][a][b]) for a in range(n) for b in range(n) if a != b}
    direction = lambda l: {((x[0] - y[0]) % r, (x[1] - y[1]) % r) for x in l for y in l if x != y}
    for a in range(n):
        assert all(sum(x in D[a, b] for b in range(n) if b != a) == m for x in F)              # (1)
        for b in range(a):
            assert not direction(D[a, b]) & direction(D[b, a])                                 # (2)
            assert not {M[a][x] for x in D[a, b]} & {M[b][y] for y in D[b, a]}                 # (3)
    return n, F, M, D


def end_to_end(r, m, P, n, F, M, D):
    add = lambda x, t: ((x[0] + t[0]) % r, (x[1] + t[1]) % r)
    for a, b in random.sample(list(I.combinations(range(n), 2)), 2):
        count = Counter()
        for s in F:
            for t in F:
                (x, y), = [(x, y) for x in D[a, b] for y in D[b, a] if add(x, s) == add(y, t)]
                for u in P[M[a][x]]:
                    for v in P[M[b][y]]:
                        c, = u & v
                        count[add(x, s), c] += 1
        assert len(count) == (r * m) ** 2 and len(set(count.values())) == 1
    offer = {}
    for a in range(n):
        t = random.choice(F)
        own = {b: set() for b in range(n) if b != a}
        for x in F:
            for b, l in zip([b for b in own if x in D[a, b]], random.sample(P[M[a][x]], m)):
                own[b] |= {(add(x, t), z) for z in l}
        assert sum(map(len, own.values())) == len(set().union(*own.values())) == (r * m) ** 2
        for b in own:
            offer[a, b] = own[b]
    Z = {}
    for a, b in I.combinations(range(n), 2):
        c, = offer[a, b] & offer[b, a]
        Z[a, b] = Z[b, a] = c
    assert all(len({Z[a, b] for b in range(n) if b != a}) == n - 1 for a in range(n))


def prime_power(q):
    p = next(i for i in range(2, q + 1) if q % i == 0)
    while q % p == 0:
        q //= p
    return q == 1


if __name__ == "__main__":
    cases = [(2, m, m + 1, f"split_{m}") for m in (3, 5, 7, 9, 11, 13, 17, 19, 23)]
    cases += [(2, m, k, f"few_{m}_{k}") for m, k in ((6, 3), (10, 4), (12, 7), (14, 5), (15, 6), (18, 5), (20, 6))]
    cases += [(3, m, k, f"lines_3_{m}_{k}") for m, k in ((5, 6), (7, 8))]
    done = set()
    for r, m, k, name in sorted(cases, key=lambda t: t[0] * t[1]):
        n, F, M, D = conditions(json.load(open(f"{HERE}/solutions/{name}.json")), r, m, k)
        explicit = m == 6 or prime_power(m)
        if explicit:
            P = partitions(m)
            assert len(P) >= k
            test_partitions(P, m)
            end_to_end(r, m, P, n, F, M, D)
        done.add(r * m)
        print(f"K_{r*m+1}: {(r*m)**2} colours, r = {r}, m = {m}, {k} symbols:", "P, S, E hold" if explicit else f"S holds; needs N({m}) >= {k-2}, imported")
    need = {d for d in [*range(2, 33), 36, 40] if not prime_power(d)}
    assert need | {34, 38, 46} == done
    print("degrees up to 32, and 36, 40, that are not prime powers: all solved")
    A = [((0, 0), (0, 1), (1, 0), (2, 2)), ((0, 0), (0, 2), (2, 0), (4, 4))]
    diff = {((x[0] - y[0]) % 5, (x[1] - y[1]) % 5) for B in A for x in B for y in B if x != y}
    assert len(diff) == 24 and (0, 0) not in diff
    for n in range(26, 401):
        A = ((0, 1, 3, 9), (0, 4, 11, 16)) if n == 26 else ((0, 4, 6, 11), (0, 1, 10, 13))
        assert len({(x - y) % n for B in A for x in B for y in B if x != y} - {0}) == 24
    print("C: 24 distinct differences for n = 25, 26 and 27 <= n <= 400")
    X = 10 ** 6
    two = bytearray(X + 1)
    for a in range(1001):
        for b in range(a, 1001):
            if a * a + b * b <= X:
                two[a * a + b * b] = 1
    print(f"N: share of d <= 10^6 excluded by Bruck and Ryser: {sum(1 for d in range(1, X + 1) if d % 4 in (1, 2) and not two[d]) / X:.4f}")
    good = [r for r in range(2, 200) if prime_power(r) and math.e * 14 * (2 * r - 1) <= r * r]
    print("N: first prime power r with 14e(2r-1) <= r^2:", good[0])
