"""Exact small checks, standard library only. Usage: python3 check_small_cases.py
1. Translation-invariant integer forms in three variables with all coefficients at least -1, degrees 1 to 10: complete enumeration.
2. The table of the text: a rule with two cuts on five points whose proper subsets are perfect and which fails on all five.
3. One cut on a circle, label 1 on the half circle that starts at the cut: three equidistant points are not perfect.
4. Two cuts in the plane made in turn: all subsets are perfect, and the counting lemma holds, on random point sets.
The program stops with an error if a check fails."""
import itertools, random
from collections import Counter
from math import comb


def types(T, n, label):
    """Type vectors of the n-subsets W of T."""
    out = {}
    for W in itertools.combinations(T, n):
        t = [0] * (n + 1)
        for r in T:
            if r not in W:
                t[label(W, r)] += 1
        out[W] = tuple(t)
    return out


def perfect(T, n, label):
    t = list(types(T, n, label).values())
    return len(set(t)) == len(t)


def forms(d):
    """Number of nonzero g(x,y,z) of degree d with (d/dx+d/dy+d/dz)g=0 and integer coefficients >= -1.
    g is given by the coefficients b[a] of x^a y^(d-a) in g(x,y,0). Upper bounds: a*b[a] <= d-a+2, and the same for y."""
    top = [min((d - a + 2) // a if a else 10**9, (a + 2) // (d - a) if a < d else 10**9) for a in range(d + 1)]
    b, found = [0] * (d + 1), 0

    def ok(k):
        """The coefficients of x^a y^(d-k) z^c with a+c=k, which involve b[0..k] only."""
        for c in range(1, k + 1):
            a, e = k - c, d - k
            if (-1)**c * sum(b[a + j] * comb(a + j, a) * comb(d - a - j, e) for j in range(c + 1)) < -1:
                return False
        return True

    def search(k):
        nonlocal found
        if k > d:
            found += any(b)
            return
        for v in range(-1, top[k] + 1):
            b[k] = v
            if ok(k):
                search(k + 1)
        b[k] = 0

    search(0)
    return found


counts = [forms(d) for d in range(1, 11)]
assert not any(counts[4:])
print('1. nonzero forms in three variables, degrees 1 to 10:', *counts)

TABLE = {'123': '012', '124': '012', '134': '012', '234': '021', '125': '102',
         '135': '102', '235': '012', '145': '120', '245': '210', '345': '210'}


def table(W, r):
    U = ''.join(sorted(W + (r,)))
    return int(TABLE[U][U.index(r)])


proper = [T for k in range(2, 5) for T in itertools.combinations('12345', k)]
assert all(perfect(T, 2, table) for T in proper) and not perfect(tuple('12345'), 2, table)
t = types(tuple('12345'), 2, table)
seen = Counter(t.values())
print('2. five points, all', len(proper), 'proper subsets perfect; on five points the types (q0,q1,q2)')
for q, k in sorted(seen.items()):
    if k > 1:
        print('   ', q, 'belongs to', ' and '.join(''.join(W) for W in t if t[W] == q))
missing = [q for q in itertools.product(range(4), repeat=3) if sum(q) == 3 and q not in seen]
print('    missing:', *missing)

circle = types((0, 1, 2), 1, lambda W, r: 1 if (r - W[0]) % 3 == 1 else 0)
assert set(circle.values()) == {(1, 1)}
print('3. three equidistant points on the circle: every cut has type (1, 1)')

random.seed(1)


def in_turn(W, r):
    v, w = sorted(W)
    return 1 if r[0] < v[0] else 2 if r[1] > w[1] else 0


sets = 0
for m, N in ((2, 2), (3, 2), (4, 3), (5, 2)):
    for _ in range(20):
        heights = random.sample(range(m + N), m + N)
        T = tuple(enumerate(heights))
        assert all(perfect(S, 2, in_turn) for k in range(2, m + N + 1) for S in itertools.combinations(T, k))
        for p in itertools.product(range(1, m), repeat=3):
            if sum(p) != m + 1:
                continue
            found = Counter()
            for S in itertools.combinations(T, m):
                W = next(W for W, q in types(S, 2, in_turn).items() if q == tuple(x - 1 for x in p))
                c = [0, 0, 0]
                for r in T:
                    if r not in S:
                        c[in_turn(W, r)] += 1
                found[tuple(c)] += 1
            for c in itertools.product(range(N + 1), repeat=3):
                if sum(c) == N:
                    assert found[c] == comb(p[0] - 1 + c[0], c[0]) * comb(p[1] - 1 + c[1], c[1]) * comb(p[2] - 1 + c[2], c[2])
        sets += 1
print('4. cuts made in turn:', sets, 'random point sets, counting lemma exact for all block sizes and counts')
