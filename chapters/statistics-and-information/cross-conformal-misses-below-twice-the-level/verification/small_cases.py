"""Small cases in exact arithmetic. No proof in the chapter uses them.
Replay: python3 -B small_cases.py   (standard library, a few seconds). The output must equal small_cases.txt.
1. The example of the introduction: five points, two folds of two.
2. The conflict matrix A of the pairs (new point, folds): row sums nR, and A + mu R I is positive semidefinite and singular,
   by an exact elimination; so the least eigenvalue is -mu R.
3. A score that depends on the number of the fold: miss probability 1/2 for two folds of one point.
4. Two folds: builds the rules in the proof of the exact worst case for folds of 2, 3 and 4 points and counts the misses.
5. The inverse of the inclusion matrix, the constants c_K, and the mixture behind 27/16 for three folds."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, lcm


def pairings(points, m):                    # partitions of a tuple into blocks of m elements
    if not points:
        yield ()
        return
    for rest in combinations(points[1:], m - 1):
        block = (points[0],) + rest
        for more in pairings(tuple(x for x in points if x not in block), m):
            yield (block,) + more


# 1
matching = [((1, 2), (3, 4)), ((1, 3), (2, 5)), ((1, 4), (3, 5)), ((1, 5), (2, 4)), ((2, 3), (4, 5))]
first = {fold: (set(range(1, 6)) - set(a) - set(b)).pop() for a, b in matching for fold in (a, b)}
assert len(first) == 10
stars = [(z, p) for z in range(1, 6) for p in pairings(tuple(x for x in range(1, 6) if x != z), 2)]
missed = sum(all(first[fold] == z for fold in p) for z, p in stars)
print(f"five points, two folds of two: the new point is first in both models in {missed} of {len(stars)} cases")

# 2
for K, m in ((2, 2), (2, 3), (3, 2), (4, 1)):
    n = K*m
    S = [(z, p) for z in range(n + 1) for p in pairings(tuple(x for x in range(n + 1) if x != z), m)]
    B = [{frozenset(b + (z,)) for b in p} for z, p in S]
    A = [[F(int(S[i][0] != S[j][0] and bool(B[i] & B[j]))) for j in range(len(S))] for i in range(len(S))]
    R = sum(1 for _ in pairings(tuple(range(n - m)), m))
    assert all(sum(row) == n*R for row in A)
    mu = F(n - 2, n - m - 1) if m > 1 else F(1)
    for i in range(len(S)):
        A[i][i] += mu*R
    zero = 0
    for i in range(len(S)):                 # symmetric elimination: every pivot >= 0, and a zero pivot has a zero row
        d = A[i][i]
        assert d >= 0
        if d == 0:
            zero += 1
            assert not any(A[i][i:])
            continue
        for j in range(i + 1, len(S)):
            if A[i][j]:
                c = A[i][j]/d
                for k in range(j, len(S)):
                    if A[i][k]:
                        A[j][k] -= c*A[i][k]
    assert zero > 0
    print(f"K={K} m={m}: {len(S)} pairs, R={R}, least eigenvalue {-mu*R}")

# 3
above = {(0, 0, 1), (0, 1, 2), (0, 2, 0), (1, 1, 0), (1, 2, 1), (1, 0, 2)}     # (fold, higher point, lower point)
hits = sum((0, z, a) in above and (1, z, b) in above for z, a, b in permutations(range(3)))
print(f"score that depends on the number of the fold: {hits} of 6")


# 4
def two_factor(adj):                        # Euler orientation, then a perfect matching of out-copies and in-copies
    left, out = {v: set(w) for v, w in adj.items()}, {v: [] for v in adj}
    for s in adj:
        while left[s]:
            v = s
            while True:
                w = min(left[v])
                left[v].discard(w)
                left[w].discard(v)
                out[v].append(w)
                v = w
                if v == s:
                    break
    into = {}

    def augment(v, seen):
        for w in out[v]:
            if w not in seen:
                seen.add(w)
                if w not in into or augment(into[w], seen):
                    into[w] = v
                    return True
        return False
    assert all(augment(v, set()) for v in adj)
    return [(v, w) for w, v in into.items()]


def hamilton(adj):                          # rotations of a path with a fixed pseudo-random sequence
    x, path = 1, [min(adj)]
    while True:
        end = path[-1]
        free = [w for w in adj[end] if w not in path]
        if not free and len(path) == len(adj) and path[0] in adj[end]:
            return path
        x = (1103515245*x + 12345) % 2**31
        choice = free or adj[end]
        w = choice[(x >> 8) % len(choice)]
        if free:
            path.append(w)
        else:
            i = path.index(w)
            path[i + 1:] = path[i + 1:][::-1]


def perfect_matching(adj, left):
    if not left:
        return []
    v = min(left, key=lambda u: (sum(w in left for w in adj[u]), u))
    for w in adj[v]:
        if w in left:
            r = perfect_matching(adj, left - {v, w})
            if r is not None:
                return [(v, w)] + r
    return None


for m in (2, 3, 4):
    V = list(combinations(range(2*m + 1), m))
    adj = {v: [w for w in V if not set(v) & set(w)] for v in V}
    E = [(v, w) for v in V for w in adj[v] if v < w]
    for l in range(1, m + 2):
        rank, rest = {v: {} for v in V}, {v: list(adj[v]) for v in V}

        def take(v, w):
            rest[v].remove(w)
            rest[w].remove(v)
        if m % 2 == 0:
            middle = aside = perfect_matching(adj, frozenset(V))
        elif l % 2:
            h = hamilton(adj)
            aside = [(h[i - 1], h[i]) for i in range(len(h))]
            middle = [(h[i], h[i + 1]) for i in range(0, len(h) - 1, 2)]
        else:
            middle = aside = []
        for v, w in aside:
            take(v, w)
        if l % 2:
            for v, w in middle:
                rank[v][w] = rank[w][v] = (l - 1)//2
        for a in range(l//2):
            for v, w in two_factor(rest):
                take(v, w)
                rank[v][w], rank[w][v] = a, l - 1 - a
        for v in V:
            unused = [r for r in range(m + 1) if r not in rank[v].values()]
            for w in adj[v]:
                if w not in rank[v]:
                    rank[v][w] = unused.pop(0)
            assert sorted(rank[v].values()) == list(range(m + 1))
        count = sum(rank[v][w] + rank[w][v] <= l - 1 for v, w in E)
        assert count == l*len(V)//2
        print(f"two folds of {m}, l={l}: {count} of {len(E)} = {F(count, len(E))}, nominal {F(l, 2*m + 1)}")

# 5
for K in (2, 3, 4, 5):
    g = [F((-1)**j, K*comb(K - 1, j)) for j in range(K)]
    J, I = list(combinations(range(2*K - 1), K - 1)), list(combinations(range(2*K - 1), K))
    for a in J:
        assert sum(abs(g[len(set(a) - set(i))]) for i in I) == F(2**K - 1, K)
        for b in J:
            assert sum(g[len(set(a) - set(i))] for i in I if set(b) <= set(i)) == (a == b)
    L = lcm(*range(1, K + 1))
    assert K*lcm(*(comb(K - 1, j) for j in range(K))) == L
    print(f"K={K}: c_K = {F(K, 2*(2**K - 1)*L)}")
print(f"K=10: c_K = {float(F(10, 2*1023*lcm(*range(1, 11)))):.2e}")

lines = [(F(1), lambda t: 3 - 2*t, lambda t: t, F(1), F(3, 2)), (F(3, 4), lambda t: 3 - 2*t, lambda t: t, F(0), F(3, 4)),
         (F(1, 8), lambda t: t, lambda t: t, F(3, 4), F(1))]                # mass, psi_0, psi_1, range of t, in units of a
value = F(0)
for mass, p0, p1, lo, hi in lines:
    assert all(p0(t) + 2*p1(t) <= 3 for t in (lo, hi))
    value += mass*(F(3, 4) + F(1, 4)*all(3*p0(t) <= 3 for t in (lo, hi)))
for lo, hi in ((F(0), F(3, 4)), (F(3, 4), F(1)), (F(1), F(3, 2)), (F(3, 2), F(3))):
    d = F(0)
    for mass, p0, p1, s, t in lines:
        for p in (p0, p1):
            x, y = sorted((p(s), p(t)))
            d += mass/2*max(F(0), min(y, hi) - max(x, lo))/(y - x)
    print(f"three folds: density {d/(hi - lo)} on [{lo},{hi}]")
print("three folds: factor", value)
