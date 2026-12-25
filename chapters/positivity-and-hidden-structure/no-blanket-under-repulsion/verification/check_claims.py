"""Exact checks (integers and rationals, no floating point) for the chapter on Markov blankets of repulsive laws.

A law on {0,1}^n is a dict pattern -> Fraction. "Repulsive" means Cov(X_i,X_e | X_A = a) <= 0 for all i, e, A and all patterns a of
positive probability. "Faithful" means that X_i and X_e are independent given X_A if and only if no path of nonzero covariances
joins i to e inside A+{i,e}.

 1  a strictly positive negatively associated law on {0,1}^4 with a blanket that does not split (the example in Section 2)
 2  the covariances of the 3 x 3 kernel in the remark on downward stability, all contexts of the third variable, and an entry of its inverse
 3  all 65535 uniform laws on nonempty families of subsets of a 4-set: every repulsive one is faithful, for all i, e, A
 4  the uniform spanning tree of K4: all independences
 5  exclusion with reservoirs on a path, a cycle and a star with four sites, all pairs and all conditioning sets
 6  the formula for the covariances on a chain, for N = 2, 3, 4
 7  the mean size of a conditional covariance never shrinks when a variable is added: 300 random determinantal laws, n = 4, seed 5

The text rests on checks 1 and 2. The others test theorems that are proved.
Usage: python3 -B check_claims.py
"""
from fractions import Fraction as F
from itertools import combinations, product
import random


def subsets(A):
    return [B for r in range(len(A) + 1) for B in combinations(A, r)]


def patterns(n):
    return list(product((0, 1), repeat=n))


def tables(P, i, e, A):
    """For each pattern a of A the four masses of (X_i,X_e) = 00, 01, 10, 11."""
    T = {}
    for s, p in P.items():
        T.setdefault(tuple(s[k] for k in A), [0, 0, 0, 0])[2 * s[i] + s[e]] += p
    return T


def covariances(P, i, e, A):
    """Pairs (det, mass) for the live patterns a. The covariance given a is det/mass^2."""
    return [(t[3] * t[0] - t[1] * t[2], sum(t)) for t in tables(P, i, e, A).values() if sum(t) > 0]


def phi(P, i, e, A):
    """E|Cov(X_i,X_e | X_A)| for a normalised law."""
    return sum(abs(d) / F(m) for d, m in covariances(P, i, e, A))


def analyse(P, n):
    """Is the law repulsive, is it faithful, and which triples (i,e,A) are independent."""
    ind = {}
    for i, e in combinations(range(n), 2):
        for A in subsets([k for k in range(n) if k not in (i, e)]):
            d = [x for x, _ in covariances(P, i, e, A)]
            if max(d) > 0:
                return False, None, None
            ind[i, e, A] = all(x == 0 for x in d)

    def joined(i, e, A):
        seen, todo = {i}, [i]
        while todo:
            u = todo.pop()
            for w in (*A, e):
                if w not in seen and not ind[min(u, w), max(u, w), ()]:
                    seen.add(w)
                    todo.append(w)
        return e in seen
    return True, all(ind[k] != joined(*k) for k in ind), ind


def det(M):
    M, d = [r[:] for r in M], F(1)
    for k in range(len(M)):
        j = next((j for j in range(k, len(M)) if M[j][k] != 0), None)
        if j is None:
            return F(0)
        if j != k:
            M[k], M[j] = M[j], M[k]
            d = -d
        d *= M[k][k]
        for j in range(k + 1, len(M)):
            c = M[j][k] / M[k][k]
            M[j] = [x - c * y for x, y in zip(M[j], M[k])]
    return d


def determinantal(K):
    n = len(K)
    return {s: det([[K[i][j] if s[i] else F(int(i == j)) - K[i][j] for j in range(n)] for i in range(n)]) for s in patterns(n)}


def solve(M, b):
    n, A = len(M), [r[:] + [b[k]] for k, r in enumerate(M)]
    for k in range(n):
        j = next(j for j in range(k, n) if A[j][k] != 0)
        A[k], A[j] = A[j], A[k]
        A[k] = [x / A[k][k] for x in A[k]]
        for j in range(n):
            if j != k and A[j][k] != 0:
                A[j] = [x - A[j][k] * y for x, y in zip(A[j], A[k])]
    return [r[n] for r in A]


def exclusion(n, edges, create, remove):
    """Stationary law of exclusion with unit exchange rates on the edges and the given creation and removal rates."""
    S = patterns(n)
    index = {s: k for k, s in enumerate(S)}
    M = [[F(0)] * len(S) for _ in S]

    def add(s, t, rate):
        M[index[t]][index[s]] += rate
        M[index[s]][index[s]] -= rate
    for s in S:
        for x, y in edges:
            t = list(s)
            t[x], t[y] = t[y], t[x]
            add(s, tuple(t), F(1))
        for x in range(n):
            t = list(s)
            t[x] = 1 - s[x]
            add(s, tuple(t), F(remove.get(x, 0) if s[x] else create.get(x, 0)))
    M[-1] = [F(1)] * len(S)
    return dict(zip(S, solve(M, [F(0)] * (len(S) - 1) + [F(1)])))


def increasing_events(m):
    """All increasing subsets of {0,1}^m except the empty and the full one."""
    points = patterns(m)
    for c in range(1, 2 ** len(points) - 1):
        s = {points[j] for j in range(len(points)) if c >> j & 1}
        if all(q in s for u in s for q in points if all(x <= y for x, y in zip(u, q))):
            yield s


def check1():
    p, a, b = [179, 298, 309, 214], [518, 636, 540, 133], [865, 430, 440, 489]
    P = {(i, e, k, l): F(p[2 * k + l], 1000) * F(a[2 * k + l] if i else 1000 - a[2 * k + l], 1000)
         * F(b[2 * k + l] if e else 1000 - b[2 * k + l], 1000) for i, e, k, l in patterns(4)}
    assert sum(P.values()) == 1 and min(P.values()) > 0
    U = {m: list(increasing_events(m)) for m in (1, 2, 3)}
    values = []
    for r in (1, 2, 3):
        for A in combinations(range(4), r):
            B = [j for j in range(4) if j not in A]
            for u, v in product(U[r], U[4 - r]):
                f = {s for s in P if tuple(s[j] for j in A) in u}
                g = {s for s in P if tuple(s[j] for j in B) in v}
                values.append(sum(P[s] for s in f & g) - sum(P[s] for s in f) * sum(P[s] for s in g))
    blanket = all(d == 0 for d, _ in covariances(P, 0, 1, (2, 3)))
    plain, repulsive = covariances(P, 0, 1, ())[0][0], analyse(P, 4)[0]
    print(f'1  covariances of increasing events: {len(values)}, largest {float(max(values)):.6f}')
    print(f'   X1, X2 independent given X3, X4: {blanket}; Cov(X1,X2) = {float(plain):.6f}; repulsive: {repulsive}')
    assert max(values) < 0 and blanket and plain != 0 and not repulsive


def check2():
    K = [[F(x, 100) for x in row] for row in ((11, 4, -10), (4, 29, -22), (-10, -22, 54))]
    P = determinantal(K)
    assert min(P.values()) > 0 and sum(P.values()) == 1
    for A in ((), (2,)):
        for a, t in sorted(tables(P, 0, 1, A).items()):
            c = (t[3] * t[0] - t[1] * t[2]) / sum(t) ** 2
            print(f'2  Cov(X1,X2{" | X3 = %d" % a if a else ""}) = {c}')
            if a == (0,):
                assert c == F(-10201, 1322500)
    entry = (K[0][2] * K[1][2] - K[0][1] * K[2][2]) / det(K)
    print(f'2  entry (1,2) of the inverse kernel = {entry}')
    assert entry == F(200, 4949) and analyse(P, 3)[:2] == (True, True)


def check3():
    S = patterns(4)
    repulsive = faithful = blankets = 0
    for b in range(1, 1 << 16):
        r, f, ind = analyse({s: 1 for k, s in enumerate(S) if b >> k & 1}, 4)
        if r:
            repulsive, faithful = repulsive + 1, faithful + f
            blankets += any(v and A for (_, _, A), v in ind.items())
    print(f'3  repulsive {repulsive}, faithful among them {faithful}, with an independence given a nonempty set {blankets}')
    assert repulsive == faithful


def check4():
    E, P = list(combinations(range(4), 2)), {}
    for T in combinations(range(6), 3):
        c = list(range(4))
        for k in T:
            x, y = c[E[k][0]], c[E[k][1]]
            c = [y if z == x else z for z in c]
        if len(set(c)) == 1:
            P[tuple(int(k in T) for k in range(6))] = F(1)
    r, f, ind = analyse(P, 6)
    found = sorted((E[i], E[e], A) for (i, e, A), v in ind.items() if v)
    print(f'4  trees {len(P)}, repulsive {r}, faithful {f}, all independences: {found}')
    assert len(P) == 16 and r and f and found == [((0, 1), (2, 3), ()), ((0, 2), (1, 3), ()), ((0, 3), (1, 2), ())]


def check5():
    graphs = {'path': [(0, 1), (1, 2), (2, 3)], 'cycle': [(0, 1), (1, 2), (2, 3), (3, 0)], 'star': [(0, 1), (0, 2), (0, 3)]}
    cases = (('2/3 and 1/4', {0: 2, 1: 1}, {0: 1, 1: 3}), ('1/3 and 1/3', {0: 1, 1: 2}, {0: 2, 1: 4}), ('1 and 0', {1: 1}, {3: 2}))
    for name, edges in graphs.items():
        for densities, create, remove in cases:
            r, f, ind = analyse(exclusion(4, edges, create, remove), 4)
            count = sum(ind.values())
            print(f'5  {name}, densities {densities}: repulsive {r}, faithful {f}, independent in {count} of {len(ind)} cases')
            assert r and f and count == (len(ind) if densities == '1/3 and 1/3' else 0)


def check6():
    a, b = F(2, 3), F(1, 4)
    for N in (2, 3, 4):
        P = exclusion(N, [(x, x + 1) for x in range(N - 1)], {0: a, N - 1: b}, {0: 1 - a, N - 1: 1 - b})
        for x, y in combinations(range(1, N + 1), 2):
            assert covariances(P, x - 1, y - 1, ())[0][0] == -F(x * (N + 1 - y), N * (N + 1) ** 2) * (a - b) ** 2
    print('6  covariances on the chain agree with the formula for N = 2, 3, 4')


def check7():
    rng, compared, n = random.Random(5), 0, 4
    for _ in range(300):
        B = [[F(rng.randint(-3, 3) * (rng.random() < .6)) for _ in range(n)] for _ in range(n)]
        L = [[sum(B[k][i] * B[k][j] for k in range(n)) / 4 for j in range(n)] for i in range(n)]
        P = {s: det([[L[i][j] if s[i] and s[j] else F(int(i == j and not s[i])) for j in range(n)] for i in range(n)])
             for s in patterns(n)}
        z = sum(P.values())
        P = {s: p / z for s, p in P.items()}
        assert analyse(P, n)[1]
        for i, e in combinations(range(n), 2):
            rest = [k for k in range(n) if k not in (i, e)]
            for A in subsets(rest):
                for k in rest:
                    if k not in A:
                        assert phi(P, i, e, A + (k,)) >= phi(P, i, e, A)
                        compared += 1
    print(f'7  comparisons {compared}, no failure')


if __name__ == '__main__':
    for check in (check1, check2, check3, check4, check5, check6, check7):
        check()
    print('all checks passed')
