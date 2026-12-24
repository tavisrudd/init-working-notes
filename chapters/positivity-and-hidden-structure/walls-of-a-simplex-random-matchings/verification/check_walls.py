"""Exact checks of small cases, in integers and rational numbers. Standard library only.

A. Tetrahedra with rational vertices. The part of each wall from which the perpendicular ray leaves through a given wall is
   computed by clipping a triangle, without the formula of the text. The product of the two shares is compared with cos^2.
B. All connected graphs with a cycle and 3 to 6 vertices, edge probabilities 1/4, 1/2, 3/4, 1 (labels 3, 4, 6, infinity):
   those with a 1-dependent random matching. Criterion: the only possible law has no negative probability.
C. Trees with all labels 3: the generating function of the number of pairs against the characteristic polynomial of the
   product of the generators, at more points than the degree. For E8 this polynomial is the cyclotomic one of order 30.

Replay: python3 check_walls.py   (output: check_walls.txt)
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import random


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def minus(u, v):
    return [a - b for a, b in zip(u, v)]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


# ---------- A ----------
def clip(polygon, f):
    """The part of a convex polygon where the affine function f is <= 0."""
    out = []
    for i, p in enumerate(polygon):
        q = polygon[(i + 1) % len(polygon)]
        fp, fq = f(p), f(q)
        if fp <= 0:
            out.append(p)
        if fp * fq < 0:
            out.append([a + (b - a) * fp / (fp - fq) for a, b in zip(p, q)])
    return out


def area2(polygon):
    return abs(sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(polygon, polygon[1:] + polygon[:1])))


def view(P):
    """Shares s[a][b] and the numbers -<N_a,N_b>, N_a the outward normal of the wall opposite to the vertex a, not normalised."""
    N, d = [], []
    for a in range(4):
        x, y, z = (P[i] for i in range(4) if i != a)
        m = cross(minus(y, x), minus(z, x))
        if dot(m, minus(P[a], x)) > 0:
            m = [-c for c in m]
        N.append(m)
        d.append(dot(m, x))
    s = [[F(0)] * 4 for _ in range(4)]
    for a in range(4):
        x, y, z = (P[i] for i in range(4) if i != a)
        slope = [-dot(N[c], N[a]) for c in range(4)]
        ahead = [c for c in range(4) if c != a and slope[c] > 0]

        def leave(c, u):
            """Time at which the ray from the point x+u0(y-x)+u1(z-x) reaches the plane of the wall c."""
            point = [p + u[0] * (q - p) + u[1] * (r - p) for p, q, r in zip(x, y, z)]
            return (d[c] - dot(N[c], point)) / F(slope[c])
        for b in ahead:
            part = [[F(0), F(0)], [F(1), F(0)], [F(0), F(1)]]
            for c in ahead:
                if c != b:
                    part = clip(part, lambda u: leave(b, u) - leave(c, u))
            s[a][b] = area2(part)
    return s, [[-dot(N[a], N[b]) for b in range(4)] for a in range(4)], [dot(m, m) for m in N]


def part_a():
    rng = random.Random(1)
    good = bad = 0
    pairs = list(combinations(range(4), 2))
    base = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    while good < 200 or bad < 200:
        if rng.random() < .3:       # three edges in a row, orthogonal to each other
            x, y, z = (rng.randint(1, 9) for _ in range(3))
            P = [[0, 0, 0], [x, 0, 0], [x, y, 0], [x, y, z]]
        else:                       # a regular tetrahedron with moved vertices
            r = rng.choice((3, 12))
            P = [[10 * c + rng.randint(-r, r) for c in v] for v in base]
        if dot(minus(P[1], P[0]), cross(minus(P[2], P[0]), minus(P[3], P[0]))) == 0:
            continue
        P = [[F(c) for c in v] for v in P]
        s, g, sq = view(P)
        assert all(sum(row) == 1 for row in s)
        both = {(a, b): s[a][b] * s[b][a] for a, b in pairs}
        cos2 = {(a, b): F(g[a][b] ** 2) / (sq[a] * sq[b]) if g[a][b] > 0 else F(0) for a, b in pairs}
        if all(g[a][b] >= 0 for a, b in pairs):
            if good < 200:
                good += 1
                assert both == cos2
        elif bad < 200:
            bad += 1
            assert all(both[e] <= cos2[e] for e in pairs) and both != cos2
    print(f'A. {good} nonobtuse tetrahedra: the probability is cos^2 for every pair.')
    print(f'   {bad} obtuse tetrahedra: at most cos^2 for every pair, and less for some pair with an acute angle.')


# ---------- B ----------
def empty(edges, p, used=0):
    """Sum over the matchings that avoid the vertices in the bit set used, with signs: the probability of no edge there."""
    total, rest = F(1), [e for e in edges if not used & (1 << e[0] | 1 << e[1])]
    for i, (a, b) in enumerate(rest):
        total -= p[a, b] * empty(rest[i + 1:], p, used | 1 << a | 1 << b)
    return total


def possible(edges, p):
    """No negative probability: for each matching M the graph without the vertices of M has empty >= 0."""
    seen = set()

    def rec(i, used):
        if used not in seen:
            seen.add(used)
            if empty(edges, p, used) < 0:
                return False
        return all(used & (1 << a | 1 << b) or rec(j + 1, used | 1 << a | 1 << b)
                   for j, (a, b) in enumerate(edges[i:], i))
    return rec(0, 0)


def connected(n, edges):
    reached, todo = {0}, [0]
    while todo:
        v = todo.pop()
        for a, b in edges:
            for x, y in ((a, b), (b, a)):
                if x == v and y not in reached:
                    reached.add(y)
                    todo.append(y)
    return len(reached) == n


def name(n, edges, label):
    """The least relabelling, as a name for the isomorphism class."""
    return min(tuple(sorted((*sorted((s[a], s[b])), label[a, b]) for a, b in edges)) for s in permutations(range(n)))


def part_b():
    prob = {3: F(1, 4), 4: F(1, 2), 6: F(3, 4), 0: F(1)}
    print('B. Labelled graphs with a cycle that have a 1-dependent random matching (0 stands for infinity):')
    for n in range(3, 7):
        found, every = set(), list(combinations(range(n), 2))
        for k in range(n, len(every) + 1):
            for edges in combinations(every, k):
                if not connected(n, edges) or not possible(edges, dict.fromkeys(edges, F(1, 4))):
                    continue                        # larger probabilities are then impossible too
                for labels in product(prob, repeat=k):
                    label = dict(zip(edges, labels))
                    if possible(edges, {e: prob[m] for e, m in label.items()}):
                        found.add(name(n, edges, label))
        for graph in sorted(found):
            edges = [e[:2] for e in graph]
            value = empty(edges, {e[:2]: prob[e[2]] for e in graph})
            print(f'   {n} vertices:', ' '.join(f'{a}-{b}({m})' for a, b, m in graph), f' P(no edge) = {value}')


# ---------- C ----------
def det(M):
    M, value = [list(map(F, row)) for row in M], F(1)
    for i in range(len(M)):
        k = next((k for k in range(i, len(M)) if M[k][i]), None)
        if k is None:
            return F(0)
        if k != i:
            M[i], M[k], value = M[k], M[i], -value
        value *= M[i][i]
        for r in range(i + 1, len(M)):
            q = M[r][i] / M[i][i]
            M[r] = [x - q * y for x, y in zip(M[r], M[i])]
    return value


def star(*arms):
    edges, k = [], 1
    for arm in arms:
        last = 0
        for _ in range(arm):
            edges.append((last, k))
            last, k = k, k + 1
    return k, edges


def coxeter(n, edges):
    """Matrix of the product of the generators in the basis of the roots, in the order of the vertices."""
    c = [[int(i == j) for j in range(n)] for i in range(n)]
    for a in range(n):          # r_a changes only the coefficient of the root a: -x_a plus the sum over the neighbours
        near = [b for e in edges for b in e if a in e and b != a]
        c[a] = [-c[a][j] + sum(c[b][j] for b in near) for j in range(n)]
    return c


def part_c():
    trees = {f'A{n}': star(n - 1) for n in range(2, 9)}
    trees |= {f'D{n}': star(1, 1, n - 3) for n in range(4, 9)}
    trees |= {'E6': star(1, 2, 2), 'E7': star(1, 2, 3), 'E8': star(1, 2, 4)}
    trees |= {'~D4': star(1, 1, 1, 1), '~E6': star(2, 2, 2), '~E7': star(1, 3, 3), '~E8': star(1, 2, 5)}
    for tree, (n, edges) in trees.items():
        c = coxeter(n, edges)
        chi = lambda z: det([[z * (i == j) - c[i][j] for j in range(n)] for i in range(n)])
        for k in range(n + 1):
            s = F(k, n + 1)
            left = empty(edges, dict.fromkeys(edges, (1 - s * s) / 4))      # mean of (s^2)^N
            assert left == ((1 + s) / 2) ** n * chi((1 - s) / (1 + s)), tree
        if tree == 'E8':
            assert all(chi(F(z)) == z**8 + z**7 - z**5 - z**4 - z**3 + z + 1 for z in range(9))
            print('C. E8: the characteristic polynomial is the cyclotomic one of order 30,',
                  'P(no pair) =', empty(edges, dict.fromkeys(edges, F(1, 4))))
    print('   The generating function agrees for', ' '.join(trees))


part_a()
part_b()
part_c()
