"""Exact check of the triangle certificates certificates/triangle-*.json. Integers and fractions only, standard library only.

usage: check_triangles.py certificates/triangle-3.json [more files]

A pair (x,y) of points has the colour (g(x,y), g(y,x)) with values g in {0,...,h-1}, and L(j) = log2(h-j). For three points put
  obj = mean over the 6 orders (x,y,z) of g(x,y) g(y,z) L(g(x,z)).
A file holds a symmetric matrix Q on colours, in the coordinates
  v(I,I) - v(J,J),  v(i,i) for i not in {I,J},  v(i,j) + v(j,i) for i < j      (matrix X / denominator), and
  v(i,j) - v(j,i) for i < j                                                     (matrix Y / denominator),
except that the first diagonal entry of X is lam - I^2 L(I), with lam = (I^2 L(I) + J^2 L(I) + 2 I J L(J)) / 4. Checked for each file:
  (1) both matrices are positive definite, so Q is positive semidefinite;
  (2) for all coloured triples: slack = lam - obj - (1/3) sum over the points x of Q[c(x,y), c(x,z)] >= 0. The triples with slack 0 are
      printed as (g(1,2), g(1,3), g(2,1), g(2,3), g(3,1), g(3,2)), one for each class under permutation of the points and reversal of g.
Files *-at-most.json have two more values of g: h (all morphisms are generators) and h+1 (empty hom-set). Then the triples are left out in
which some g(x,z) is h or h+1 while Hom(x,y) and Hom(y,z) are nonempty.
The slack is an integer linear form in 1, log2(2), ..., log2(h). It is 0 if all coefficients vanish; otherwise a positive lower bound is
computed from the enclosure floor(log2(k^m)) <= m log2(k) <= floor(log2(k^m)) + 1 with m = 2^14."""
import itertools
import json
import sys
from fractions import Fraction as F
from math import floor

BITS = 14


def enclosure(k):
    a = (k ** (1 << BITS)).bit_length() - 1
    return F(a, 1 << BITS), F(a + (0 if k & (k - 1) == 0 else 1), 1 << BITS)


def positive_definite(M):
    M = [r[:] for r in M]
    n = len(M)
    for i in range(n):
        if M[i][i] <= 0:
            return False
        for j in range(i + 1, n):
            f = M[j][i] / M[i][i]
            if f:
                for k in range(j, n):
                    M[k][j] -= f * M[k][i]
    return True


def check(name):
    data = json.load(open(name))
    h, I, J, D, at_most = data['h'], data['I'], data['J'], data['denominator'], data['atmost']
    q = h + 2 if at_most else h
    logs = {k: enclosure(k) for k in range(1, h + 1)}
    # A linear form is a list: coefficient 0 is the constant, coefficient k belongs to log2(k). All forms are multiplied by 12 D.
    lam = [0] * (h + 1)
    lam[h - I] += 3 * D * (I * I + J * J)
    lam[h - J] += 3 * D * 2 * I * J
    corner = lam[:]
    corner[h - I] -= 12 * D * I * I

    def lower(f):
        return sum((v * logs[k][0 if v > 0 else 1] for k, v in enumerate(f) if k and v), F(f[0]))
    pairs = [(i, j) for i in range(q) for j in range(i, q)]
    strict = [(i, j) for i in range(q) for j in range(i + 1, q)]
    row = {p: k for k, p in enumerate(strict)}
    place, n = {(I, I): (0, 1), (J, J): (0, -1)}, 1
    for p in pairs:
        if p not in place:
            place[p] = (n, 1)
            n += 1
    X, Y = data['X'], data['Y']
    assert len(X) == n and len(Y) == len(strict)

    def x_entry(i, j):
        return X[max(i, j)][min(i, j)]

    def y_entry(i, j):
        return Y[max(i, j)][min(i, j)]
    full = [[F(x_entry(i, j), D) for j in range(n)] for i in range(n)]
    full[0][0] = lower(corner) / (12 * D)    # a lower bound of the true entry is enough for positivity
    assert positive_definite(full)
    assert positive_definite([[F(y_entry(i, j), D) for j in range(len(Y))] for i in range(len(Y))])

    orders = list(itertools.permutations(range(3)))
    edges = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
    index = {e: k for k, e in enumerate(edges)}
    symmetries = ([[index[p[a], p[b]] for a, b in edges] for p in orders] + [[index[p[b], p[a]] for a, b in edges] for p in orders])
    count, tight, least = 0, [], None
    for colouring in itertools.product(range(q), repeat=6):
        if any(tuple(colouring[i] for i in s) < colouring for s in symmetries):
            continue    # another member of the class is tested
        g = dict(zip(edges, colouring))
        slack, forbidden = lam[:], False
        for x, y, z in orders:
            a, b, c = g[x, y], g[y, z], g[x, z]
            if a <= h and b <= h:
                if c >= h:
                    forbidden = True
                    break
                slack[h - c] -= 2 * D * a * b
        if forbidden:
            continue
        count += 1
        for x in range(3):
            y, z = [v for v in range(3) if v != x]
            u, v = (g[x, y], g[y, x]), (g[x, z], g[z, x])
            su, sv = tuple(sorted(u)), tuple(sorted(v))
            (a, s), (b, r) = place[su], place[sv]
            if a == b == 0:
                for k in range(h + 1):
                    assert corner[k] % 3 == 0
                    slack[k] -= s * r * corner[k] // 3
            else:
                slack[0] -= 4 * s * r * x_entry(a, b)
            if u[0] != u[1] and v[0] != v[1]:
                slack[0] -= 4 * (1 if u[0] < u[1] else -1) * (1 if v[0] < v[1] else -1) * y_entry(row[su], row[sv])
        slack[1] = 0    # log2(1) = 0
        if not any(slack):
            tight.append(colouring)
            continue
        bound = lower(slack)
        assert bound > 0, (name, colouring)
        least = bound if least is None else min(least, bound)
    # The tight triples: all pairs coloured (I,I), or one (I,I) and two (J,J), and for I = 0 also all pairs coloured (J,J).
    expected = [(I,) * 6, (I, J, I, J, J, J)] + ([(J,) * 6] if I == 0 else [])
    assert tight == expected
    print(f"h={h}{', at most' if at_most else ''}: verified, {count} classes of triples, Lambda = "
          f"({I * I + J * J} log2({h - I}) + {2 * I * J} log2({h - J}))/4, other values of slack > "
          f"{floor(least / (12 * D) * 10**4) / 10**4:.4f}, slack 0 for", *tight)


for name in sys.argv[1:]:
    check(name)
print('all triangle certificates verified')
