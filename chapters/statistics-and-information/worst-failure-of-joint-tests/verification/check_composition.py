"""Exact checks on small examples of the constructions in the sections on combining a valid and a flawed experiment.

Run: python3 check_composition.py   (standard library only, about a second; the output must equal check_composition.txt)

All arithmetic is exact, in the field Q(sqrt5) with rational coefficients. What is checked:
  1. the pentagon: S(P) = 6/5 by enumerating independent sets, P' positive, the certificate for the upper bound 3/sqrt5,
     and the quotient of the diagonal statistic;
  2. the largest effect: from doubly nonnegative matrices Y, one of them with a zero row, the constructed P' is a positive
     kernel on at most as many outcomes, and the diagonal statistic has the quotient 1/tr(MY);
  3. graphs: the step from Y to a matrix that vanishes at the edges, on two regular graphs;
  4. harmless experiments: for a pentagon kernel and the Horn matrix, the extension to constant row sums, the
     witness kernel P, its nonnegativity, the exact value of S(P) by enumerating supports, the bound S(P) <= 1/u, and
     the strict inequality S(PxP') > 1/u.
This tests the constructions. It is not a proof of the general statements, and no proof uses it.
In the code M and N are the matrices of the flawed and of the valid experiment.
"""
from fractions import Fraction as Fr
from itertools import combinations


class K:
    """a + b*sqrt(5) with rational a, b."""

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, K) else K(x)

    def __add__(self, o):
        o = K.of(o)
        return K(self.a + o.a, self.b + o.b)

    def __mul__(self, o):
        o = K.of(o)
        return K(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __neg__(self):
        return K(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-K.of(o))

    def __rsub__(self, o):
        return K.of(o) - self

    def __truediv__(self, o):
        o = K.of(o)
        norm = o.a ** 2 - 5 * o.b ** 2
        return self * K(o.a / norm, -o.b / norm)

    def __rtruediv__(self, o):
        return K.of(o) / self

    __radd__, __rmul__ = __add__, __mul__

    def sign(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 5 * b * b          # opposite signs, and d != 0
        return (1 if d > 0 else -1) * (1 if a > 0 else -1)

    def __eq__(self, o):
        return (self - o).sign() == 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    def __repr__(self):
        return f'{self.a}+{self.b}*sqrt5' if self.b else f'{self.a}'


def matrix(n, m, f):
    return [[K.of(f(i, j)) for j in range(m)] for i in range(n)]


def mul(X, Y):
    return [[sum((x * y for x, y in zip(row, col)), K(0)) for col in zip(*Y)] for row in X]


def dot(X, Y):
    return sum((x * y for r, s in zip(X, Y) for x, y in zip(r, s)), K(0))


def transpose(X):
    return [list(c) for c in zip(*X)]


def nonneg(X):
    return all(x >= 0 for r in X for x in r)


def psd(X):
    """Exact test by symmetric elimination; a zero pivot needs a zero row."""
    X = [r[:] for r in X]
    n = len(X)
    for i in range(n):
        if X[i][i] < 0 or (X[i][i] == 0 and any(X[i][j] != 0 for j in range(i, n))):
            return False
        if X[i][i] == 0:
            continue
        for j in range(i + 1, n):
            c = X[j][i] / X[i][i]
            for k in range(i, n):
                X[j][k] = X[j][k] - c * X[i][k]
    return True


def quotient(M, N, F):
    """Quotient of F for the product of the kernels with joint matrices M and N; None if infinite."""
    pi, rho = [sum(r, K(0)) for r in M], [sum(r, K(0)) for r in N]
    mean = sum((pi[x] * F[x][y] * rho[y] for x in range(len(M)) for y in range(len(N))), K(0))
    form = dot(M, mul(mul(F, N), transpose(F)))
    assert form >= 0
    return None if form == 0 else mean * mean / form


def alpha(A):
    n = len(A)
    return max(r for r in range(n + 1) for c in combinations(range(n), r)
               if all(A[x][y] == 0 for x, y in combinations(c, 2)))


ROOT5 = K(0, 1)
BETA = (ROOT5 - 1) / 2
I5 = matrix(5, 5, lambda i, j: i == j)
C5 = matrix(5, 5, lambda i, j: (i - j) % 5 in (1, 4))
B5 = matrix(5, 5, lambda i, j: (i - j) % 5 in (2, 3))
MP = matrix(5, 5, lambda i, j: (I5[i][j] + C5[i][j]) / 15)
MQ = matrix(5, 5, lambda i, j: (I5[i][j] + BETA * B5[i][j]) / (5 * ROOT5))


def check_pentagon():
    assert Fr(3 * alpha(C5), 5) == Fr(6, 5)
    assert nonneg(MQ) and psd(MQ) and dot(MQ, matrix(5, 5, lambda i, j: 1)) == 1
    R = matrix(5, 5, lambda i, j: I5[i][j] + BETA * C5[i][j] - 1 / ROOT5)
    assert psd(R)
    assert all(I5[i][j] + C5[i][j] == 1 / ROOT5 + R[i][j] + BETA * BETA * C5[i][j] for i in range(5) for j in range(5))
    q = quotient(MP, MQ, I5)
    assert q == 3 / ROOT5 and q > K(Fr(6, 5))
    print("pentagon: S(P) = 6/5, S(P') = 1, S(PxP') = 3/sqrt5 =", q)


def check_construction(M, Y):
    n = len(M)
    pi = [sum(r, K(0)) for r in M]
    c = sum((pi[x] * pi[y] * Y[x][y] for x in range(n) for y in range(n)), K(0))
    Y = matrix(n, n, lambda x, y: Y[x][y] / c)
    assert nonneg(M) and nonneg(Y) and psd(Y)
    N = matrix(n, n, lambda x, y: pi[x] * Y[x][y] * pi[y])
    keep = [x for x in range(n) if sum(N[x], K(0)) > 0]
    NQ = [[N[x][y] for y in keep] for x in keep]
    assert psd(NQ) and sum((v for r in NQ for v in r), K(0)) == 1
    F = matrix(n, len(keep), lambda x, j: 1 / pi[x] if x == keep[j] else 0)
    assert quotient(M, NQ, F) == 1 / dot(M, Y)
    # the inequality used for the upper bound, for some other statistics F: pi^T F N F^T pi >= (pi^T F rho)^2
    rho = [sum(r, K(0)) for r in NQ]
    for seed in range(5):
        F = matrix(n, len(keep), lambda x, j: (3 * x + 5 * j + seed * (x + 1) * (j + 2)) % 4)
        Z = mul(mul(F, NQ), transpose(F))
        mean = sum((pi[x] * F[x][j] * rho[j] for x in range(n) for j in range(len(keep))), K(0))
        assert dot(matrix(n, n, lambda x, y: pi[x] * pi[y]), Z) >= mean * mean
    print(f'largest effect: {n} outcomes, valid experiment with {len(keep)}, quotient 1/tr(MY) =', 1 / dot(M, Y))


def gram(V):
    return mul(V, transpose(V))


def check_edge_step(A, X):
    n = len(A)
    Z = [r[:] for r in X]
    for x, y in combinations(range(n), 2):
        if A[x][y] == 1:
            w = X[x][y]
            for i, j, s in ((x, x, 1), (y, y, 1), (x, y, -1), (y, x, -1)):
                Z[i][j] = Z[i][j] + s * w
    ones = matrix(n, n, lambda x, y: 1)
    closed = matrix(n, n, lambda x, y: (x == y) + A[x][y])
    assert nonneg(X) and psd(X) and nonneg(Z) and psd(Z)
    assert all(Z[x][y] == 0 for x in range(n) for y in range(n) if A[x][y] == 1)
    assert dot(ones, Z) == dot(ones, X) and sum((Z[x][x] for x in range(n)), K(0)) == dot(closed, X)
    print(f'graphs: edge step on {n} vertices, ratio', dot(ones, Z) / dot(closed, X))


def exact_inflation(M):
    """S(P) for a rational joint matrix M >= 0 of order n with uniform law and positive diagonal.

    1/S(P) is n^2 times the minimum of f^T M f over the simplex, and it is positive. On the support of a minimiser with
    the smallest support, M is nonsingular and f is a multiple of the solution g > 0 of Mg = 1, with quotient
    sum(g)/n^2. Every such g on any support gives a quotient, so the largest one is S(P).
    """
    n, best = len(M), Fr(0)
    assert all(x.b == 0 for r in M for x in r) and all(M[i][i] > 0 for i in range(n))
    for size in range(1, n + 1):
        for c in combinations(range(n), size):
            X = [[M[i][j].a for j in c] + [Fr(1)] for i in c]
            for i in range(size):
                p = next((r for r in range(i, size) if X[r][i] != 0), None)
                if p is None:
                    break
                X[i], X[p] = X[p], X[i]
                X[i] = [v / X[i][i] for v in X[i]]
                for r in range(size):
                    if r != i and X[r][i] != 0:
                        X[r] = [v - X[r][i] * w for v, w in zip(X[r], X[i])]
            else:
                if all(row[-1] > 0 for row in X):
                    best = max(best, sum(row[-1] for row in X) / n ** 2)
    return best


def check_witness():
    k, n = 5, 10
    # Horn matrix, copositive: x^T W x = (x0-x1+x2+x3-x4)^2 + 4 x1 x3 + 4 x2 (x4-x3), and W is invariant under
    # rotation, so x4 >= x3 may be assumed (some cyclically adjacent pair is in this order).
    W = matrix(k, k, lambda i, j: 1 - 2 * C5[i][j])
    s = [1, -1, 1, 1, -1]
    extra = {(1, 3): 2, (2, 4): 2, (2, 3): -2}
    assert all(W[i][j] == s[i] * s[j] + extra.get((min(i, j), max(i, j)), 0) for i in range(k) for j in range(k))
    # MQ has its zeros on the edges of C5; use the copy whose support is C5 so that <W,N> < 0.
    N = matrix(k, k, lambda i, j: (I5[i][j] + BETA * C5[i][j]) / (5 * ROOT5))
    assert psd(N) and dot(W, N) < 0
    r = [sum(row, K(0)) for row in W]
    total, big = sum(r, K(0)), K(2)
    assert all(big >= v for v in r) and total >= 0

    def entry(i, j):
        if i < k and j < k:
            return W[i][j]
        if i >= k and j >= k:
            return total / k if i == j else 0
        return (big - r[min(i, j)]) / k
    V = matrix(n, n, entry)
    assert all(sum(row, K(0)) == big for row in V)
    assert all(V[i][j] >= 0 for i in range(n) for j in range(n) if i >= k or j >= k)
    mu = K(1)                                     # least entry of W is -1
    for u in (2 * k * mu / (big + 2 * k * mu), K(Fr(99, 100))):
        M = matrix(n, n, lambda i, j: u / n ** 2 + (1 - u) / (n * big) * V[i][j])
        assert nonneg(M) and all(sum(row, K(0)) == Fr(1, n) for row in M)
        q = quotient(M, N, matrix(n, k, lambda i, j: i == j))
        value = exact_inflation(M)
        assert K(value) <= 1 / u and q > 1 / u
        print('harmless experiments: witness with u =', u, 'has S(P) =', value, '<= 1/u =', 1 / u, "and S(PxP') >=", q)


def main():
    check_pentagon()
    M3 = [[K(Fr(v, 20)) for v in row] for row in ([1, 4, 2], [4, 1, 2], [2, 2, 2])]
    check_construction(M3, gram([[K(1), K(0)], [K(1), K(2)], [K(0), K(3)]]))
    check_construction(M3, gram([[K(1), K(2)], [K(0), K(0)], [K(3), K(1)]]))          # a zero row
    check_construction(MP, matrix(5, 5, lambda i, j: I5[i][j] + BETA * B5[i][j]))
    check_edge_step(C5, gram([[K(1), K(i % 3)] for i in range(5)]))
    prism = matrix(6, 6, lambda i, j: (i // 3 == j // 3 and i != j) or (i % 3 == j % 3 and i != j))
    check_edge_step(prism, gram([[K(i % 2), K(1), K(i % 4)] for i in range(6)]))
    check_witness()
    print('all checks passed')


if __name__ == '__main__':
    main()
