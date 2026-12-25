"""Exact check of the network for which condition (R) of Jaksic, Pillet and Shirikyan fails.

Everything is rational arithmetic with the Python standard library; decimals are only printed. The matrices M and Y and the vector v
are stated below and checked, not computed. With alpha = 14/9 and the notation of the proposition "Condition (R) can fail":
 1  the data satisfy the structural constraints, and F is Hurwitz;
 2  det(i w - H) = p(w^2), and p(u) = (u^2 - 223u/128 + 2/9)^2 + q(u) with a positive definite quadratic q, so p > 0 on the real line;
 3  M is the stationary covariance, and X_1 = theta M^-1 theta solves its Riccati equation;
 4  R(Y) > 0 for the Riccati expression R of X_{1-alpha}, and the closed loop at Y is Hurwitz;
 5  v^T (Y + alpha X_1) v < 0.
Run: python3 -B condition_r.py
"""
from fractions import Fraction as Q

ALPHA = Q(14, 9)


def mat(rows, d=1):
    return [[Q(x) / d for x in r] for r in rows]


def diag(*d):
    return [[Q(d[i]) if i == j else Q(0) for j in range(len(d))] for i in range(len(d))]


def mul(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = [[sum(a * b for a, b in zip(r, c)) for c in zip(*m)] for r in out]
    return out


def lin(*terms):
    """sum of c * X over the pairs (c, X)"""
    n, m = len(terms[0][1]), len(terms[0][1][0])
    return [[sum(c * X[i][j] for c, X in terms) for j in range(m)] for i in range(n)]


def tr(X):
    return [list(c) for c in zip(*X)]


def det(X):
    X, d = [r[:] for r in X], Q(1)
    for k in range(len(X)):
        p = next((i for i in range(k, len(X)) if X[i][k]), None)
        if p is None:
            return Q(0)
        if p != k:
            X[k], X[p], d = X[p], X[k], -d
        d *= X[k][k]
        for i in range(k + 1, len(X)):
            f = X[i][k] / X[k][k]
            X[i] = [a - f * b for a, b in zip(X[i], X[k])]
    return d


def inverse(X):
    n = len(X)
    A = [r[:] + e for r, e in zip(X, diag(*[1] * n))]
    for k in range(n):
        p = next(i for i in range(k, n) if A[i][k])
        A[k], A[p] = A[p], A[k]
        A[k] = [a / A[k][k] for a in A[k]]
        for i in range(n):
            if i != k:
                A[i] = [a - A[i][k] * b for a, b in zip(A[i], A[k])]
    return [r[n:] for r in A]


def minors(X):
    return [det([r[:k] for r in X[:k]]) for k in range(1, len(X) + 1)]


def positive(X):
    return X == tr(X) and all(m > 0 for m in minors(X))


def charpoly(X):
    """coefficients of det(r - X), leading one first (Faddeev and LeVerrier)"""
    n, c, N = len(X), [Q(1)], diag(*[0] * len(X))
    for k in range(1, n + 1):
        N = lin((1, mul(X, N)), (c[-1], diag(*[1] * n)))
        c.append(-sum(mul(X, N)[i][i] for i in range(n)) / k)
    return c


def hurwitz(X):
    """all eigenvalues of a 4 x 4 matrix in the open left half-plane (Routh and Hurwitz)"""
    _, a, b, c, d = charpoly(X)
    return min(a, b, c, d) > 0 and a * b * c > c * c + a * a * d


# data: spring matrix K, friction g, temperatures s; Q s^-2 Q^T = diag(g/s, 0)
K, g, s = [[Q(1), Q(1)], [Q(0), Q(1, 2)]], [Q(1, 4), Q(2)], [Q(4), Q(1)]
F = mat([[-g[0] / 2, 0, -K[0][0], -K[1][0]], [0, -g[1] / 2, -K[0][1], -K[1][1]], [*K[0], 0, 0], [*K[1], 0, 0]])
B, C = diag(g[0] * s[0], g[1] * s[1], 0, 0), diag(g[0] / s[0], g[1] / s[1], 0, 0)
theta = diag(-1, -1, 1, 1)
ZERO = diag(0, 0, 0, 0)
M = mat([[4852, -192, 864, 432], [-192, 3805, -864, 0], [864, -864, 4552, -150], [432, 0, -150, 4105]], 2941)
Y = mat([[-204, 8, 23, 12], [8, -195, -26, 0], [23, -26, -207, -1], [12, 0, -1, -192]], 300)
v = mat([[2], [-1], [-2], [0]])


def drift(a):
    return lin((1 - a, F), (-a, tr(F)))


def riccati(X, a):
    A = drift(a)
    return lin((1, mul(X, B, X)), (-1, mul(X, A)), (-1, mul(tr(A), X)), (-a * (1 - a), C))


# 1
assert lin((1, F), (1, tr(F))) == diag(-g[0], -g[1], 0, 0) and mul(theta, F, theta) == tr(F)
assert det(lin((1, F), (-1, tr(F)))) != 0 and hurwitz(F)
cols = [[r[:2] for r in B]]
for _ in range(3):
    cols.append(mul(F, cols[-1]))
ctrl = [sum((c[i] for c in cols), []) for i in range(4)]
assert det(mul(ctrl, tr(ctrl))) != 0
print('1 constraints, controllability, F Hurwitz: ok')

# 2
A = drift(ALPHA)
top = [r + [-x for x in b] for r, b in zip(A, B)]
low = [[-ALPHA * (1 - ALPHA) * x for x in c] + [-x for x in r] for c, r in zip(C, tr(A))]
c = charpoly(top + low)
assert not any(c[1::2])
p = [c[0], -c[2], c[4], -c[6], c[8]]
print('2 p(u) coefficients from u^4 down:', *p)
assert p[0] == 1 and p[4] == det(F) ** 2
h, e = p[1] / 2, Q(2, 9)
q = [p[2] - h * h - 2 * e, p[3] - 2 * h * e, p[4] - e * e]
print('  q(u) coefficients:', *q, ' discriminant:', q[1] ** 2 - 4 * q[0] * q[2])
assert q[0] > 0 and q[1] ** 2 < 4 * q[0] * q[2]

# 3
assert positive(M) and lin((1, mul(F, M)), (1, mul(M, tr(F))), (1, B)) == ZERO
X1 = mul(theta, inverse(M), theta)
assert riccati(X1, Q(1)) == ZERO
print('3 M and X_1: ok')

# 4
R = riccati(Y, 1 - ALPHA)
assert positive(R)
print('4 leading minors of R(Y): ', *['%.3e' % float(m) for m in minors(R)])
assert hurwitz(lin((1, drift(1 - ALPHA)), (-1, mul(B, Y))))
print('  closed loop at Y Hurwitz: ok')

# 5
y, x = mul(tr(v), Y, v)[0][0], mul(tr(v), X1, v)[0][0]
print('5 v^T Y v = %s, v^T X_1 v = %s, v^T (Y + alpha X_1) v = %s = %.4f' % (y, x, y + ALPHA * x, float(y + ALPHA * x)))
assert y + ALPHA * x < 0
print('all assertions passed')
