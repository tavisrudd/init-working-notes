#!/usr/bin/env python3
"""Exact checks of the explicit devices of this chapter. Standard library, rational arithmetic, no search.

A device on M_d is tabulated by its values on the matrix units: T(k,l,i,j) = Phi(E_ij)_kl.

1. first power: for m = 2, 3 the device of the theorem on the first infinite power. It is unital and trace-symmetric,
   a witness gives the quotient 1 + 1/d, and the stated vector is a common zero for m copies.
2. qutrit: the map on M_3 is a device with the stated Kraus form, a witness gives the quotient 2, the sum of squares
   behind the upper bound is an identity, and the stated vector is a common zero for two copies.
3. threshold: the devices G_n, n = 3..12. Unital, trace-symmetric, S(G_n) = 1 + 15/(2n^2+18n+3), and a common zero
   for two copies.
4. partner: the certificates for A <= 7/2 and L = 4 for the device on M_3 with A < L.
5. even dimension: Phi_d for d = 2, 4. Kraus form, trace symmetry, the quotients ((d+1)/d)^n for n = 1, 2 at product
   vectors, and a common zero beside one noiseless qubit.

usage: python3 -B check_devices.py            prints the results
       python3 -B check_devices.py --check    also compares them with check_devices.txt
"""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys

OUT = []


def say(*words): OUT.append(' '.join(map(str, words)))


def need(condition, what):
    if not condition: raise SystemExit('FAILED: ' + what)


class Root:
    """a + b sqrt(6) with rational a, b."""
    def __init__(self, a, b=0): self.a, self.b = Q(a), Q(b)
    def __add__(self, o): o = o if isinstance(o, Root) else Root(o); return Root(self.a + o.a, self.b + o.b)
    __radd__ = __add__
    def __mul__(self, o):
        o = o if isinstance(o, Root) else Root(o)
        return Root(self.a * o.a + 6 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__
    def zero(self): return self.a == 0 and self.b == 0


def unit(n, i, j): return [[Q(int((a, b) == (i, j))) for b in range(n)] for a in range(n)]
def trace(A): return sum(A[i][i] for i in range(len(A)))
def mul(A, B): return [[sum(x * y for x, y in zip(r, c)) for c in zip(*B)] for r in A]
def transpose(A): return [list(r) for r in zip(*A)]


def table(phi, n):
    image = {(i, j): phi(unit(n, i, j)) for i, j in product(range(n), repeat=2)}
    return lambda k, l, i, j: image[i, j][k][l]


def device(phi, n, name):
    T = table(phi, n); r = range(n)
    need(all(sum(T(k, l, i, i) for i in r) == int(k == l) for k in r for l in r), name + ': unital')
    need(all(T(k, l, i, j) == T(j, i, l, k) for k, l, i, j in product(r, repeat=4)), name + ': trace-symmetric')
    return T


def form(X, *tables):
    """tr(X (Phi_1 x ... x Phi_n)(X)) for X given by its nonzero entries {(row, column): value}, rows and columns tuples."""
    total = Q(0)
    for (p, q), x in X.items():
        for (s, t), y in X.items():
            v = Q(1)
            for T, a, b, c, e in zip(tables, p, q, s, t):
                v *= T(b, a, c, e)
                if v == 0: break
            if v != 0: total = total + x * y * v
    return total


def projection(vector):
    """psi psi^* for a real vector {index tuple: value}."""
    return {(p, q): x * y for p, x in vector.items() for q, y in vector.items()}


def det(M):
    if not M: return Q(1)
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(len(M)))


def psd(M):
    n = len(M)
    return all(M[i][j] == M[j][i] for i in range(n) for j in range(n)) and \
        all(det([[M[i][j] for j in I] for i in I]) >= 0 for k in range(1, n + 1) for I in combinations(range(n), k))


def blocks(D, n, first, second):
    """The map with diagonal blocks first(X11, X22), second(X11, X22) of orders D, n and zero blocks off the diagonal."""
    def phi(X):
        A = [r[:D] for r in X[:D]]; B = [r[D:] for r in X[D:]]
        P, R = first(A, B), second(A, B)
        return [P[i] + [Q(0)] * n for i in range(D)] + [[Q(0)] * D + R[i] for i in range(n)]
    return phi


def scalar_plus(s, c, X): return [[(s if i == j else 0) + c * X[i][j] for j in range(len(X))] for i in range(len(X))]


def first_power():
    for m in (2, 3):
        D, d = 2 ** (m - 1), 2 ** (m - 1) + 2
        phi = blocks(D, 2, lambda A, B: scalar_plus(D * trace(A) / (D * D - 1), Q(-1, D * D - 1), A), lambda A, B: B)
        T = device(phi, d, 'first power')
        X = {((0,), (0,)): Q(D + 1), ((D,), (D,)): Q(1), ((D + 1,), (D + 1,)): Q(1)}
        quotient = Q(D + 3) ** 2 / (d * form(X, T))
        need(quotient == 1 + Q(1, d), 'first power: quotient')
        psi = {(i,) + tuple(D + int(b) for b in format(i, '0%db' % (m - 1))): 1 for i in range(D)}
        need(form(projection(psi), *[T] * m) == 0, 'first power: common zero')
        say('first power, m =', m, 'd =', str(d) + ':', 'quotient', quotient, 'for one copy,', m, 'copies have a common zero')


def qutrit():
    def phi(X):
        s, r = X[0][0] + X[1][1], X[2][2]
        Y = [[9 * X[i][j] + (5 * r if i == j else 0) for j in range(2)] + [-6 * X[i][2]] for i in range(2)]
        Y.append([-6 * X[2][0], -6 * X[2][1], 4 * r + 5 * s])
        return [[y / 14 for y in row] for row in Y]
    T = device(phi, 3, 'qutrit')
    B = [Q(1), Q(1), Q(-2, 3)]
    for k, l, i, j in product(range(3), repeat=4):
        v = Q(9, 14) * B[k] * B[l] * (k == i and l == j)
        for p in range(2):
            v += Q(5, 14) * (((k, i, j, l) == (p, 2, 2, p)) + ((k, i, j, l) == (2, p, p, 2)))
        need(v == T(k, l, i, j), 'qutrit: Kraus form')
    # psi = (1, 0, sqrt 2): 14 tr(X Phi(X)) = 9 + 4*4 + 10*2 - 12*2
    quotient = Q(9, 9) / (Q(9 + 16 + 20 - 24, 14) / 3)
    need(quotient == 2, 'qutrit: quotient')
    for a, b, r in product(range(-2, 3), repeat=3):   # two quadratic forms that agree on this grid are equal
        u = r - 2 * a
        need(3 * (9 * a * a + 9 * b * b + 4 * r * r + 10 * r * (a + b) - 12 * r * a) - 7 * (a + b + r) ** 2
             == 5 * u * u + 16 * b * u + 20 * b * b + 18 * a * b, 'qutrit: identity')
    X = {((0, 0), (0, 0)): Root(2), ((2, 1), (2, 1)): Root(3), ((0, 0), (2, 1)): Root(0, 1), ((2, 1), (0, 0)): Root(0, 1)}
    value = form(X, T, T) + Root(0)
    need(value.zero(), 'qutrit: common zero')
    say('qutrit: device with the stated Kraus form, quotient', quotient, 'attained, two copies have a common zero')


def pauli(A): return [[(A[1][1] * 2 + A[0][0]) / 3, -A[0][1] / 3], [-A[1][0] / 3, (A[0][0] * 2 + A[1][1]) / 3]]


def threshold():
    values = []
    for n in range(3, 13):
        c = Q(n - 3, n * (n + 2)); a = (1 - n * c) / 3; b = (1 - 2 * c) / n
        need(0 <= c <= Q(1, n) and c < a and c < b, 'threshold: weights')
        value = 1 / ((n + 2) * (a * b - c * c) / (a + b - 2 * c))
        need(value == 1 + Q(15, 2 * n * n + 18 * n + 3) and value > 1 + Q(1, (n + 2) ** 2), 'threshold: value')
        values.append(value)
        if n > 5: continue
        phi = blocks(2, n, lambda A, B: scalar_plus(c * trace(B), 1 - n * c, pauli(A)),
                     lambda A, B: scalar_plus(c * trace(A), 1 - 2 * c, B))
        T = device(phi, n + 2, 'threshold')
        s, r = (b - c) / (a + b - 2 * c), (a - c) / (a + b - 2 * c)
        X = {((0,), (0,)): s}; X.update({((2 + i,), (2 + i,)): r / n for i in range(n)})
        need(1 / ((n + 2) * form(X, T)) == value, 'threshold: quotient')
        need(form(projection({(0, 2): 1, (1, 3): 1}), T, T) == 0, 'threshold: common zero')
    say('threshold: S(G_n) for n = 3..12:', *values)
    say('threshold: for n = 3, 4, 5 the quotient is attained and two copies have a common zero')


def partner():
    R = range(3); off = [(i, j) for i in R for j in R if i != j]
    D = [[Q(x, 8) for x in r] for r in ([1, 0, -1], [0, 1, 2], [-1, 2, 5])]
    b = [[Q(x, 16) for x in r] for r in ([0, 11, 3], [11, 0, 3], [3, 3, 0])]
    f, h, u = (0, 1, 2), (1, 0, -1), (1, -2, 1)
    need(all(D[i][j] == Q(f[i] * f[j] + h[i] * h[j], 8) for i in R for j in R), 'partner: D')
    need(psd(D) and all(D[i][i] + sum(b[i]) == 1 for i in R), 'partner: device')
    J = lambda t: [[t / 3] * 3 for _ in R]
    add = lambda A, B, s: [[A[i][j] + s * B[i][j] for j in R] for i in R]
    n = J(Q(2, 7)); w = [[Q(2, 21), 0, 0], [0, Q(2, 21), Q(1, 4)], [0, Q(1, 4), Q(2, 21)]]
    need(psd(add(D, w, -1)) and psd(add(n, J(Q(2, 7)), -1)), 'partner: A, matrices')
    need(all(n[i][i] == w[i][i] for i in R) and all(b[i][j] >= n[i][j] and w[i][j] >= 0 for i, j in off), 'partner: A, entries')
    say('partner: certificate for A <=', 1 / Q(2, 7))
    n = J(Q(1, 4)); n[2][2] += Q(1, 6)
    w = [[Q(x, 24) for x in r] for r in ([2, 1, 0], [1, 2, 3], [0, 3, 6])]
    need(psd(add(D, w, -1)) and psd(add(D, w, 1)) and psd(add(n, J(Q(1, 4)), -1)), 'partner: L <= 4, matrices')
    need(all(n[i][i] == w[i][i] for i in R) and all(abs(n[i][j]) <= b[i][j] and w[i][j] >= 0 for i, j in off), 'partner: L <= 4, entries')
    w = [[Q(2), Q(0), Q(1, 2)], [Q(0), Q(1), Q(0)], [Q(1, 2), Q(0), Q(0)]]
    value = lambda x, y: sum(x[i] * w[i][j] * y[j] for i in R for j in R)
    need(all(sum(D[i][j] * u[j] for j in R) == 0 for i in R), 'partner: D u = 0')
    need(psd([[value(f, f), value(f, h)], [value(h, f), value(h, h)]]), 'partner: L >= 4, form')
    limit = sum(D[i][j] * w[i][j] for i in R for j in R)
    need(limit == Q(1, 4), 'partner: L >= 4, value')
    say('partner: certificates for L <= 4 and L >=', 1 / limit)


def even():
    for d in (2, 4):
        U = [[Q(0)] * d for _ in range(d)]
        for i in range(0, d, 2): U[i][i + 1], U[i + 1][i] = Q(1), Q(-1)
        def phi(X):
            Y = mul(mul(U, transpose(X)), transpose(U)); t = trace(X)
            return [[(Y[i][j] + (t if i == j else 0)) / (d + 1) for j in range(d)] for i in range(d)]
        T = device(phi, d, 'even')
        kraus = []
        for i, j in product(range(d), repeat=2):
            B = unit(d, i, j); B[j][i] += 1; kraus.append(mul(U, B))
        need(all(sum(A[k][i] * A[l][j] for A in kraus) / (2 * (d + 1)) == T(k, l, i, j)
                 for k, l, i, j in product(range(d), repeat=4)), 'even: Kraus form')
        one = 1 / (d * form({((0,), (0,)): Q(1)}, T)); two = 1 / (d * d * form({((0, 0), (0, 0)): Q(1)}, T, T))
        need(one == Q(d + 1, d) and two == one ** 2, 'even: quotients')
        noiseless = table(lambda X: X, 2)
        need(form(projection({(0, 0): 1, (1, 1): -1}), T, noiseless) == 0, 'even: common zero')
        say('even dimension', str(d) + ':', 'quotients', one, 'and', two, 'for one and two copies, a common zero beside a noiseless qubit')


def main():
    first_power(); qutrit(); threshold(); partner(); even()
    say('all checks passed')
    text = '\n'.join(OUT) + '\n'
    sys.stdout.write(text)
    if sys.argv[1:] == ['--check']:
        need(Path(__file__).with_suffix('.txt').read_text() == text, 'the output differs from check_devices.txt')


if __name__ == '__main__':
    main()
