"""Quotients of the two integrals for explicit functions, against the best constants. No theorem rests on them.
Every integral is a finite sum of Beta and Gamma values, evaluated with 60 digits. No quadrature.

A. n = 2, 3, 4 (dimensions 1+1, 1+2, 1+3), u = q^a t^b e^{-t}, q = t^2-|x|^2. Quotient int|Box u|^2 / int|u|^2/q^2 for a = 1/2+eps, degree 2a+b = 2-n/2+eps.
   Claim: >= 1 always, -> 1 as eps -> 0.
B. The same quotient minimised over the span of 16 such functions (generalised eigenvalue): must stay >= 1.
C. 2x2 positive definite matrices [[x,y],[y,z]], operator d_x d_z - (1/4) d_y^2, u in the span of x^i y^k D^l e^{-x-z}, D = xz-y^2: minimum must stay >= 1/16.
D. p = 4, n = 3 and 4: quotient int|Box u|^4 / int|u/q|^4 must stay >= (4 c_1 c_2)^4 with c_j = 1-1/p+(2-j)((n-2)/2)(1-2/p).
E. Power weights q^s, p = 2: quotient int q^s|Box u|^2 / int q^{s-2}|u|^2 >= (1-s)^4 and -> (1-s)^4.
Replay: uv run --no-project --python 3.14 --with mpmath==1.4.1 python quotients.py
"""
from itertools import product
import random
from mpmath import mp, mpf, gamma, beta, matrix, cholesky, lu_solve, eigsy, inverse, binomial
mp.dps = 60


def box(n, a, b):
    """Box(q^a t^b e^{-t}) as {(power of q, power of t): coefficient}, times e^{-t}"""
    r = {}
    def add(k, c):
        r[k] = r.get(k, 0) + c
    add((a - 1, b), 4 * a * (a + mpf(n) / 2 - 1))
    add((a - 1, b), 4 * a * b)
    add((a - 1, b + 1), -4 * a)
    add((a, b - 2), b * (b - 1))
    add((a, b - 1), -2 * b)
    add((a, b), mpf(1))
    return r


def mom(n, a, b, k):
    """int over the cone of q^a t^b e^{-kt} dx, without the area of the sphere"""
    w = 2 * a + b + n
    assert a > -1 and w > 0
    return beta(a + 1, mpf(n - 1) / 2) / 2 * gamma(w) / mpf(k)**w


def form(n, f, g, s=0):
    return sum(c * d * mom(n, i + k + s, j + l, 2) for (i, j), c in f.items() for (k, l), d in g.items())


def quotient(n, a, b, s=0):
    f, u = box(n, a, b), {(a - 1, b): mpf(1)}
    return form(n, f, f, s) / form(n, u, u, s)


def least(A, B):
    L = cholesky(B)
    Li = inverse(L)
    M = Li * A * Li.T
    M = (M + M.T) / 2
    return min(eigsy(M, eigvals_only=True))


print("A. quotient for a = 1/2+eps, degree 2-n/2+eps")
for n in (2, 3, 4):
    row = []
    for e in ('0.3', '0.1', '0.01', '0.001', '0.0001'):
        e = mpf(e); a = mpf(1) / 2 + e
        R = quotient(n, a, 2 - mpf(n) / 2 + e - 2 * a)
        assert R > 1
        row.append(mp.nstr(R, 8))
    print(f"  dimension 1+{n-1}:", *row)

print("B. least quotient over a span of 16 functions")
for n in (2, 3, 4):
    P = [(mpf(1) / 2 + x, 2 - mpf(n) / 2 + y - 1 - 2 * x) for x in map(mpf, ('0.02', '0.2', '0.7', '1.6')) for y in map(mpf, ('0.02', '0.3', '1', '2.3'))]
    F = [box(n, a, b) for a, b in P]
    U = [{(a - 1, b): mpf(1)} for a, b in P]
    N = len(P)
    A = matrix(N, N); B = matrix(N, N)
    for i, j in product(range(N), repeat=2):
        A[i, j] = form(n, F[i], F[j]); B[i, j] = form(n, U[i], U[j])
    m = least(A, B)
    assert m > 1
    print(f"  dimension 1+{n-1}:", mp.nstr(m, 10))


# C: monomials x^i z^j y^k D^l e^{-x-z}
def dx(f, v):
    r = {}
    for (i, j, k, l), c in f.items():
        def add(key, co):
            if co:
                r[key] = r.get(key, 0) + co
        if v == 'x':
            add((i - 1, j, k, l), c * i); add((i, j + 1, k, l - 1), c * l); add((i, j, k, l), -c)
        elif v == 'z':
            add((i, j - 1, k, l), c * j); add((i + 1, j, k, l - 1), c * l); add((i, j, k, l), -c)
        else:
            add((i, j, k - 1, l), c * k); add((i, j, k + 1, l - 1), -2 * c * l)
    return r


def canon(f):
    """replace y^2 by xz - D, so that the D^(l-2) terms cancel exactly"""
    r = {}
    work = list(f.items())
    while work:
        (i, j, k, l), c = work.pop()
        if k >= 2:
            work += [((i + 1, j + 1, k - 2, l), c), ((i, j, k - 2, l + 1), -c)]
        else:
            key = tuple(mpf(mp.nstr(v, 30)) for v in (i, j, k, l))
            r[key] = r.get(key, 0) + c
    return {(q[0], int(q[1]), int(q[2]), q[3]): c for q, c in r.items() if abs(c) > mpf(10)**-45}


def m2(i, j, k, l):
    """int over x>0, D>0, y of x^i z^j y^k D^l e^{-2x-2z}, z = (D+y^2)/x, dz = dD/x; j a nonnegative integer"""
    if k % 2:
        return mpf(0)
    t = mpf(0)
    for s in range(j + 1):
        m, p = j - s + k // 2, l + s
        w = i - j - 1 + m + mpf(1) / 2 + p + 1
        assert p > -1 and w > -1
        t += binomial(j, s) * gamma(m + mpf(1) / 2) / mpf(2)**(m + mpf(1) / 2) * gamma(p + 1) / mpf(2)**(p + 1) * gamma(w + 1) / mpf(2)**(w + 1)
    return t


def form2(f, g):
    return sum(c * d * m2(*(p + q for p, q in zip(a, b))) for a, c in f.items() for b, d in g.items())


print("C. 2x2 positive definite matrices, least quotient over a span, times 16")
for tag, lo in (("coarse", '0.2'), ("fine", '0.02')):
    lo = mpf(lo)
    # integrability of |u/D|^2 at x = 0 needs 2i+k+2l > 1/2
    keys = [((mpf(1) / 2 - k - 2 * (mpf(1) / 2 + y)) / 2 + x, 0, k, mpf(1) / 2 + y) for x in (lo, mpf('0.45'), mpf('1.3')) for y in (lo, mpf('0.6'), mpf('1.4')) for k in (0, 1, 2)]
    F, U = [], []
    for key in keys:
        u = {key: mpf(1)}
        a, b = dx(dx(u, 'x'), 'z'), dx(dx(u, 'y'), 'y')
        f = dict(a)
        for q, c in b.items():
            f[q] = f.get(q, 0) - c / 4
        F.append(canon(f)); U.append({(key[0], key[1], key[2], key[3] - 1): mpf(1)})
    N = len(keys)
    A = matrix(N, N); B = matrix(N, N)
    for i, j in product(range(N), repeat=2):
        A[i, j] = form2(F[i], F[j]); B[i, j] = form2(U[i], U[j])
    m = least(A, B)
    assert m > mpf(1) / 16
    print(f"  {tag}: {N} functions, 16 * minimum =", mp.nstr(16 * m, 10))

print("D. p = 4")
random.seed(5)
for n in (3, 4):
    d = n - 2
    c1, c2 = mpf(3) / 4 + mpf(d) / 4, mpf(3) / 4
    bound = (4 * c1 * c2)**4
    best = mpf('inf')
    for _ in range(300):
        a = mpf(3) / 4 + mpf(10)**random.uniform(-3, 0.3)
        deg = 2 - mpf(n) / 4 + mpf(10)**random.uniform(-3, 0.5)
        f = box(n, a, deg - 2 * a)
        g = {(mpf(0), mpf(0)): mpf(1)}
        for _ in range(4):
            h = {}
            for (i, j), c in g.items():
                for (k, l), e in f.items():
                    h[(i + k, j + l)] = h.get((i + k, j + l), 0) + c * e
            g = h
        num = sum(c * mom(n, i, j, 4) for (i, j), c in g.items())
        best = min(best, num / mom(n, 4 * a - 4, 4 * (deg - 2 * a), 4))
    assert best > bound
    print(f"  n = {n}: bound {mp.nstr(bound, 8)}, least quotient found {mp.nstr(best, 8)}")

print("E. weights q^s: least quotient at eps = 1e-4, and (1-s)^4")
for n in (2, 3, 4):
    for s in (mpf(-1), mpf(1) / 2, mpf(1), mpf(3)):
        row = []
        for e in ('0.1', '0.0001'):
            e = mpf(e); a = (1 - s) / 2 + e
            R = quotient(n, a, 2 - s - mpf(n) / 2 + e - 2 * a, s)
            assert R > (1 - s)**4
            row.append(mp.nstr(R, 8))
        print(f"  n = {n}, s = {mp.nstr(s,3)}:", *row, " bound", mp.nstr((1 - s)**4, 6))
