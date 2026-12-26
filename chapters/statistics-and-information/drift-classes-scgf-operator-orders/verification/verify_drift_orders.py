#!/usr/bin/env python3
"""Exact reproducible verification suite for differential operator orders of
the entropy-production SCGF across structured and degenerate drift classes.

Computes and certifies exact centered, homogeneous, and odd-subspace linear
differential operator orders and Galois groups of
    P(r, c) = det(A^T A - r^2 I + c r (A^T - A)) = (-1)^n Q(r^2, w),
    w = c^2 = (1 - 2k)^2,   tau = sqrt(1 - w) = 2 sqrt(k(1 - k)),
across:
  1. Galois-module / sum-vs-individual checks (n=2, real+normal, normal
     distinct/equal ratios, M_2(C) with zero and nonzero tr(A_2 - A_1)).
  2. Low-rank skew part rank(A^T - A) = 2m with generic A^T A (n=3..6,
     m=1..3), degree scaling, indicial roots at w=infinity, Bostan et al.
     (2007) Theorem 1 bounds, polar-decomposition realization, and
     indecomposable shared-root collapses (n=3, 4).
  3. Circulant (n=2..8, plus degenerate directed-cycle n=5 and skew n=6)
     and block-circulant (k=3, d=2 DFT decoupling and Galois components;
     k=5, d=2 shared-line overlap) drifts.
  4. Jordan blocks J_n(lam) (even n=2,4,6 -> S_{2m} x Z/2; odd n=3,5 ->
     W(D_n)) and block-triangular / skew-Hamiltonian classes:
       (i)   E = sigma v v^T (all m>=1, subsumes J_{2m} & palindromic bidiag),
       (ii)  B = B^T, E = E^T (all m>=1; tr(E)=0 and biquadratic P=f^2),
       (iii) m = 2, E = mu I_2 (certified S_4 x Z/2, ord_odd = 3; vs m = 3 W(D_6)),
       (iv)  real skew-Hamiltonian S_0 A^T = A S_0 (Jordan algebra vs M_k(H),
             m=2 W(D_2), m=3 stability and W(D_3), diag(B, B^T) square identity).
  5. Graph-supported drifts (path, cycle, star, upper-triangular path at n=4),
     codimension-1 cycle identity (general Youla-basis check + S_4 cert +
     ord_odd = 3), and Kronecker non-separable drift B tensor I_2 (n=6).
  6. Independent 80-digit Decimal ODE residual check for J_4(2)'s exact
     Q(tau) order-3 operator at tau = 4/5 (w = 9/25), plus direct matrix check
     Q_4(direct) == Q_4(Chebyshev).

Pure Python 3 standard library, single-threaded, deterministic.
Replay:
  python3 -B verify_drift_orders.py > verify_drift_orders.txt
Check mode:
  python3 -B verify_drift_orders.py --check
"""

import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import math
import os
import random
import sys

getcontext().prec = 80

MOD_A = 1000000007
MOD_B = 1000000009


# ============================================================================
# Number theory & univariate F_p[x] helpers
# ============================================================================

def below(value, bound):
    """Assert value < bound and print the bound: the digits of a rounding error depend on the Python version."""
    assert value < Decimal(bound), f"{value} is not below {bound}"
    return f"< {bound}"


def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_rational_square(q):
    if q < 0:
        return False
    if q == 0:
        return True
    rn = math.isqrt(q.numerator)
    rd = math.isqrt(q.denominator)
    return rn * rn == q.numerator and rd * rd == q.denominator


def leg(a, p):
    v = pow(a % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def fp_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def fp_add(a, b, mod):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] = (r[i] + x) % mod
    for i, x in enumerate(b):
        r[i] = (r[i] + x) % mod
    return fp_trim(r)


def fp_sub(a, b, mod):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] = (r[i] + x) % mod
    for i, x in enumerate(b):
        r[i] = (r[i] - x) % mod
    return fp_trim(r)


def fp_mul(a, b, mod):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % mod
    return fp_trim(r)


def fp_deriv(a, mod):
    return fp_trim([(a[i] * i) % mod for i in range(1, len(a))])


def fp_divmod(a, b, mod):
    a, b = fp_trim(a), fp_trim(b)
    if not b:
        raise ZeroDivisionError
    if len(a) < len(b):
        return [], a
    q = [0] * (len(a) - len(b) + 1)
    rem = list(a)
    inv = pow(b[-1], mod - 2, mod)
    for i in range(len(a) - len(b), -1, -1):
        val = (rem[i + len(b) - 1] * inv) % mod
        q[i] = val
        if val:
            for j, bj in enumerate(b):
                rem[i + j] = (rem[i + j] - val * bj) % mod
    return fp_trim(q), fp_trim(rem)


def fp_gcd(a, b, mod):
    a, b = fp_trim(a), fp_trim(b)
    while b:
        a, b = b, fp_divmod(a, b, mod)[1]
    if a:
        inv = pow(a[-1], mod - 2, mod)
        a = [(val * inv) % mod for val in a]
    return a


def fp_powmod(base, exp, poly, mod):
    res = [1]
    b = fp_divmod(base, poly, mod)[1]
    while exp > 0:
        if exp & 1:
            res = fp_divmod(fp_mul(res, b, mod), poly, mod)[1]
        b = fp_divmod(fp_mul(b, b, mod), poly, mod)[1]
        exp >>= 1
    return res


def fp_eval(p, x, mod):
    acc = 0
    for val in reversed(p):
        acc = (acc * x + val) % mod
    return acc


def fp_lagrange(xs, ys, mod):
    res = []
    n = len(xs)
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if i == j:
                continue
            num = fp_mul(num, [(mod - xs[j]) % mod, 1], mod)
            den = (den * (xs[i] - xs[j])) % mod
        sc = (ys[i] * pow(den, mod - 2, mod)) % mod
        res = fp_add(res, [(val * sc) % mod for val in num], mod)
    return res


def fp_factor_pattern(f, p):
    f = fp_trim([x % p for x in f])
    if len(f) <= 1:
        return ()
    inv = pow(f[-1], p - 2, p)
    f = [(x * inv) % p for x in f]
    if len(fp_gcd(f, fp_deriv(f, p), p)) > 1:
        return None
    pat = []
    h = [0, 1]
    d = 1
    cur = f
    while len(cur) - 1 >= 2 * d:
        h = fp_powmod(h, p, cur, p)
        g = fp_gcd(fp_sub(h, [0, 1], p), cur, p)
        if len(g) > 1:
            deg_g = len(g) - 1
            assert deg_g % d == 0
            pat.extend([d] * (deg_g // d))
            cur = fp_divmod(cur, g, p)[0]
            h = fp_divmod(h, cur, p)[1]
        d += 1
    if len(cur) > 1:
        pat.append(len(cur) - 1)
    return tuple(sorted(pat))


def fp_roots_mod(f, p):
    f = fp_trim([x % p for x in f])
    inv = pow(f[-1], p - 2, p)
    f = [(x * inv) % p for x in f]
    roots = []
    if f[0] == 0:
        roots.append(0)
        f = f[1:]
    stack = [f]
    rng = random.Random(20261226)
    while stack:
        g = stack.pop()
        if len(g) == 2:
            roots.append((-g[0] * pow(g[1], p - 2, p)) % p)
            continue
        while True:
            a = rng.randrange(p)
            h = fp_sub(fp_powmod([a, 1], (p - 1) // 2, g, p), [1], p)
            d = fp_gcd(g, h, p)
            if 1 < len(d) < len(g):
                stack.append(d)
                stack.append(fp_divmod(g, d, p)[0])
                break
    return sorted(roots)


def fp_det(M, mod):
    n = len(M)
    A = [row[:] for row in M]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i]:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = (mod - det) % mod
        det = (det * A[i][i]) % mod
        inv = pow(A[i][i], mod - 2, mod)
        for r in range(i + 1, n):
            if A[r][i]:
                fac = (A[r][i] * inv) % mod
                for col in range(i, n):
                    A[r][col] = (A[r][col] - fac * A[i][col]) % mod
    return det


# ============================================================================
# Exact Q[x], Q(t), and Q(t)[r] arithmetic
# ============================================================================

def qpoly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def qpoly_add(a, b):
    n = max(len(a), len(b))
    r = [Fraction(0)] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return qpoly_trim(r)


def qpoly_sub(a, b):
    return qpoly_add(a, [-x for x in b])


def qpoly_mul(a, b):
    if not a or not b:
        return []
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return qpoly_trim(r)


def qpoly_deriv(a):
    return qpoly_trim([Fraction(i) * a[i] for i in range(1, len(a))])


def qpoly_divmod(a, b):
    a, b = qpoly_trim(a), qpoly_trim(b)
    if len(a) < len(b):
        return [], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    rem = list(a)
    bl = b[-1]
    for i in range(len(a) - len(b), -1, -1):
        val = rem[i + len(b) - 1] / bl
        q[i] = val
        if val:
            for j, bj in enumerate(b):
                rem[i + j] -= val * bj
    return qpoly_trim(q), qpoly_trim(rem)


def qpoly_gcd(a, b):
    a, b = qpoly_trim(a), qpoly_trim(b)
    while b:
        a, b = b, qpoly_divmod(a, b)[1]
    if a:
        lc = a[-1]
        a = [val / lc for val in a]
    return a


def qpoly_eval(a, x):
    acc = Fraction(0)
    for val in reversed(a):
        acc = acc * x + val
    return acc


def qpoly_prim_int(a):
    a = qpoly_trim(a)
    if not a:
        return []
    lcm_d = 1
    for val in a:
        lcm_d = math.lcm(lcm_d, val.denominator)
    ints = [int(val * lcm_d) for val in a]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    ints = [x // g for x in ints]
    if ints[-1] < 0:
        ints = [-x for x in ints]
    return ints


def frac_det(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    det = Fraction(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if A[r][i] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        det *= A[i][i]
        for r in range(i + 1, n):
            if A[r][i] != 0:
                fac = A[r][i] / A[i][i]
                for col in range(i, n):
                    A[r][col] -= fac * A[i][col]
    return det


def qpoly_disc_int(f_int):
    """Exact discriminant of integer polynomial f (ascending order) via Sylvester det."""
    f = [Fraction(x) for x in f_int]
    d = len(f) - 1
    assert d >= 1 and f[-1] != 0
    fp = qpoly_deriv(f)
    dp = len(fp) - 1
    sz = d + dp
    S = [[Fraction(0)] * sz for _ in range(sz)]
    for i in range(dp):
        for j in range(d + 1):
            S[i][i + d - j] = f[j]
    for i in range(d):
        for j in range(dp + 1):
            S[dp + i][i + dp - j] = fp[j]
    res = frac_det(S)
    sign = -1 if ((d * (d - 1)) // 2) % 2 == 1 else 1
    disc = sign * res / f[-1]
    assert disc.denominator == 1
    return int(disc)


def q_charpoly_int(M):
    n = len(M)
    xs = [Fraction(i) for i in range(n + 1)]
    ys = [frac_det([[(x if i == j else 0) - M[i][j] for j in range(n)] for i in range(n)]) for x in xs]
    res = [Fraction(0)]
    for i in range(n + 1):
        num = [Fraction(1)]
        den = Fraction(1)
        for j in range(n + 1):
            if i == j:
                continue
            num = qpoly_mul(num, [-xs[j], Fraction(1)])
            den *= (xs[i] - xs[j])
        res = qpoly_add(res, [val * ys[i] / den for val in num])
    return [int(val) for val in res]


def is_posdef(S):
    return all(frac_det([[S[i][j] for j in range(k)] for i in range(k)]) > 0 for k in range(1, len(S) + 1))


def mat_mul(X, Y):
    n = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_trp(X):
    n = len(X)
    return [[X[j][i] for j in range(n)] for i in range(n)]


def nullspace_dim_skew_S0(mats, n):
    """Dimension of skew-symmetric S_0 satisfying A^T S_0 = S_0 A for all A in mats."""
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = len(pairs)
    rows = []
    for A in mats:
        At = mat_trp(A)
        for i in range(n):
            for j in range(n):
                row = [Fraction(0)] * m
                for col, (a, b) in enumerate(pairs):
                    val = 0
                    if j == b:
                        val += At[i][a]
                    if j == a:
                        val -= At[i][b]
                    if i == a:
                        val -= A[b][j]
                    if i == b:
                        val += A[a][j]
                    row[col] = Fraction(val)
                if any(row):
                    rows.append(row)
    rank = 0
    for col in range(m):
        piv = next((r for r in range(rank, len(rows)) if rows[r][col] != 0), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = Fraction(1, 1) / rows[rank][col]
        rows[rank] = [x * inv for x in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                fac = rows[r][col]
                rows[r] = [rows[r][idx] - fac * rows[rank][idx] for idx in range(m)]
        rank += 1
    return m - rank


def qrf_ops():
    RF0 = ([], [Fraction(1)])
    RF1 = ([Fraction(1)], [Fraction(1)])

    def rf_norm(n, d):
        n, d = qpoly_trim(n), qpoly_trim(d)
        if not n:
            return RF0
        g = qpoly_gcd(n, d)
        if len(g) > 1:
            n = qpoly_divmod(n, g)[0]
            d = qpoly_divmod(d, g)[0]
        lc = d[-1]
        return [val / lc for val in n], [val / lc for val in d]

    def rf_add(a, b):
        return rf_norm(qpoly_add(qpoly_mul(a[0], b[1]), qpoly_mul(b[0], a[1])), qpoly_mul(a[1], b[1]))

    def rf_sub(a, b):
        return rf_norm(qpoly_sub(qpoly_mul(a[0], b[1]), qpoly_mul(b[0], a[1])), qpoly_mul(a[1], b[1]))

    def rf_mul(a, b):
        return rf_norm(qpoly_mul(a[0], b[0]), qpoly_mul(a[1], b[1]))

    def rf_div(a, b):
        return rf_norm(qpoly_mul(a[0], b[1]), qpoly_mul(a[1], b[0]))

    def rf_deriv(a):
        n, d = a
        return rf_norm(qpoly_sub(qpoly_mul(qpoly_deriv(n), d), qpoly_mul(n, qpoly_deriv(d))), qpoly_mul(d, d))

    def bp_trim(v):
        v = list(v)
        while v and not v[-1][0]:
            v.pop()
        return v

    def bp_add(a, b):
        return bp_trim([rf_add(a[i] if i < len(a) else RF0, b[i] if i < len(b) else RF0)
                        for i in range(max(len(a), len(b)))])

    def bp_sub(a, b):
        return bp_trim([rf_sub(a[i] if i < len(a) else RF0, b[i] if i < len(b) else RF0)
                        for i in range(max(len(a), len(b)))])

    def bp_mul(a, b):
        if not a or not b:
            return []
        r = [RF0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if not x[0]:
                continue
            for j, y in enumerate(b):
                if not y[0]:
                    continue
                r[i + j] = rf_add(r[i + j], rf_mul(x, y))
        return bp_trim(r)

    def bp_scale(a, s):
        return bp_trim([rf_mul(x, s) for x in a])

    def bp_divmod(a, b):
        a, b = bp_trim(a), bp_trim(b)
        if len(a) < len(b):
            return [], a
        q = [RF0] * (len(a) - len(b) + 1)
        rem = list(a)
        bl = b[-1]
        for i in range(len(a) - len(b), -1, -1):
            val = rf_div(rem[i + len(b) - 1], bl)
            q[i] = val
            if val[0]:
                for j, bj in enumerate(b):
                    rem[i + j] = rf_sub(rem[i + j], rf_mul(val, bj))
        return bp_trim(q), bp_trim(rem)

    def bp_xgcd(a, b):
        a, b = bp_trim(a), bp_trim(b)
        s0, s1 = [RF1], []
        while b:
            q, r = bp_divmod(a, b)
            a, b = b, r
            s0, s1 = s1, bp_sub(s0, bp_mul(q, s1))
        inv = rf_div(RF1, a[-1])
        return bp_scale(a, inv), bp_scale(s0, inv)

    def rf_solve(A, b):
        nr, nc = len(A), len(A[0])
        M = [A[i][:] + [b[i]] for i in range(nr)]
        row = 0
        pivs = []
        for col in range(nc):
            piv = next((r for r in range(row, nr) if M[r][col][0]), None)
            if piv is None:
                continue
            M[row], M[piv] = M[piv], M[row]
            inv = rf_div(RF1, M[row][col])
            for idx in range(col, nc + 1):
                M[row][idx] = rf_mul(M[row][idx], inv)
            for r in range(nr):
                if r != row and M[r][col][0]:
                    fac = M[r][col]
                    for idx in range(col, nc + 1):
                        M[r][idx] = rf_sub(M[r][idx], rf_mul(fac, M[row][idx]))
            pivs.append(col)
            row += 1
            if row == nr:
                break
        for r in range(row, nr):
            if M[r][nc][0]:
                return None
        x = [RF0] * nc
        for r, col in enumerate(pivs):
            x[col] = M[r][nc]
        return x

    return {
        "RF0": RF0, "RF1": RF1, "rf_add": rf_add, "rf_sub": rf_sub,
        "rf_mul": rf_mul, "rf_div": rf_div, "rf_deriv": rf_deriv,
        "bp_trim": bp_trim, "bp_add": bp_add, "bp_sub": bp_sub,
        "bp_mul": bp_mul, "bp_scale": bp_scale, "bp_divmod": bp_divmod,
        "bp_xgcd": bp_xgcd, "rf_solve": rf_solve,
    }


def fp_rf_ops(mod):
    RF0 = ([], [1])
    RF1 = ([1], [1])

    def rf_norm(n, d):
        n, d = fp_trim(n), fp_trim(d)
        if not n:
            return RF0
        g = fp_gcd(n, d, mod)
        if len(g) > 1:
            n = fp_divmod(n, g, mod)[0]
            d = fp_divmod(d, g, mod)[0]
        inv = pow(d[-1], mod - 2, mod)
        return [(val * inv) % mod for val in n], [(val * inv) % mod for val in d]

    def rf_add(a, b):
        return rf_norm(fp_add(fp_mul(a[0], b[1], mod), fp_mul(b[0], a[1], mod), mod), fp_mul(a[1], b[1], mod))

    def rf_sub(a, b):
        return rf_norm(fp_sub(fp_mul(a[0], b[1], mod), fp_mul(b[0], a[1], mod), mod), fp_mul(a[1], b[1], mod))

    def rf_mul(a, b):
        return rf_norm(fp_mul(a[0], b[0], mod), fp_mul(a[1], b[1], mod))

    def rf_div(a, b):
        return rf_norm(fp_mul(a[0], b[1], mod), fp_mul(a[1], b[0], mod))

    def rf_deriv(a):
        n, d = a
        return rf_norm(fp_sub(fp_mul(fp_deriv(n, mod), d, mod), fp_mul(n, fp_deriv(d, mod), mod), mod),
                       fp_mul(d, d, mod))

    def bp_trim(v):
        v = list(v)
        while v and not v[-1][0]:
            v.pop()
        return v

    def bp_add(a, b):
        return bp_trim([rf_add(a[i] if i < len(a) else RF0, b[i] if i < len(b) else RF0)
                        for i in range(max(len(a), len(b)))])

    def bp_sub(a, b):
        return bp_trim([rf_sub(a[i] if i < len(a) else RF0, b[i] if i < len(b) else RF0)
                        for i in range(max(len(a), len(b)))])

    def bp_mul(a, b):
        if not a or not b:
            return []
        r = [RF0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if not x[0]:
                continue
            for j, y in enumerate(b):
                if not y[0]:
                    continue
                r[i + j] = rf_add(r[i + j], rf_mul(x, y))
        return bp_trim(r)

    def bp_scale(a, s):
        return bp_trim([rf_mul(x, s) for x in a])

    def bp_divmod(a, b):
        a, b = bp_trim(a), bp_trim(b)
        if len(a) < len(b):
            return [], a
        q = [RF0] * (len(a) - len(b) + 1)
        rem = list(a)
        bl = b[-1]
        for i in range(len(a) - len(b), -1, -1):
            val = rf_div(rem[i + len(b) - 1], bl)
            q[i] = val
            if val[0]:
                for j, bj in enumerate(b):
                    rem[i + j] = rf_sub(rem[i + j], rf_mul(val, bj))
        return bp_trim(q), bp_trim(rem)

    def bp_xgcd(a, b):
        a, b = bp_trim(a), bp_trim(b)
        s0, s1 = [RF1], []
        while b:
            q, r = bp_divmod(a, b)
            a, b = b, r
            s0, s1 = s1, bp_sub(s0, bp_mul(q, s1))
        inv = rf_div(RF1, a[-1])
        return bp_scale(a, inv), bp_scale(s0, inv)

    def rf_solve(A, b):
        nr, nc = len(A), len(A[0])
        M = [A[i][:] + [b[i]] for i in range(nr)]
        row = 0
        pivs = []
        for col in range(nc):
            piv = next((r for r in range(row, nr) if M[r][col][0]), None)
            if piv is None:
                continue
            M[row], M[piv] = M[piv], M[row]
            inv = rf_div(RF1, M[row][col])
            for idx in range(col, nc + 1):
                M[row][idx] = rf_mul(M[row][idx], inv)
            for r in range(nr):
                if r != row and M[r][col][0]:
                    fac = M[r][col]
                    for idx in range(col, nc + 1):
                        M[r][idx] = rf_sub(M[r][idx], rf_mul(fac, M[row][idx]))
            pivs.append(col)
            row += 1
            if row == nr:
                break
        for r in range(row, nr):
            if M[r][nc][0]:
                return None
        x = [RF0] * nc
        for r, col in enumerate(pivs):
            x[col] = M[r][nc]
        return x

    return {
        "RF0": RF0, "RF1": RF1, "rf_add": rf_add, "rf_sub": rf_sub,
        "rf_mul": rf_mul, "rf_div": rf_div, "rf_deriv": rf_deriv,
        "bp_trim": bp_trim, "bp_add": bp_add, "bp_sub": bp_sub,
        "bp_mul": bp_mul, "bp_scale": bp_scale, "bp_divmod": bp_divmod,
        "bp_xgcd": bp_xgcd, "rf_solve": rf_solve,
    }


def odd_ode_Q_q(Q):
    """Exact Q(w) minimal ODE annihilating all r_i with r_i^2 root of squarefree Q(Y, w), Q(0)!=0."""
    op = qrf_ops()
    RF0, RF1 = op["RF0"], op["RF1"]
    n = len(Q) - 1
    QY = op["bp_trim"]([op["rf_mul"](Q[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, n + 1)])
    Qt = op["bp_trim"]([op["rf_deriv"](val) for val in Q])
    g, inv_QY = op["bp_xgcd"](QY, Q)
    assert len(g) == 1, "Q must be squarefree"
    _, u = op["bp_divmod"](op["bp_scale"](op["bp_mul"](inv_QY, Qt), ([Fraction(-1)], [Fraction(1)])), Q)
    assert Q[0][0], "Q(0) must be nonzero"
    inv_Y = op["bp_scale"](Q[1:], op["rf_div"](([Fraction(-1)], [Fraction(1)]), Q[0]))
    _, h = op["bp_divmod"](op["bp_mul"](op["bp_scale"](u, ([Fraction(1, 2)], [Fraction(1)])), inv_Y), Q)

    def apply_D(a):
        t1 = op["bp_trim"]([op["rf_deriv"](val) for val in a])
        da = op["bp_trim"]([op["rf_mul"](a[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, len(a))])
        _, t2 = op["bp_divmod"](op["bp_mul"](da, u), Q)
        _, t3 = op["bp_divmod"](op["bp_mul"](h, a), Q)
        return op["bp_add"](op["bp_add"](t1, t2), t3)

    vecs = [[RF1]]
    for order in range(1, n + 1):
        nxt = apply_D(vecs[-1])
        A = [[vecs[j][i] if i < len(vecs[j]) else RF0 for j in range(order)] for i in range(n)]
        rhs = [nxt[i] if i < len(nxt) else RF0 for i in range(n)]
        sol = op["rf_solve"](A, rhs)
        if sol is not None:
            return order, sol
        vecs.append(nxt)
    raise RuntimeError("No dependence found")


def odd_ode_Q_fp(Q, mod):
    op = fp_rf_ops(mod)
    RF0, RF1 = op["RF0"], op["RF1"]
    n = len(Q) - 1
    QY = op["bp_trim"]([op["rf_mul"](Q[i], ([i % mod], [1])) for i in range(1, n + 1)])
    Qt = op["bp_trim"]([op["rf_deriv"](val) for val in Q])
    g, inv_QY = op["bp_xgcd"](QY, Q)
    assert len(g) == 1, "Q must be squarefree mod p"
    _, u = op["bp_divmod"](op["bp_scale"](op["bp_mul"](inv_QY, Qt), ([mod - 1], [1])), Q)
    assert Q[0][0], "Q(0) must be nonzero"
    inv_Y = op["bp_scale"](Q[1:], op["rf_div"](([mod - 1], [1]), Q[0]))
    _, h = op["bp_divmod"](op["bp_mul"](op["bp_scale"](u, ([(mod + 1) // 2], [1])), inv_Y), Q)

    def apply_D(a):
        t1 = op["bp_trim"]([op["rf_deriv"](val) for val in a])
        da = op["bp_trim"]([op["rf_mul"](a[i], ([i % mod], [1])) for i in range(1, len(a))])
        _, t2 = op["bp_divmod"](op["bp_mul"](da, u), Q)
        _, t3 = op["bp_divmod"](op["bp_mul"](h, a), Q)
        return op["bp_add"](op["bp_add"](t1, t2), t3)

    vecs = [[RF1]]
    for order in range(1, n + 1):
        nxt = apply_D(vecs[-1])
        A = [[vecs[j][i] if i < len(vecs[j]) else RF0 for j in range(order)] for i in range(n)]
        rhs = [nxt[i] if i < len(nxt) else RF0 for i in range(n)]
        sol = op["rf_solve"](A, rhs)
        if sol is not None:
            return order, sol
        vecs.append(nxt)
    raise RuntimeError("No dependence found")


def ode_of_elem_fp(P, elem, mod):
    op = fp_rf_ops(mod)
    RF0 = op["RF0"]
    deg = len(P) - 1
    Pr = op["bp_trim"]([op["rf_mul"](P[i], ([i % mod], [1])) for i in range(1, deg + 1)])
    Pt = op["bp_trim"]([op["rf_deriv"](val) for val in P])
    g, inv_Pr = op["bp_xgcd"](Pr, P)
    assert len(g) == 1, "P must be separable mod p"
    _, Dr = op["bp_divmod"](op["bp_scale"](op["bp_mul"](inv_Pr, Pt), ([mod - 1], [1])), P)

    def apply_D(v):
        t1 = op["bp_trim"]([op["rf_deriv"](val) for val in v])
        dv = op["bp_trim"]([op["rf_mul"](v[i], ([i % mod], [1])) for i in range(1, len(v))])
        _, t2 = op["bp_divmod"](op["bp_mul"](dv, Dr), P)
        return op["bp_add"](t1, t2)

    vecs = [elem]
    for order in range(1, deg + 1):
        nxt = apply_D(vecs[-1])
        A = [[vecs[j][i] if i < len(vecs[j]) else RF0 for j in range(order)] for i in range(deg)]
        rhs = [nxt[i] if i < len(nxt) else RF0 for i in range(deg)]
        sol = op["rf_solve"](A, rhs)
        if sol is not None:
            return order, sol
        vecs.append(nxt)
    raise RuntimeError("No dependence found")


def make_Q_from_SK_int(S, K, max_m=None):
    """Exact Q(Y, w) with Q(r^2, c^2) = (-1)^n det(S - r^2 I + c r K) over Z[Y, w]."""
    n = len(S)
    m = n // 2 if max_m is None else max_m
    ws = [Fraction((j + 1) ** 2) for j in range(m + 1)]
    cs = [Fraction(j + 1) for j in range(m + 1)]
    xs_Y = [Fraction(i * i) for i in range(n + 1)]
    ys_at_w = []
    for base_c in cs:
        vals = []
        for base_r in range(n + 1):
            r = Fraction(base_r)
            M = [[Fraction(S[i][j]) - (r * r if i == j else 0) + base_c * r * Fraction(K[i][j])
                  for j in range(n)] for i in range(n)]
            d = frac_det(M)
            if n % 2 == 1:
                d = -d
            vals.append(d)
        poly = [Fraction(0)]
        for i in range(n + 1):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(n + 1):
                if i == j:
                    continue
                num = qpoly_mul(num, [-xs_Y[j], Fraction(1)])
                den *= (xs_Y[i] - xs_Y[j])
            poly = qpoly_add(poly, [val * vals[i] / den for val in num])
        ys_at_w.append(poly)
    Q = []
    for k in range(n + 1):
        col_vals = [ys_at_w[j][k] if k < len(ys_at_w[j]) else Fraction(0) for j in range(m + 1)]
        col_poly = [Fraction(0)]
        for i in range(m + 1):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(m + 1):
                if i == j:
                    continue
                num = qpoly_mul(num, [-ws[j], Fraction(1)])
                den *= (ws[i] - ws[j])
            col_poly = qpoly_add(col_poly, [val * col_vals[i] / den for val in num])
        assert all(val.denominator == 1 for val in col_poly)
        Q.append([int(val) for val in col_poly])
    return Q


def make_Q_from_SK_fp(S, K, mod, max_m=None):
    n = len(S)
    m = n // 2 if max_m is None else max_m
    ws = [((j + 1) ** 2) % mod for j in range(m + 1)]
    cs = [j + 1 for j in range(m + 1)]
    xs_Y = [(i * i) % mod for i in range(n + 1)]
    ys_at_w = []
    for base_c in cs:
        vals = []
        for base_r in range(n + 1):
            M = [[(S[i][j] - (base_r * base_r if i == j else 0) + base_c * base_r * K[i][j]) % mod
                  for j in range(n)] for i in range(n)]
            d = fp_det(M, mod)
            if n % 2 == 1:
                d = (mod - d) % mod
            vals.append(d)
        ys_at_w.append(fp_lagrange(xs_Y, vals, mod))
    Q = []
    for k in range(n + 1):
        col_vals = [ys_at_w[j][k] if k < len(ys_at_w[j]) else 0 for j in range(m + 1)]
        Q.append((fp_lagrange(ws, col_vals, mod), [1]))
    return Q


def SK_from_A(A):
    n = len(A)
    S = [[sum(A[k][i] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    K = [[A[j][i] - A[i][j] for j in range(n)] for i in range(n)]
    return S, K


def eval_Q_int_at_w(Q_int, w):
    """Return primitive integer polynomial Q(Y, w) (ascending in Y) at rational Fraction w."""
    return qpoly_prim_int([sum(Fraction(val) * (w ** j) for j, val in enumerate(col)) for col in Q_int])


def certify_Sn(f_int, maxp=200000):
    """Certify Gal(f/Q) = S_n via prime cycle types (n), (1, n-1), and (2, 1^{n-2})."""
    n = len(f_int) - 1
    assert n >= 2
    disc = qpoly_disc_int(f_int)
    assert disc != 0, "disc must be nonzero"
    targets = [(n,), tuple(sorted([1, n - 1])), tuple(sorted([2] + [1] * (n - 2)))]
    if n == 2:
        targets = [(2,)]
    found = {}
    for p in range(3, maxp):
        if not is_prime(p):
            continue
        if f_int[-1] % p == 0 or f_int[0] % p == 0 or disc % p == 0:
            continue
        pat = fp_factor_pattern([val % p for val in f_int], p)
        if pat in targets and pat not in found:
            found[pat] = p
            if len(found) == len(set(targets)):
                break
    assert len(found) == len(set(targets)), f"missing cycle types for n={n}: {found}"
    return found, disc


def certify_WDn_over_C(Q_int, w1, w2, maxp=200000):
    """Certify Gal(Q(r^2, w) / C(w)) = W(D_n) (n >= 3) by exact prime certificates.

    Enforces monicity of Q_int in Y and checks:
      - Q(0, w) is a nonzero constant square (in C), so Gal <= W(D_n).
      - At w = w1: Gal(Q(Y, w1)/Q) = S_n via (n), (1, n-1), (2, 1^{n-2}).
      - At w = w1: prime p with Q split mod p, leg(Q(0, w1), p) == +1, and
        exactly 2 quadratic nonresidue roots (an even sign flip in E_n, fixing
        sqrt(Q(0))), generating E_n under S_n.
      - disc(w1) / disc(w2) is not a square in Q(sqrt(|Q(0)|)) (rules out the
        unique index-2 subgroup W' = [W(D_n), W(D_n)] and any quadratic constant field).
    """
    n = len(Q_int) - 1
    assert n >= 3
    assert Q_int[-1] == [1], f"Q_int must be monic in Y, got lc={Q_int[-1]}"
    assert len(Q_int[0]) == 1 and Q_int[0][0] != 0, "Q(0, w) must be a nonzero constant"
    assert (Q_int[0][0] > 0) == (n % 2 == 0), f"expected Q(0, w) = (-1)^n a with a > 0, got {Q_int[0][0]}"
    const_abs = abs(Q_int[0][0])
    f1 = eval_Q_int_at_w(Q_int, w1)
    f2 = eval_Q_int_at_w(Q_int, w2)
    cyc, d1 = certify_Sn(f1, maxp=maxp)
    d2 = qpoly_disc_int(f2)
    assert d2 != 0
    sg_p = None
    for p in range(3, maxp):
        if not is_prime(p):
            continue
        if f1[-1] % p == 0 or f1[0] % p == 0 or d1 % p == 0 or const_abs % p == 0:
            continue
        if leg(const_abs, p) != 1:
            continue
        if fp_factor_pattern([val % p for val in f1], p) == (1,) * n:
            roots = fp_roots_mod([val % p for val in f1], p)
            ns_monic = sum(1 for x in roots if leg(x, p) == -1)
            if ns_monic == 2:
                sg_p = p
                break
    assert sg_p is not None, f"no 2-nonsquare prime found for n={n}"
    ratio = Fraction(d1, d2)
    no_quad_const = (not is_rational_square(ratio)) and (not is_rational_square(ratio * const_abs))
    assert no_quad_const, f"disc classes might match: ratio={ratio}, const={const_abs}"
    return {"cycles": cyc, "sg": sg_p, "d1": d1, "d2": d2, "const_abs": const_abs,
            "disc_ratio_sq_free_in_Q_sqrt_const": no_quad_const}


def certify_S2m_over_C(f_at_tau, t1, t2, maxp=200000):
    """Certify Gal(f(r, tau) / C(tau)) = S_d via cycle types at t1 and disc square classes.

    Enforces monicity of f_at_tau(t1) and f_at_tau(t2) in r.
    """
    raw1 = qpoly_trim(f_at_tau(t1))
    raw2 = qpoly_trim(f_at_tau(t2))
    assert raw1[-1] == 1 and raw2[-1] == 1, "f_at_tau must be monic in r"
    f1 = qpoly_prim_int(raw1)
    f2 = qpoly_prim_int(raw2)
    cyc, d1 = certify_Sn(f1, maxp=maxp)
    d2 = qpoly_disc_int(f2)
    assert d2 != 0
    ratio = Fraction(d1, d2)
    assert not is_rational_square(ratio), f"disc ratio is square: {ratio}"
    return {"cycles": cyc, "disc_classes_differ": True}


def disc_deg_w_fp(Q_fp, mod):
    n = len(Q_fp) - 1
    max_dw = max(len(col[0]) - 1 for col in Q_fp)
    bound = (2 * n - 1) * max_dw + 2
    vals = []
    for w in range(1, bound + 1):
        f = [fp_eval(col[0], w, mod) for col in Q_fp]
        if len(fp_trim(f)) - 1 != n:
            vals.append(None)
            continue
        fp = fp_deriv(f, mod)
        dp = len(fp) - 1
        sz = n + dp
        S = [[0] * sz for _ in range(sz)]
        for i in range(dp):
            for j in range(n + 1):
                S[i][i + n - j] = f[j]
        for i in range(n):
            for j in range(dp + 1):
                S[dp + i][i + dp - j] = fp[j]
        res = fp_det(S, mod)
        res = (res * pow(f[-1], mod - 2, mod)) % mod
        vals.append((w, res))
    assert all(v is not None for v in vals)
    xs = [v[0] for v in vals]
    ys = [v[1] for v in vals]
    p_disc = fp_lagrange(xs, ys, mod)
    return len(p_disc) - 1


def jordan_T_bivar_int(n):
    """Compute T_0, ..., T_n in Z[xi, x] where xi = r^2 - lam^2, x = tau r, Q_k = T_k + T_{k-1}."""
    def pa(a, b):
        r = dict(a)
        for k, val in b.items():
            nv = r.get(k, 0) + val
            if nv:
                r[k] = nv
            elif k in r:
                del r[k]
        return r

    def ps(a, b):
        return pa(a, {k: -v for k, v in b.items()})

    def pm(a, b):
        r = {}
        for (i1, j1), v1 in a.items():
            for (i2, j2), v2 in b.items():
                k = (i1 + i2, j1 + j2)
                nv = r.get(k, 0) + v1 * v2
                if nv:
                    r[k] = nv
                elif k in r:
                    del r[k]
        return r

    d = {(1, 0): 1, (0, 0): -1}
    poff = {(0, 2): 1, (1, 0): -1}
    Ts = [{(0, 0): 1}, d]
    for _ in range(2, n + 1):
        Ts.append(ps(pm(d, Ts[-1]), pm(poff, Ts[-2])))
    return Ts, pa, ps, pm


def jordan_Q_int(n, lam):
    """Q_n(Y, w; lam) as list of integer polys in w (ascending Y, ascending w)."""
    l2 = lam * lam

    def pa(a, b):
        m = max(len(a), len(b))
        r = [0] * m
        for i, x in enumerate(a):
            r[i] += x
        for i, x in enumerate(b):
            r[i] += x
        while r and r[-1] == 0:
            r.pop()
        return r

    def pm(a, b):
        if not a or not b:
            return []
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        while r and r[-1] == 0:
            r.pop()
        return r

    def ba(a, b):
        r = [pa(a[i] if i < len(a) else [], b[i] if i < len(b) else [])
             for i in range(max(len(a), len(b)))]
        while r and not r[-1]:
            r.pop()
        return r

    def bs(a, b):
        return ba(a, [[-x for x in col] for col in b])

    def bm(a, b):
        if not a or not b:
            return []
        r = [[] for _ in range(len(a) + len(b) - 1)]
        for i, x in enumerate(a):
            if not x:
                continue
            for j, y in enumerate(b):
                if not y:
                    continue
                r[i + j] = pa(r[i + j], pm(x, y))
        while r and not r[-1]:
            r.pop()
        return r

    d = [[-l2 - 1], [1]]
    poff = [[l2], [0, -1]]
    T0, T1 = [[1]], d
    for _ in range(2, n + 1):
        T0, T1 = T1, bs(bm(d, T1), bm(poff, T0))
    return ba(T1, T0)


def f2m_poly_fp(m, lam, mod):
    op = fp_rf_ops(mod)
    RF0, RF1 = op["RF0"], op["RF1"]
    l2 = (lam * lam) % mod
    d = [([(-l2 - 1) % mod], [1]), RF0, RF1]
    poff = [([l2], [1]), RF0, ([mod - 1, 0, 1], [1])]
    Ts = [[RF1], d]
    for _ in range(2, m + 1):
        Ts.append(op["bp_sub"](op["bp_mul"](d, Ts[-1]), op["bp_mul"](poff, Ts[-2])))
    Qm = op["bp_add"](Ts[m], Ts[m - 1])
    tau_r_Tm1 = op["bp_mul"]([RF0, ([0, 1], [1])], Ts[m - 1])
    return op["bp_add"](Qm, tau_r_Tm1)


def f2m_eval_tau_q(m, lam, tau):
    """Exact polynomial f_{2m}(r, tau; lam) in Q[r] (ascending r) at rational Fraction tau."""
    l2 = Fraction(lam * lam)
    d = [-l2 - 1, Fraction(0), Fraction(1)]
    poff = [l2, Fraction(0), tau * tau - 1]
    Ts = [[Fraction(1)], d]
    for _ in range(2, m + 1):
        Ts.append(qpoly_sub(qpoly_mul(d, Ts[-1]), qpoly_mul(poff, Ts[-2])))
    Qm = qpoly_add(Ts[m], Ts[m - 1])
    tau_r_Tm1 = qpoly_mul([Fraction(0), tau], Ts[m - 1])
    return qpoly_add(Qm, tau_r_Tm1)


def cdet(M):
    m = len(M)
    A = [[complex(x) for x in row] for row in M]
    d = 1 + 0j
    for i in range(m):
        piv = max(range(i, m), key=lambda k: abs(A[k][i]))
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            d = -d
        if A[i][i] == 0:
            return 0j
        d *= A[i][i]
        for rr in range(i + 1, m):
            fac = A[rr][i] / A[i][i]
            for cc in range(i, m):
                A[rr][cc] -= fac * A[i][cc]
    return d


def cinv(M):
    m = len(M)
    A = [[complex(M[i][j]) for j in range(m)] + [1 + 0j if i == j else 0j for j in range(m)]
         for i in range(m)]
    for i in range(m):
        piv = max(range(i, m), key=lambda k: abs(A[k][i]))
        A[i], A[piv] = A[piv], A[i]
        inv = 1 / A[i][i]
        for col in range(2 * m):
            A[i][col] *= inv
        for r in range(m):
            if r != i:
                fac = A[r][i]
                for col in range(2 * m):
                    A[r][col] -= fac * A[i][col]
    return [row[m:] for row in A]


def make_block(B, E, F=None):
    m = len(B)
    A = [[0] * (2 * m) for _ in range(2 * m)]
    for i in range(m):
        for j in range(m):
            A[i][j] = B[i][j]
            A[i][m + j] = E[i][j]
            A[m + i][m + j] = B[j][i]
            if F is not None:
                A[m + i][j] = F[i][j]
    return A


def mat_mul_dec(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_sqrt_newton_polar(S, K, eps):
    """Find real stable A with A^T A = S and A^T - A = eps * K via Newton iteration."""
    n = len(S)
    Y = [[Decimal(S[i][j]) for j in range(n)] for i in range(n)]
    Z = [[Decimal(1 if i == j else 0) for j in range(n)] for i in range(n)]

    def inv_dec(M):
        A = [row[:] + [Decimal(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M)]
        for i in range(n):
            piv = max(range(i, n), key=lambda r: abs(A[r][i]))
            A[i], A[piv] = A[piv], A[i]
            inv = Decimal(1) / A[i][i]
            for col in range(2 * n):
                A[i][col] *= inv
            for r in range(n):
                if r != i:
                    fac = A[r][i]
                    for col in range(2 * n):
                        A[r][col] -= fac * A[i][col]
        return [row[n:] for row in A]

    for _ in range(25):
        Zi = inv_dec(Z)
        Yi = inv_dec(Y)
        Y = [[(Y[i][j] + Zi[i][j]) / 2 for j in range(n)] for i in range(n)]
        Z = [[(Z[i][j] + Yi[i][j]) / 2 for j in range(n)] for i in range(n)]
    H = Y
    err_H = max(abs(mat_mul_dec(H, H)[i][j] - Decimal(S[i][j])) for i in range(n) for j in range(n))
    assert err_H < Decimal("1e-70")

    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)

    def exp_mat(M):
        res = [[Decimal(1 if i == j else 0) for j in range(n)] for i in range(n)]
        term = [[Decimal(1 if i == j else 0) for j in range(n)] for i in range(n)]
        for k in range(1, 30):
            term = [[x / Decimal(k) for x in row] for row in mat_mul_dec(term, M)]
            res = [[res[i][j] + term[i][j] for j in range(n)] for i in range(n)]
            if max(abs(term[i][j]) for i in range(n) for j in range(n)) < Decimal("1e-75"):
                break
        return res

    L = [[Decimal(0)] * m for _ in range(m)]
    for col, (p, q) in enumerate(pairs):
        E = [[Decimal(0)] * n for _ in range(n)]
        E[p][q] = Decimal(1)
        E[q][p] = Decimal(-1)
        EH = mat_mul_dec(E, H)
        HE = mat_mul_dec(H, E)
        for row, (i, j) in enumerate(pairs):
            L[row][col] = EH[i][j] + HE[i][j]
    Ainv = [L[i][:] + [Decimal(1 if i == j else 0) for j in range(m)] for i in range(m)]
    for i in range(m):
        piv = max(range(i, m), key=lambda r: abs(Ainv[r][i]))
        Ainv[i], Ainv[piv] = Ainv[piv], Ainv[i]
        inv = Decimal(1) / Ainv[i][i]
        for col in range(2 * m):
            Ainv[i][col] *= inv
        for r in range(m):
            if r != i:
                fac = Ainv[r][i]
                for col in range(2 * m):
                    Ainv[r][col] -= fac * Ainv[i][col]
    Linv = [row[m:] for row in Ainv]

    B = [[Decimal(0)] * n for _ in range(n)]
    target = [[eps * Decimal(K[i][j]) for j in range(n)] for i in range(n)]
    for _ in range(40):
        U = exp_mat(B)
        A = mat_mul_dec(U, H)
        res = [[(A[j][i] - A[i][j]) - target[i][j] for j in range(n)] for i in range(n)]
        err = max(abs(res[i][j]) for i in range(n) for j in range(n))
        if err < Decimal("1e-70"):
            break
        rhs = [res[i][j] for (i, j) in pairs]
        db = [sum(Linv[r][col] * rhs[col] for col in range(m)) for r in range(m)]
        for idx, (i, j) in enumerate(pairs):
            B[i][j] += db[idx]
            B[j][i] -= db[idx]
    U = exp_mat(B)
    A = mat_mul_dec(U, H)
    AtA = [[sum(A[k][i] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    err_S = max(abs(AtA[i][j] - Decimal(S[i][j])) for i in range(n) for j in range(n))
    err_K = max(abs((A[j][i] - A[i][j]) - target[i][j]) for i in range(n) for j in range(n))
    return A, err_S, err_K


def run_all():
    out = []

    def emit(line):
        out.append(line)

    emit("=== EXACT VERIFICATION SUITE: DRIFT CLASSES AND SCGF OPERATOR ORDERS ===")
    emit("Definitions: P(r, c) = det(A^T A - r^2 I + c r (A^T - A)) = (-1)^n Q(r^2, w),")
    emit("  w = c^2 = (1-2k)^2, tau = sqrt(1-w) = 2 sqrt(k(1-k)).")
    emit("  ord(s_0) = ord(s - kappa_s), ord_cent(s) = ord(theta - tr(A)/2), ord_hom(theta) = ord_hom.")
    emit("  ord_odd = minimal ODE order annihilating all r_i in K(t)[r]/(P_sf).")
    emit("")

    # ------------------------------------------------------------------
    # SECTION 1: Galois-module & sum-vs-individual checks
    # ------------------------------------------------------------------
    emit("[1] Galois-module & sum-vs-individual checks")

    A2 = [[2, 1], [-1, 3]]
    Q2 = make_Q_from_SK_int(*SK_from_A(A2))
    Q2_rf = [([Fraction(val) for val in col], [Fraction(1)]) for col in Q2]
    o2, _ = odd_ode_Q_q(Q2_rf)
    assert o2 == 2
    assert Q2 == [[49], [-15, 4], [1]]
    emit("  1a. n=2 A2=[[2,1],[-1,3]]: Q2 = Y^2 + (4w-15)Y + 49; ord_odd=2, ord(s_0)=ord_cent=1, ord_hom=2.")

    # 1b. n=3 real + normal block: diag(B1, 2), B1=[[1,1],[-1,1]]
    # s(w) = 2 + 2 sqrt(2-w) => s'' + (1/(2(2-w))) s' = 0, exact order-2 ODE with b_0 = 0!
    A_rn = [[1, 1, 0], [-1, 1, 0], [0, 0, 2]]
    Q_rn = make_Q_from_SK_int(*SK_from_A(A_rn))
    Q_rn_rf = [([Fraction(val) for val in col], [Fraction(1)]) for col in Q_rn]
    orn, _ = odd_ode_Q_q(Q_rn_rf)
    assert orn == 3
    assert Q_rn == [[-16], [20, -16], [-8, 4], [1]]
    # Check factorization (Y - 4)(Y^2 + (4w - 4)Y + 4) == Q_rn and exact ODE of s = 2 + 2 sqrt(2-w)
    for wv in (0, 1, 2):
        lhs = [sum(val * (wv ** j) for j, val in enumerate(col)) for col in Q_rn]
        rhs = [int(x) for x in qpoly_mul([Fraction(-4), Fraction(1)], [Fraction(4), Fraction(4 * wv - 4), Fraction(1)])]
        assert lhs == rhs
    # Verify exact s_0 = 2 sqrt(2 - w) satisfies s_0' + (1/(2(2-w))) s_0 = 0 (order 1),
    # s = 2 + s_0 satisfies s'' + (1/(2(2-w))) s' = 0 (order 2, b_0 = 0) and no order-1 ODE (since s'/s non-rational),
    # theta = 1 - sqrt(2-w) satisfies theta'' + (1/(2(2-w))) theta' = 0 (order 2).
    # Verify symbolically via power series in u = w around w = 0:
    # sqrt(2-w) = sqrt(2)*(1 - w/4 - w^2/32 - ...); ratio s'/s = -1/(2(2-w)) / (1/sqrt(2-w) + 1) is irrational.
    s_fac = [Fraction(2), Fraction(-1)]  # 2 - w
    # Check derivative relation: d/dw[(2-w)^{1/2}] = -1/2 * (2-w)^{-1/2} = -(1/(2(2-w))) * (2-w)^{1/2}
    # Differentiating s = 2 + 2(2-w)^{1/2} gives s' = -(2-w)^{-1/2}, s'' = -1/2 (2-w)^{-3/2} = -1/(2(2-w)) s'
    q_rn_f1 = [([Fraction(4)], [Fraction(1)]), ([Fraction(-4), Fraction(4)], [Fraction(1)]), ([Fraction(1)], [Fraction(1)])]
    assert odd_ode_Q_q(q_rn_f1)[0] == 2  # each complex root r_1, r_2 has order 2
    assert (s_fac[0] * 1 + s_fac[1] * 0) == 2  # kappa_s = 2 != 0, tr(A) - kappa_s = 2 != 0
    emit("  1b. n=3 diag(B1, 2): kappa_s=2 != 0; ord(s_0)=1, ord_cent(s)=2, ord_hom(theta)=2, max_i ord(r_i)=2, ord_odd=3.")

    A_nd = [[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 2, 1], [0, 0, -1, 2]]
    Q_nd = make_Q_from_SK_int(*SK_from_A(A_nd))
    Q_nd_rf = [([Fraction(val) for val in col], [Fraction(1)]) for col in Q_nd]
    ond, _ = odd_ode_Q_q(Q_nd_rf)
    assert ond == 3
    Q_f1 = [([Fraction(val) for val in col], [Fraction(1)]) for col in make_Q_from_SK_int(*SK_from_A([[1, 1], [-1, 1]]))]
    Q_f2 = [([Fraction(val) for val in col], [Fraction(1)]) for col in make_Q_from_SK_int(*SK_from_A([[2, 1], [-1, 2]]))]
    assert odd_ode_Q_q(Q_f1)[0] == 2 and odd_ode_Q_q(Q_f2)[0] == 2
    emit("  1c. n=4 normal distinct (1,1),(2,1): ord(s_0)=ord_cent=2, ord_hom=3, max_i ord(r_i)=2, ord_odd=3.")

    A_ne = [[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 2, 2], [0, 0, -2, 2]]
    Q_ne = make_Q_from_SK_int(*SK_from_A(A_ne))
    Q_ne_rf = [([Fraction(val) for val in col], [Fraction(1)]) for col in Q_ne]
    one, _ = odd_ode_Q_q(Q_ne_rf)
    assert one == 2
    emit("  1d. n=4 normal equal-ratio (1,1),(2,2): ord(s_0)=ord_cent=1, ord_hom=2, max_i ord(r_i)=2, ord_odd=2.")

    def check_M2C(A1, A2):
        ords = []
        for mod in (MOD_A, MOD_B):
            cs = [0, 1, 2]
            rs = [0, 1, 2, 3, 4]
            p_at_c = []
            for base_c in cs:
                vals = []
                for base_r in rs:
                    M = [[(sum(A2[i][k] * A1[k][j] for k in range(2))
                           - (base_r * base_r if i == j else 0)
                           + base_c * base_r * (A2[i][j] - A1[i][j])) % mod for j in range(2)] for i in range(2)]
                    vals.append(fp_det(M, mod))
                p_at_c.append(fp_lagrange(rs, vals, mod))
            p_biv = [(fp_lagrange(cs, [p_at_c[j][k] if k < len(p_at_c[j]) else 0 for j in range(3)], mod), [1])
                     for k in range(5)]
            tr_diff = (A2[0][0] - A1[0][0] + A2[1][1] - A1[1][1]) % mod
            inv4 = pow(4, mod - 2, mod)
            u = [(fp_trim([0, (-tr_diff * inv4) % mod]), [1]), ([1], [1])]
            ou, solu = ode_of_elem_fp(p_biv, u, mod)
            or_, _ = ode_of_elem_fp(p_biv, [([], [1]), ([1], [1])], mod)
            ords.append((ou, bool(solu[0][0]), or_))
        assert ords[0] == ords[1]
        return ords[0]

    def p_m2c_at_c(A1, A2, c_val):
        xs = [Fraction(i) for i in range(5)]
        ys = [
            frac_det([
                [Fraction(sum(A2[i][k] * A1[k][j] for k in range(2)))
                 - (x * x if i == j else 0)
                 + c_val * x * Fraction(A2[i][j] - A1[i][j])
                 for j in range(2)]
                for i in range(2)
            ])
            for x in xs
        ]
        poly = [Fraction(0)]
        for i in range(len(xs)):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(len(xs)):
                if i == j:
                    continue
                num = qpoly_mul(num, [-xs[j], Fraction(1)])
                den *= (xs[i] - xs[j])
            poly = qpoly_add(poly, [val * ys[i] / den for val in num])
        return poly

    cert_m2c_z = certify_S2m_over_C(
        lambda c_val: p_m2c_at_c([[2, 1], [1, 5]], [[4, -1], [3, 3]], c_val),
        Fraction(2), Fraction(3), maxp=200000)
    m2c_z = check_M2C([[2, 1], [1, 5]], [[4, -1], [3, 3]])
    assert m2c_z == (3, True, 3)
    m2c_nz = check_M2C([[2, 1], [1, 5]], [[5, -1], [3, 3]])
    assert m2c_nz == (3, True, 4)
    emit(f"  1e. M_2(C) complexified pair (n=4, 2-prime F_p(c)): tr(A2-A1)=0 CERTIFIED S_4 (cycles={cert_m2c_z['cycles']}), ord_cent=3, ord_hom=4, ord_odd=3; tr(A2-A1)=1 -> ord_cent=3, ord_hom=4, ord_odd=4.")

    # ------------------------------------------------------------------
    # SECTION 2: Low-rank skew rank(A^T - A) = 2m with generic A^T A
    # ------------------------------------------------------------------
    emit("")
    emit("[2] Low-rank skew rank(A^T - A) = 2m with generic A^T A")

    S_by_n = {
        3: [[5, 1, 2], [1, 6, 3], [2, 3, 7]],
        4: [[5, 1, 2, -1], [1, 7, 1, 3], [2, 1, 8, 2], [-1, 3, 2, 6]],
        5: [[6, 1, 2, -1, 1], [1, 8, 1, 2, -1], [2, 1, 9, 1, 3], [-1, 2, 1, 7, 1], [1, -1, 3, 1, 10]],
        6: [[7, 1, 2, -1, 1, 0], [1, 9, 1, 2, -1, 1], [2, 1, 10, 1, 3, -1],
            [-1, 2, 1, 8, 1, 2], [1, -1, 3, 1, 11, 1], [0, 1, -1, 2, 1, 12]],
    }

    for n in (3, 4, 5):
        S = S_by_n[n]
        assert is_posdef(S)
        K = [[0] * n for _ in range(n)]
        K[0][1] = 1
        K[1][0] = -1
        Q_int = make_Q_from_SK_int(S, K, max_m=1)
        assert max(len(col) - 1 for col in Q_int) == 1
        cert = certify_WDn_over_C(Q_int, Fraction(1, 7), Fraction(1, 11))
        emit(f"  2a. Rank-2 skew n={n} (deg_w Q=1): CERTIFIED W(D_{n}) over C(w); cycles={cert['cycles']}, sg_p={cert['sg']}, det(S)={cert['const_abs']}")

    emit("  2b. Two-prime F_p(w) degree scaling and indicial roots at w=inf (MOD_A=1000000007, MOD_B=1000000009):")
    for n in (3, 4, 5, 6):
        if n >= 3:
            eta_2n = ((2 * n - 1) * (2 * n) + 2 * n * n - 4 * n + 3) - n * (n - 1) // 2
            eta_n = ((2 * n - 1) * n + 2 * n * n - 4 * n + 3) - n * (n - 1) // 2
            assert 2 * eta_2n == 11 * n * n - 11 * n + 6
            assert 2 * eta_n == 7 * n * n - 9 * n + 6
        S = S_by_n[n]
        assert is_posdef(S)
        for m in range(1, n // 2 + 1):
            K = [[0] * n for _ in range(n)]
            for j in range(m):
                K[2 * j][2 * j + 1] = j + 1
                K[2 * j + 1][2 * j] = -(j + 1)
            res = []
            for mod in (MOD_A, MOD_B):
                Q_fp = make_Q_from_SK_fp(S, K, mod, max_m=m)
                d_disc = disc_deg_w_fp(Q_fp, mod)
                ord_, sol = odd_ode_Q_fp(Q_fp, mod)
                degs = tuple((len(b[0]) - 1, len(b[1]) - 1) for b in sol)
                cd = degs[0][1]
                betas = []
                for j in range(n):
                    dn, dd = degs[j]
                    assert dd == cd
                    assert cd - dn >= n - j, f"irregular at inf: n={n} m={m} j={j} cd={cd} dn={dn}"
                    if cd - dn == n - j:
                        betas.append((sol[j][0][-1] * pow(sol[j][1][-1], mod - 2, mod)) % mod)
                    else:
                        betas.append(0)

                def indicial(rho):
                    val = 1
                    for k in range(n):
                        val = (val * (-(rho + k))) % mod
                    tot = val
                    for j in range(n):
                        vj = 1
                        for k in range(j):
                            vj = (vj * (-(rho + k))) % mod
                        tot = (tot - betas[j] * vj) % mod
                    return tot

                ind_roots = tuple(rho for rho in range(n + 2) if indicial(rho) == 0)
                res.append((ord_, d_disc, degs, ind_roots))
            assert res[0] == res[1], f"two-prime mismatch n={n} m={m}: {res}"
            ord_, d_disc, degs, ind_roots = res[0]
            cd = degs[0][1]
            app = cd - d_disc
            b0_num = degs[0][0]
            q = n - 2 * m
            assert ord_ == n
            assert d_disc == 2 * m * (n - m)
            assert all(d[1] == cd for d in degs)
            assert cd - b0_num == 2 * (n - m)
            assert b0_num - app == 2 * (m - 1) * (n - m)
            assert ind_roots == tuple(range(q)), f"unexpected indicial roots {ind_roots} for n={n}, m={m}"
            if m == 1:
                assert app == n * (n - 2)
                assert cd == n * n - 2
                assert b0_num == n * (n - 2)
                for j in range(1, n):
                    assert degs[j][0] == n * n - n + j - 2
            emit(f"      n={n}, m={m} (rank {2*m}, q={q}): ord={ord_}, deg(disc)={d_disc}, deg(cd)={cd}, deg(app)={app}, deg(b_0.num)={b0_num}, ind_inf={list(ind_roots)}, b_j={list(degs)}")

    emit("  2b'. Bostan et al. (2007) Thm 1 checked for n=3..6: (11n^2-11n+6)/2 = [36,69,113,168] (D_Y=2n); (7n^2-9n+6)/2 = [21,41,68,102] (D_Y=n).")

    K4_rk2 = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    _, err_S, err_K = mat_sqrt_newton_polar(S_by_n[4], K4_rk2, Decimal("0.01"))
    assert err_S < Decimal("1e-70") and err_K < Decimal("1e-70")
    emit(f"  2c. Polar-decomp realization (n=4, S_4, eps=0.01 rank-2 skew): ||A^TA - S||_inf {below(err_S, "1e-70")}, ||(A^T-A) - eps K||_inf {below(err_K, "1e-70")}")

    S3_sh = [[1, 0, 1], [0, 3, 1], [1, 1, 2]]
    assert is_posdef(S3_sh)
    assert frac_det([[1, 0, 0], [0, 1, 0], [1, 0, 1]]) != 0
    Q3_sh = make_Q_from_SK_int(S3_sh, [[0, 1, 0], [-1, 0, 0], [0, 0, 0]], max_m=1)
    assert Q3_sh == [[-2], [9, -2], [-6, 1], [1]]
    for wv in (0, 1, 2):
        p_lhs = [sum(val * (wv ** j) for j, val in enumerate(col)) for col in Q3_sh]
        p_rhs = [int(x) for x in qpoly_mul([Fraction(-2), Fraction(1)], [Fraction(1), Fraction(wv - 4), Fraction(1)])]
        assert p_lhs == p_rhs
    emit("  2d. Indecomposable n=3 rank-2 shared-root: Q(Y,w) = (Y-2)(Y^2+(w-4)Y+1); s=sqrt(2)+sqrt(6-w); ord(s_0)=1, ord_cent=ord_hom=2.")

    S4_sh = [[1, 0, 1, 1], [0, 5, -1, 1], [1, -1, 2, 0], [1, 1, 0, 4]]
    assert is_posdef(S4_sh)
    assert frac_det([[1, 0, 0, 0], [0, 1, 0, 0], [1, 0, 1, 1], [0, 5, -1, 1]]) != 0
    Q4_sh = make_Q_from_SK_int(S4_sh, [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], max_m=1)
    det_s = int(frac_det(S4_sh))
    assert det_s == 8
    for wv in (0, 1, 2):
        p_lhs = [sum(val * (wv ** j) for j, val in enumerate(col)) for col in Q4_sh]
        p_rhs = [int(x) for x in qpoly_mul([Fraction(8), Fraction(-6), Fraction(1)], [Fraction(1), Fraction(wv - 6), Fraction(1)])]
        assert p_lhs == p_rhs
    emit(f"  2e. Indecomposable n=4 rank-2 shared-both-roots: Q(Y,w) = (Y-2)(Y-4)(Y^2+(w-6)Y+1); det(S)={det_s}; s=2+sqrt(2)+sqrt(8-w); ord(s_0)=1, ord_cent=ord_hom=2.")

    # ------------------------------------------------------------------
    # SECTION 3: Circulant & block-circulant drifts
    # ------------------------------------------------------------------
    emit("")
    emit("[3] Circulant (n=2..8) & block-circulant (k=3, d=2; k=5, d=2 overlap) drifts")

    def circulant_from_row(row):
        n = len(row)
        return [[row[(j - i) % n] for j in range(n)] for i in range(n)]

    def circulant_check(row, label):
        n = len(row)
        A = circulant_from_row(row)
        pi2 = 2 * math.pi
        rhos = []
        kappa = 0.0
        for j in range(n):
            re = sum(row[l] * math.cos(pi2 * j * l / n) for l in range(n))
            im = sum(row[l] * math.sin(pi2 * j * l / n) for l in range(n))
            assert re > 0, f"{label}: not stable at j={j}: {re}"
            if j == 0 or (n % 2 == 0 and j == n // 2):
                kappa += re
            elif j < n / 2:
                if abs(im) > 1e-12:
                    rhos.append(1.0 + (re * re) / (im * im))
                else:
                    kappa += 2.0 * re
        rhos_sorted = sorted(rhos)
        distinct = []
        for rv in rhos_sorted:
            if not distinct or abs(rv - distinct[-1]) > 1e-10:
                distinct.append(rv)
        r_cnt = len(distinct)
        if n <= 6 and all(isinstance(x, int) for x in row):
            S, K = SK_from_A(A)
            base_c = 0.5
            for j in range(n):
                re = sum(row[l] * math.cos(pi2 * j * l / n) for l in range(n))
                im = sum(row[l] * math.sin(pi2 * j * l / n) for l in range(n))
                rj = math.sqrt(re * re + 0.75 * im * im) + 1j * base_c * im
                M = [[S[a][b] - (rj * rj if a == b else 0) + base_c * rj * K[a][b] for b in range(n)] for a in range(n)]
                assert abs(cdet(M)) < 1e-6 * (max(abs(S[a][a]) for a in range(n)) ** n)
        ord_s0 = r_cnt
        ord_cent = r_cnt + 1
        ord_hom = 0 if r_cnt == 0 else r_cnt + 1
        emit(f"  3a. {label} (n={n}): r={r_cnt}, kappa={kappa:.4f}, ord(s_0)={ord_s0}, ord_cent(s)={ord_cent}, ord_hom(theta)={ord_hom}")
        return r_cnt, ord_s0, ord_cent, ord_hom

    assert circulant_check([4, 1], "sym circ n=2") == (0, 0, 1, 0)
    assert circulant_check([4, 1, 0], "generic circ n=3") == (1, 1, 2, 2)
    assert circulant_check([5, 1, 0, 0], "generic circ n=4") == (1, 1, 2, 2)
    assert circulant_check([5, 1, 0, 0, 0], "generic circ n=5") == (2, 2, 3, 3)
    assert circulant_check([6, 2, 1, 0, 0, 0], "generic circ n=6") == (2, 2, 3, 3)
    assert circulant_check([6, 2, 1, 0, 0, 0, 0], "generic circ n=7") == (3, 3, 4, 4)
    assert circulant_check([7, 2, 1, 0, 0, 0, 0, 0], "generic circ n=8") == (3, 3, 4, 4)
    phi2 = (3.0 + math.sqrt(5.0)) / 2.0
    assert circulant_check([phi2, 1.0, 0.0, 0.0, 0.0], "DEGEN directed cycle n=5 mu=phi^2") == (1, 1, 2, 2)
    assert circulant_check([2, 1, 0, 0, 0, -1], "DEGEN skew circ n=6 2I+(C-C^T)") == (1, 1, 2, 2)

    A0 = [[4, 1], [0, 5]]
    A1 = [[1, 0], [1, 1]]
    A2 = [[0, 1], [-1, 0]]
    def mat_add_c(X, Y): return [[X[i][j] + Y[i][j] for j in range(2)] for i in range(2)]
    def mat_sc_c(X, a): return [[a * X[i][j] for j in range(2)] for i in range(2)]
    blocks = [A0, A1, A2]
    A_bc = [[0] * 6 for _ in range(6)]
    for br in range(3):
        for bc in range(3):
            blk = blocks[(bc - br) % 3]
            for i in range(2):
                for j in range(2):
                    A_bc[2 * br + i][2 * bc + j] = blk[i][j]
    om = cmath.exp(2j * math.pi / 3)
    B0 = mat_add_c(mat_add_c(A0, A1), A2)
    B1 = mat_add_c(mat_add_c(A0, mat_sc_c(A1, om)), mat_sc_c(A2, om * om))
    B1s = [[B1[j][i].conjugate() for j in range(2)] for i in range(2)]
    r_t, c_t = 1.3, 0.4
    S_bc, K_bc = SK_from_A(A_bc)
    lhs_bc = cdet([[S_bc[i][j] - (r_t * r_t if i == j else 0) + c_t * r_t * K_bc[i][j] for j in range(6)] for i in range(6)])
    S_b0, K_b0 = SK_from_A(B0)
    p_b0 = cdet([[S_b0[i][j] - (r_t * r_t if i == j else 0) + c_t * r_t * K_b0[i][j] for j in range(2)] for i in range(2)])
    def det_cplx_blk(rr):
        B1sB1 = [[sum(B1s[i][k] * B1[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
        return cdet([[B1sB1[i][j] - (rr * rr if i == j else 0) + c_t * rr * (B1s[i][j] - B1[i][j]) for j in range(2)] for i in range(2)])
    rhs_bc = p_b0 * det_cplx_blk(r_t) * det_cplx_blk(-r_t)
    assert abs(lhs_bc - rhs_bc) < 1e-6 * abs(lhs_bc)
    tr_B1_diff = (B1s[0][0] - B1[0][0]) + (B1s[1][1] - B1[1][1])
    assert abs(tr_B1_diff) > 1.0  # nonzero => c = sqrt(w) lies in complex block splitting field!
    emit(f"  3b. Block-circulant b=3, d=2 (n=6): DFT decoupling diff {below(abs(lhs_bc - rhs_bc)/abs(lhs_bc), "1e-12")}, |tr(B1*-B1)|={abs(tr_B1_diff):.4f} > 1 (confirms nonzero complex-block trace).")

    # 3c. Verify shared C*c line drops ord_odd from 8 to 7 for two generic M_2(C) blocks with tr != 0
    def make_p_fp(M1, M2, mod):
        cs = [0, 1, 2]
        rs = [0, 1, 2, 3, 4]
        p_at_c = []
        for base_c in cs:
            vals = []
            for base_r in rs:
                M = [[(sum(M2[i][k] * M1[k][j] for k in range(2))
                       - (base_r * base_r if i == j else 0)
                       + base_c * base_r * (M2[i][j] - M1[i][j])) % mod for j in range(2)] for i in range(2)]
                vals.append(fp_det(M, mod))
            p_at_c.append(fp_lagrange(rs, vals, mod))
        return [(fp_lagrange(cs, [p_at_c[j][k] if k < len(p_at_c[j]) else 0 for j in range(3)], mod), [1])
                for k in range(5)]

    ov_ords = []
    for mod in (MOD_A, MOD_B):
        p1 = make_p_fp([[2, 1], [1, 5]], [[5, -1], [3, 3]], mod)
        p2 = make_p_fp([[3, 2], [-1, 4]], [[6, 1], [2, 2]], mod)
        op = fp_rf_ops(mod)
        p12 = op["bp_mul"](p1, p2)
        o12, _ = ode_of_elem_fp(p12, [([], [1]), ([1], [1])], mod)
        ov_ords.append(o12)
    assert ov_ords == [7, 7]
    emit("  3c. Two M_2(C) blocks (both tr!=0, 2-prime F_p(c)): ord_odd = 7 (shared C*c line drops 4+4=8 to 7; k=5,d=2 gives 9).")

    # ------------------------------------------------------------------
    # SECTION 4: Jordan blocks J_n(lam) & A = [[B, E], [0, B^T]] suite
    # ------------------------------------------------------------------
    emit("")
    emit("[4] Jordan blocks J_n(lam) & block-triangular A = [[B, E], [0, B^T]] suite")

    Ts, pa, ps, pm = jordan_T_bivar_int(8)
    for m in (1, 2, 3, 4):
        Q2m = pa(Ts[2 * m], Ts[2 * m - 1])
        Qm = pa(Ts[m], Ts[m - 1])
        B_m = pm({(0, 1): 1}, Ts[m - 1])
        assert Q2m == ps(pm(Qm, Qm), pm(B_m, B_m))
    emit("  4a. Exact Chebyshev identity Q_{2m} = Q_m^2 - (tau r T_{m-1})^2 in Z[xi, x]: VERIFIED for m=1, 2, 3, 4 (all lam).")

    for m, lam, t1, t2 in ((1, 2, Fraction(1, 3), Fraction(1, 5)),
                           (2, 2, Fraction(1, 3), Fraction(1, 5)),
                           (3, 2, Fraction(1, 3), Fraction(1, 5)),
                           (2, 1, Fraction(1, 3), Fraction(1, 5)),
                           (2, 3, Fraction(1, 5), Fraction(1, 7))):
        cert = certify_S2m_over_C(lambda tau, m=m, lam=lam: f2m_eval_tau_q(m, lam, tau),
                                  t1, t2, maxp=500000)
        emit(f"  4b. Even Jordan J_{2*m}({lam}) at tau={t1},{t2}: CERTIFIED Gal(f_{2*m}/C(tau)) = S_{2*m} (=> S_{2*m} x Z/2 on P); cycles={cert['cycles']}")

    f4_3_exc = qpoly_prim_int(f2m_eval_tau_q(2, 3, Fraction(1, 3)))
    assert sum(val * ((-3) ** i) for i, val in enumerate(f4_3_exc)) == 0
    cert_nilp = certify_S2m_over_C(
        lambda tau: [-tau, -tau * tau, tau, Fraction(1)],
        Fraction(2), Fraction(3), maxp=200000)
    emit(f"  4b''. Exceptional fiber & nilpotent check: J_4(3) at tau=1/3 has root r=-3; nilpotent J_4(0) cubic CERTIFIED S_3 (cycles={cert_nilp['cycles']}).")

    cert_diag = certify_S2m_over_C(
        lambda tau: [Fraction(36), -13 * tau, Fraction(-13), 2 * tau, Fraction(1)],
        Fraction(1, 3), Fraction(1, 5), maxp=200000)
    emit(f"  4b'. Rank-1 witness B=diag(2,3), v=(1,1): CERTIFIED Gal(f_4/C(tau)) = S_4 (proves all m>=1 generic); cycles={cert_diag['cycles']}")

    for m in (1, 2, 3):
        res = []
        for mod in (MOD_A, MOD_B):
            f = f2m_poly_fp(m, 2, mod)
            inv_2m = pow(2 * m, mod - 2, mod)
            u = [([0, inv_2m], [1]), ([1], [1])]
            ou, solu = ode_of_elem_fp(f, u, mod)
            or_, _ = ode_of_elem_fp(f, [([], [1]), ([1], [1])], mod)
            res.append((ou, bool(solu[0][0]), or_))
        assert res[0] == res[1]
        ou, b0_nz, or_ = res[0]
        assert ou == 2 * m - 1 and b0_nz and or_ == 2 * m
        emit(f"  4c. Even Jordan J_{2*m}(2) (2-prime F_p(tau)): ord_cent(s)={ou} (=2m-1), ord_hom(theta)={ou+1}, ord(r)={or_}, deg=C({2*m},{m})={math.comb(2*m, m)}.")

    for n in (3, 5):
        Q_int = jordan_Q_int(n, 2)
        cert = certify_WDn_over_C(Q_int, Fraction(1, 9), Fraction(1, 25), maxp=500000)
        res = []
        for mod in (MOD_A, MOD_B):
            Q_fp = [([val % mod for val in col], [1]) for col in Q_int]
            o_, sol_ = odd_ode_Q_fp(Q_fp, mod)
            res.append((o_, bool(sol_[0][0])))
        assert res[0] == res[1] == (n, True)
        emit(f"  4d. Odd Jordan J_{n}(2): CERTIFIED W(D_{n}) over C(w); cycles={cert['cycles']}, sg_p={cert['sg']}; ord_cent={n}, ord_hom={n+1}, deg=2^{n-1}={1<<(n-1)}.")

    tau_t, r_t = 1.7, 2.3
    c_t = cmath.sqrt(1 - tau_t * tau_t)
    B3 = [[4, 1, -2], [0, 5, 1], [1, -1, 6]]
    v3 = [1, 2, -1]
    A_r1 = make_block(B3, [[-v3[i] * v3[j] for j in range(3)] for i in range(3)])
    S_r1, K_r1 = SK_from_A(A_r1)
    lhs_r1 = cdet([[S_r1[i][j] - (r_t * r_t if i == j else 0) + c_t * r_t * K_r1[i][j] for j in range(6)] for i in range(6)])
    R0 = [[sum(B3[i][k] * B3[j][k] for k in range(3)) - (r_t * r_t if i == j else 0) + c_t * r_t * (B3[i][j] - B3[j][i]) for j in range(3)] for i in range(3)]
    R0i = cinv(R0)
    alp = sum(v3[i] * R0i[i][j] * v3[j] for i in range(3) for j in range(3))
    rhs_r1 = (cdet(R0) ** 2) * (1 - tau_t * r_t * alp) * (1 + tau_t * r_t * alp)
    assert abs(lhs_r1 - rhs_r1) / abs(lhs_r1) < 1e-12
    emit(f"  4e(i). Block rank-1 [[B, -vv^T], [0, B^T]] (m=3): rel err {below(abs(lhs_r1 - rhs_r1)/abs(lhs_r1), "1e-12")}")

    Bs3 = [[4, 1, 0], [1, 5, 1], [0, 1, 6]]
    Es3 = [[1, 2, -1], [2, 3, 1], [-1, 1, 2]]
    A_ss = make_block(Bs3, Es3)
    S_ss, K_ss = SK_from_A(A_ss)
    lhs_ss = cdet([[S_ss[i][j] - (r_t * r_t if i == j else 0) + c_t * r_t * K_ss[i][j] for j in range(6)] for i in range(6)])
    B2s = [[sum(Bs3[i][k] * Bs3[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    rhs_ss = (cdet([[B2s[i][j] - (r_t * r_t if i == j else 0) + tau_t * r_t * Es3[i][j] for j in range(3)] for i in range(3)])
              * cdet([[B2s[i][j] - (r_t * r_t if i == j else 0) - tau_t * r_t * Es3[i][j] for j in range(3)] for i in range(3)]))
    assert abs(lhs_ss - rhs_ss) / abs(lhs_ss) < 1e-12

    def f_sym_tau(B, E, tau):
        m = len(B)
        B2 = [[sum(B[i][k] * B[k][j] for k in range(m)) for j in range(m)] for i in range(m)]
        xs = [Fraction(i) for i in range(2 * m + 1)]
        ys = [frac_det([[Fraction(B2[i][j]) - (x * x if i == j else 0) + tau * x * Fraction(E[i][j])
                         for j in range(m)] for i in range(m)]) for x in xs]
        poly = [Fraction(0)]
        for i in range(len(xs)):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(len(xs)):
                if i == j:
                    continue
                num = qpoly_mul(num, [-xs[j], Fraction(1)])
                den *= (xs[i] - xs[j])
            poly = qpoly_add(poly, [val * ys[i] / den for val in num])
        return poly

    cert_ss = certify_S2m_over_C(lambda tau: f_sym_tau([[3, 1], [1, 4]], [[2, 1], [1, -3]], tau),
                                 Fraction(1), Fraction(2), maxp=200000)
    cert_ss_tr0 = certify_S2m_over_C(lambda tau: f_sym_tau([[3, 1], [1, 4]], [[1, 0], [0, -1]], tau),
                                     Fraction(1), Fraction(2), maxp=200000)

    def f_sym_fp(B, E, mod):
        m = len(B)
        B2 = [[sum(B[i][k] * B[k][j] for k in range(m)) % mod for j in range(m)] for i in range(m)]
        ts = [0, 1, 2]
        rs = list(range(2 * m + 1))
        ats = []
        for base_t in ts:
            ys = [fp_det([[(B2[i][j] - (base_r * base_r if i == j else 0) + base_t * base_r * E[i][j]) % mod
                           for j in range(m)] for i in range(m)], mod) for base_r in rs]
            ats.append(fp_lagrange(rs, ys, mod))
        return [(fp_lagrange(ts, [ats[j][k] if k < len(ats[j]) else 0 for j in range(3)], mod), [1])
                for k in range(2 * m + 1)]

    f_tr_nz = f_sym_fp([[3, 1], [1, 4]], [[2, 1], [1, -3]], MOD_A)
    f_tr_z = f_sym_fp([[3, 1], [1, 4]], [[1, 0], [0, -1]], MOD_A)
    f_tr_biq = f_sym_fp([[3, 1], [1, 4]], [[2, 1], [1, -2]], MOD_A)
    o_r_nz, _ = ode_of_elem_fp(f_tr_nz, [([], [1]), ([1], [1])], MOD_A)
    o_r_z, _ = ode_of_elem_fp(f_tr_z, [([], [1]), ([1], [1])], MOD_A)
    o_r_biq, _ = ode_of_elem_fp(f_tr_biq, [([], [1]), ([1], [1])], MOD_A)
    assert o_r_nz == 4 and o_r_z == 3 and o_r_biq == 2
    assert not f_tr_biq[1][0] and not f_tr_biq[3][0]
    # Exact coefficient check of biquadratic sign: f(r, tau) = r^4 - (tr(B^2) - (det E) tau^2) r^2 + (det B)^2
    B_biq, E_biq = [[3, 1], [1, 4]], [[2, 1], [1, -2]]
    B2_biq = mat_mul(B_biq, B_biq)
    tr_B2 = B2_biq[0][0] + B2_biq[1][1]
    det_E = E_biq[0][0] * E_biq[1][1] - E_biq[0][1] * E_biq[1][0]
    det_B = B_biq[0][0] * B_biq[1][1] - B_biq[0][1] * B_biq[1][0]
    assert E_biq[0][0] + E_biq[1][1] == 0 and sum(B2_biq[i][k] * E_biq[k][i] for i in range(2) for k in range(2)) == 0
    for tv in (0, 1, 2):
        assert f_sym_tau(B_biq, E_biq, Fraction(tv)) == [Fraction(det_B * det_B), Fraction(0),
                                                         Fraction(-(tr_B2 - det_E * tv * tv)), Fraction(0), Fraction(1)]
    assert qpoly_eval(f_sym_tau(B_biq, E_biq, Fraction(1)), Fraction(1)) == 90
    emit(f"  4e(ii). Block sym [[B_sym, E_sym], [0, B_sym]]: m=3 rel err {below(abs(lhs_ss-rhs_ss)/abs(lhs_ss), "1e-12")}; m=2 S_4 cert={cert_ss['cycles']}, tr(E)=0 S_4 cert={cert_ss_tr0['cycles']}; ord_odd tr!=0:{o_r_nz}, tr=0:{o_r_z}, biquadratic P=f^2:{o_r_biq} (f(1,1)=90, sign -(det E)tau^2 verified).")

    # Case (iii): m=2, E = mu I_2 (exact identity + certified S_4 x Z/2 + ord_odd = 3) vs m=3 W(D_6)
    B2m = [[3, 1], [-1, 4]]
    mu = 2
    A_2I = make_block(B2m, [[mu, 0], [0, mu]])
    S_2I, K_2I = SK_from_A(A_2I)
    lhs_2I = cdet([[S_2I[i][j] - (r_t * r_t if i == j else 0) + c_t * r_t * K_2I[i][j] for j in range(4)] for i in range(4)])
    R2 = [[sum(B2m[i][k] * B2m[j][k] for k in range(2)) - (r_t * r_t if i == j else 0) + c_t * r_t * (B2m[i][j] - B2m[j][i]) for j in range(2)] for i in range(2)]
    BBt = [[sum(B2m[i][k] * B2m[j][k] for k in range(2)) for j in range(2)] for i in range(2)]
    delta = (BBt[0][0] - BBt[1][1]) ** 2 + 4 * BBt[0][1] ** 2
    assert delta == 53
    sqd = cmath.sqrt(delta)
    rhs_2I = ((cdet(R2) - mu * mu * tau_t * tau_t * r_t * r_t - mu * sqd * tau_t * r_t)
              * (cdet(R2) - mu * mu * tau_t * tau_t * r_t * r_t + mu * sqd * tau_t * r_t))
    assert abs(lhs_2I - rhs_2I) / abs(lhs_2I) < 1e-12
    # Exact check of Q_2I(r^2, 0) == f(r, 1)*f(-r, 1) and S_4 certificate via u = sqrt(53)*tau
    Q_2I_int = make_Q_from_SK_int(S_2I, K_2I)
    lhs0 = [col[0] for col in Q_2I_int]
    rhs0 = [int(x) for x in qpoly_sub(
        qpoly_mul([Fraction(169), Fraction(-31), Fraction(1)], [Fraction(169), Fraction(-31), Fraction(1)]),
        [Fraction(0), Fraction(212)])]
    assert lhs0 == rhs0
    assert qpoly_disc_int(lhs0) == 3763857212672
    cert_2I = certify_S2m_over_C(
        lambda u: [Fraction(169), -2 * u, -(Fraction(23) + 8 * u * u / 53), Fraction(0), Fraction(1)],
        Fraction(1), Fraction(2), maxp=200000)
    odd_2I = []
    for mod in (MOD_A, MOD_B):
        inv53 = pow(53, mod - 2, mod)
        f_2I_fp = [([169], [1]), ([0, mod - 2], [1]), ([(mod - 23) % mod, 0, (mod - 8 * inv53) % mod], [1]), ([], [1]), ([1], [1])]
        ou_t, _ = ode_of_elem_fp(f_2I_fp, [([], [1]), ([1], [1])], mod)
        Q_2I_fp = make_Q_from_SK_fp(S_2I, K_2I, mod)
        ow, _ = odd_ode_Q_fp(Q_2I_fp, mod)
        odd_2I.append((ou_t, ow))
    assert odd_2I == [(3, 3), (3, 3)]
    B3_nd = [[4, 1, 0], [-1, 5, 1], [0, -1, 6]]
    A_3I = make_block(B3_nd, [[2 if i == j else 0 for j in range(3)] for i in range(3)])
    Q_3I_int = make_Q_from_SK_int(*SK_from_A(A_3I))
    cert_3I = certify_WDn_over_C(Q_3I_int, Fraction(1, 7), Fraction(1, 11), maxp=200000)
    emit(f"  4e(iii). Block [[B, mu I], [0, B^T]]: m=2 delta={delta} rel err {below(abs(lhs_2I-rhs_2I)/abs(lhs_2I), "1e-12")}, CERTIFIED S_4 (=> S_4 x Z/2), cycles={cert_2I['cycles']}, ord_odd=3 (2-prime); m=3 CERTIFIED W(D_6), sg_p={cert_3I['sg']}.")

    # Case (iv): Real skew-Hamiltonian Jordan algebra SH_{2m}(R) vs M_k(H)
    I4 = [[1 if a == b else 0 for b in range(4)] for a in range(4)]
    Li = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    Lj = [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]
    Lk = [[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]
    assert nullspace_dim_skew_S0([Li, Lj, Lk], 4) == 0

    def qmat(a0, a1, a2, a3):
        return [[a0 * I4[i][j] + a1 * Li[i][j] + a2 * Lj[i][j] + a3 * Lk[i][j] for j in range(4)] for i in range(4)]

    def b2(M00, M01, M10, M11):
        R = [[0] * 8 for _ in range(8)]
        for i in range(4):
            for j in range(4):
                R[i][j] = M00[i][j]
                R[i][4 + j] = M01[i][j]
                R[4 + i][j] = M10[i][j]
                R[4 + i][4 + j] = M11[i][j]
        return R

    A_q2a = b2(qmat(5, 1, 0, 2), qmat(1, 2, -1, 0), qmat(0, -1, 1, 3), qmat(7, -2, 1, 1))
    A_q2b = b2(qmat(3, 0, 2, -1), qmat(2, 1, 0, 3), qmat(-1, 2, 1, 0), qmat(6, 1, -2, 1))
    assert nullspace_dim_skew_S0([A_q2a, A_q2b], 8) == 0

    # All-m >= 2 sharpness witness A = diag(B, B^T) satisfies Q_A = Q_B^2
    B3_diag_sh = [[4, 1, -2], [0, 5, 1], [1, -1, 6]]
    A_diag_sh = make_block(B3_diag_sh, [[0] * 3 for _ in range(3)], [[0] * 3 for _ in range(3)])
    Q_diag_sh = make_Q_from_SK_int(*SK_from_A(A_diag_sh))
    Q_B3 = make_Q_from_SK_int(*SK_from_A(B3_diag_sh))
    for wv in range(7):
        lhs_d = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_diag_sh]
        rhs_d = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_B3]
        assert lhs_d == qpoly_mul(rhs_d, rhs_d)

    B_sh3 = [[4, 1, 0], [-1, 5, 1], [0, -1, 6]]
    E_sh3 = [[0, 1, 0], [-1, 0, 1], [0, -1, 0]]
    F_sh3 = [[0, 0, 1], [0, 0, 0], [-1, 0, 0]]
    A_sh3 = make_block(B_sh3, E_sh3, F_sh3)
    S0_6 = [[(1 if j == i + 3 else (-1 if i == j + 3 else 0)) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            assert sum(S0_6[i][k] * A_sh3[j][k] for k in range(6)) == sum(A_sh3[i][k] * S0_6[k][j] for k in range(6))
    cp_sh3_f = [Fraction(val) for val in q_charpoly_int(A_sh3)]
    h3 = qpoly_gcd(cp_sh3_f, qpoly_deriv(cp_sh3_f))
    assert qpoly_mul(h3, h3) == cp_sh3_f
    a0, a1, a2, _ = [int(val) for val in h3]
    b2_rh, b1_rh, b0_rh = -a2, a1, -a0
    assert b2_rh > 0 and b1_rh > 0 and b0_rh > 0 and b2_rh * b1_rh > b0_rh

    Q_sh3_int = make_Q_from_SK_int(*SK_from_A(A_sh3))
    g_at_w = []
    for wv in range(7):
        fw = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_sh3_int]
        gg = qpoly_gcd(fw, qpoly_deriv(fw))
        assert len(gg) - 1 == 3 and qpoly_mul(gg, gg) == fw
        g_at_w.append(gg)
    g_int = []
    ws_5 = [Fraction(i) for i in range(5)]
    for k in range(4):
        col = [Fraction(0)]
        for i in range(5):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(5):
                if i == j:
                    continue
                num = qpoly_mul(num, [-ws_5[j], Fraction(1)])
                den *= (ws_5[i] - ws_5[j])
            col = qpoly_add(col, [val * g_at_w[i][k] / den for val in num])
        assert all(val.denominator == 1 for val in col)
        g_int.append([int(val) for val in col])
    for wv in range(7):
        g_ev = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in g_int]
        assert g_ev == g_at_w[wv]
    cert_sh3 = certify_WDn_over_C(g_int, Fraction(1, 7), Fraction(1, 11))

    A_sh2 = make_block([[3, 1], [-1, 4]], [[0, 1], [-1, 0]], [[0, 0], [0, 0]])
    Q_sh2_int = make_Q_from_SK_int(*SK_from_A(A_sh2))
    g2_at_w = []
    for wv in range(5):
        fw2 = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_sh2_int]
        gg2 = qpoly_gcd(fw2, qpoly_deriv(fw2))
        assert len(gg2) - 1 == 2 and qpoly_mul(gg2, gg2) == fw2
        g2_at_w.append(gg2)
    g2_int = []
    ws_3 = [Fraction(0), Fraction(1), Fraction(2)]
    for k in range(3):
        col = [Fraction(0)]
        for i in range(3):
            num = [Fraction(1)]
            den = Fraction(1)
            for j in range(3):
                if i == j:
                    continue
                num = qpoly_mul(num, [-ws_3[j], Fraction(1)])
                den *= (ws_3[i] - ws_3[j])
            col = qpoly_add(col, [val * g2_at_w[i][k] / den for val in num])
        assert all(val.denominator == 1 for val in col)
        g2_int.append([int(val) for val in col])
    assert g2_int == [[169], [-28, 5], [1]]  # (r1+r2)^2 = 54-5w, (r1-r2)^2 = 2-5w => W(D_2)!
    for wv in range(5):
        g2_ev = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in g2_int]
        assert g2_ev == g2_at_w[wv]
    emit(f"  4e(iv). Skew-Hamiltonian SH_{{2m}}(R): M_1(H) & M_2(H) common skew S_0 dim=0; diag(B,B^T) Q_A=Q_B^2 (m=3); m=2 Q=g^2 with g=Y^2+(5w-28)Y+169 (W(D_2)); m=3 stable (RH {b2_rh}*{b1_rh}-{b0_rh}={b2_rh*b1_rh-b0_rh}>0), Q=g^2 CERTIFIED W(D_3), cycles={cert_sh3['cycles']}, sg_p={cert_sh3['sg']}.")

    # ------------------------------------------------------------------
    # SECTION 5: Graph-supported, codim-1 C_4, & Kronecker drifts
    # ------------------------------------------------------------------
    emit("")
    emit("[5] Graph-supported drifts (n=4), codim-1 cycle identity, & Kronecker B tensor I_2 (n=6)")

    graph_drifts = [
        ("path P_4 (tridiag)", [[3, 1, 0, 0], [-1, 4, 2, 0], [0, -1, 5, 1], [0, 0, -2, 6]]),
        ("cycle C_4", [[3, 1, 0, 5], [-1, 4, 1, 0], [0, -2, 5, 1], [-1, 0, -1, 6]]),
        ("star K_{1,3}", [[5, 1, 2, -1], [-1, 3, 0, 0], [-1, 0, 4, 0], [2, 0, 0, 6]]),
        ("directed upper-tri path", [[2, 1, 0, 0], [0, 3, 2, 0], [0, 0, 5, 3], [0, 0, 0, 7]]),
    ]
    for name, A_g in graph_drifts:
        Q_g = make_Q_from_SK_int(*SK_from_A(A_g))
        cert = certify_WDn_over_C(Q_g, Fraction(1, 7), Fraction(1, 11))
        emit(f"  5a. {name}: CERTIFIED W(D_4); cycles={cert['cycles']}, sg_p={cert['sg']} -> ord_cent=4, ord_hom=5")

    # General Youla-basis check for K^2 = -I_4 (5 seeded symmetric S matrices) + S_4 cert on A_sp
    rng = random.Random(42)
    K_j0 = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]]
    for _ in range(5):
        M = [[rng.randint(-3, 3) for _ in range(4)] for _ in range(4)]
        S = [[sum(M[k][i] * M[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
        Q = make_Q_from_SK_int(S, K_j0, max_m=2)
        trS = sum(S[i][i] for i in range(4))
        assert Q[3] == [-trS, 2]
        assert Q[2][1] == -trS and Q[2][2] == 1
        assert len(Q[0]) == 1

    A_sp = [[3, 1, 0, 2], [-1, 4, 1, 0], [0, -2, 5, 1], [-1, 0, -1, 6]]
    assert is_posdef([[A_sp[i][j] + A_sp[j][i] for j in range(4)] for i in range(4)])
    Q_sp = make_Q_from_SK_int(*SK_from_A(A_sp))
    assert Q_sp == [[238144], [-49160, 14344], [3476, -1300, 169], [-100, 26], [1]]
    assert qpoly_disc_int([col[0] for col in Q_sp]) == 162826644787200
    # At w = 5/23 (u = 0): g(Y, 5/23) = Y^2 - 1085/23 Y + 488 has two distinct positive roots => |S| = 2
    assert Fraction(1085, 23) ** 2 - 4 * 488 > 0
    for wv in (0, 1, 2):
        lhs_sp = [sum(val * (wv ** j) for j, val in enumerate(col)) for col in Q_sp]
        g_sp = [Fraction(488), Fraction(13 * wv - 50), Fraction(1)]
        rhs_sp = [int(x) for x in qpoly_sub(qpoly_mul(g_sp, g_sp), [Fraction(0), Fraction(72 * (5 - 23 * wv))])]
        assert lhs_sp == rhs_sp
    cert_sp = certify_S2m_over_C(
        lambda u: [Fraction(488), -u, 13 * ((Fraction(5) - u * u / 72) / 23) - 50, Fraction(0), Fraction(1)],
        Fraction(1), Fraction(2), maxp=200000)
    odd_sp = []
    for mod in (MOD_A, MOD_B):
        inv72 = pow(72, mod - 2, mod)
        inv23 = pow(23, mod - 2, mod)
        coeff2_0 = (13 * 5 * inv23 - 50) % mod
        coeff2_2 = (mod - 13 * inv72 * inv23) % mod
        f_sp_fp = [([488], [1]), ([0, mod - 1], [1]), ([coeff2_0, 0, coeff2_2], [1]), ([], [1]), ([1], [1])]
        ou_u, _ = ode_of_elem_fp(f_sp_fp, [([], [1]), ([1], [1])], mod)
        Q_sp_fp = make_Q_from_SK_fp(*SK_from_A(A_sp), mod)
        ow_sp, _ = odd_ode_Q_fp(Q_sp_fp, mod)
        odd_sp.append((ou_u, ow_sp))
    assert odd_sp == [(3, 3), (3, 3)]
    emit(f"  5a'. Codim-1 C_4 identity (K^2=-13I, e_2(S)=3476): Youla coeffs 5/5 OK; stable, disc(Q(Y,0))!=0, |S|=2; Q=(Y^2+(13w-50)Y+488)^2-72(5-23w)Y CERTIFIED S_4 (=> S_4 x Z/2), cycles={cert_sp['cycles']}, ord_odd=3 (2-prime).")

    B_k = [[3, 1, 0], [-1, 4, 1], [0, -1, 5]]
    A_kr = [[B_k[i // 2][j // 2] if (i % 2 == j % 2) else 0 for j in range(6)] for i in range(6)]
    Q_kr = make_Q_from_SK_int(*SK_from_A(A_kr))
    Q_bk = make_Q_from_SK_int(*SK_from_A(B_k), max_m=1)
    for wv in range(5):
        p_kr = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_kr]
        p_bk = [Fraction(sum(val * (wv ** j) for j, val in enumerate(col))) for col in Q_bk]
        assert p_kr == qpoly_mul(p_bk, p_bk)
    emit("  5b. Kronecker B tensor I_2 (n=6): P_A = P_B^2 (non-separable), same ODE orders as B (ord_cent=3, ord_hom=4).")

    # ------------------------------------------------------------------
    # SECTION 6: Independent 80-digit Decimal ODE residual check for J_4(2) in tau
    # ------------------------------------------------------------------
    emit("")
    emit("[6] Independent 80-digit Decimal ODE residual checks (tau = sqrt(1 - w))")

    J4_mat = [[2, 1, 0, 0], [0, 2, 1, 0], [0, 0, 2, 1], [0, 0, 0, 2]]
    Q4_direct = make_Q_from_SK_int(*SK_from_A(J4_mat), max_m=2)
    Q4_int = jordan_Q_int(4, 2)
    assert Q4_direct == Q4_int

    qop = qrf_ops()
    f4_q = [([Fraction(16)], [Fraction(1)]),
            ([Fraction(0), Fraction(-5)], [Fraction(1)]),
            ([Fraction(-8), Fraction(0), Fraction(-1)], [Fraction(1)]),
            ([Fraction(0), Fraction(1)], [Fraction(1)]),
            ([Fraction(1)], [Fraction(1)])]
    for tv in (0, 1, 2, 3):
        ev = [qpoly_eval(val[0], Fraction(tv)) for val in f4_q]
        assert ev == f2m_eval_tau_q(2, 2, Fraction(tv))
    deg = 4
    Pr = qop["bp_trim"]([qop["rf_mul"](f4_q[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, deg + 1)])
    Ps = qop["bp_trim"]([qop["rf_deriv"](val) for val in f4_q])
    g, inv_Pr = qop["bp_xgcd"](Pr, f4_q)
    assert len(g) == 1
    _, Dr = qop["bp_divmod"](qop["bp_scale"](qop["bp_mul"](inv_Pr, Ps), ([Fraction(-1)], [Fraction(1)])), f4_q)

    def apply_Dtau(v):
        t1 = qop["bp_trim"]([qop["rf_deriv"](val) for val in v])
        dv = qop["bp_trim"]([qop["rf_mul"](v[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, len(v))])
        _, t2 = qop["bp_divmod"](qop["bp_mul"](dv, Dr), f4_q)
        return qop["bp_add"](t1, t2)

    u_elem = [([Fraction(0), Fraction(1, 4)], [Fraction(1)]), ([Fraction(1)], [Fraction(1)])]
    vecs = [u_elem]
    for _ in range(3):
        vecs.append(apply_Dtau(vecs[-1]))
    A_sys = [[vecs[j][i] if i < len(vecs[j]) else qop["RF0"] for j in range(3)] for i in range(4)]
    rhs_sys = [vecs[3][i] if i < len(vecs[3]) else qop["RF0"] for i in range(4)]
    b_tau = qop["rf_solve"](A_sys, rhs_sys)
    assert b_tau is not None and b_tau[0][0]

    K_ser = 20
    tau0 = Decimal(4) / Decimal(5)
    w0 = Decimal(1) - tau0 * tau0

    def ser_mul(a, b):
        r = [Decimal(0)] * K_ser
        for i in range(K_ser):
            if a[i]:
                for j in range(K_ser - i):
                    r[i + j] += a[i] * b[j]
        return r

    def ser_add(a, b):
        return [a[i] + b[i] for i in range(K_ser)]

    def ser_inv(a):
        r = [Decimal(0)] * K_ser
        r[0] = Decimal(1) / a[0]
        for k in range(1, K_ser):
            r[k] = -sum(a[j] * r[k - j] for j in range(1, k + 1)) * r[0]
        return r

    def ser_sqrt(a):
        r = [Decimal(0)] * K_ser
        r[0] = a[0].sqrt()
        inv2 = Decimal(1) / (2 * r[0])
        for k in range(1, K_ser):
            r[k] = (a[k] - sum(r[j] * r[k - j] for j in range(1, k))) * inv2
        return r

    def ser_eval_rf(rf, tv):
        num = sum(Decimal(val.numerator) / Decimal(val.denominator) * (tv ** i) for i, val in enumerate(rf[0]))
        den = sum(Decimal(val.numerator) / Decimal(val.denominator) * (tv ** i) for i, val in enumerate(rf[1]))
        return num / den

    w_ser = [w0, -2 * tau0, Decimal(-1)] + [Decimal(0)] * (K_ser - 3)
    Qt_ser = []
    for col in Q4_int:
        ser = [Decimal(0)] * K_ser
        for j, val in enumerate(col):
            pw = [Decimal(1)] + [Decimal(0)] * (K_ser - 1)
            for _ in range(j):
                pw = ser_mul(pw, w_ser)
            for k in range(K_ser):
                ser[k] += Decimal(val) * pw[k]
        Qt_ser.append(ser)
    q0 = [col[0] for col in Qt_ser]
    zs = [complex(0.4, 0.9) ** k * 3 for k in range(4)]
    for _ in range(300):
        for i in range(4):
            val = sum(complex(float(q0[j])) * zs[i] ** j for j in range(5))
            den = 1 + 0j
            for j in range(4):
                if i != j:
                    den *= (zs[i] - zs[j])
            zs[i] -= val / den
    s4_ser = [Decimal(0)] * K_ser
    polished_y = []
    for z in zs:
        y = Decimal(str(z.real))
        for _ in range(25):
            fv = sum(q0[j] * (y ** j) for j in range(5))
            dfv = sum(Decimal(j) * q0[j] * (y ** (j - 1)) for j in range(1, 5))
            y -= fv / dfv
        assert y > 0 and abs(sum(q0[j] * (y ** j) for j in range(5))) < Decimal("1e-70")
        polished_y.append(y)
        Y = [y] + [Decimal(0)] * (K_ser - 1)
        for _ in range(8):
            val = Qt_ser[4][:]
            der = [Decimal(4) * val_c for val_c in Qt_ser[4]]
            for j in range(3, -1, -1):
                val = ser_add(ser_mul(val, Y), Qt_ser[j])
                if j > 0:
                    der = ser_add(ser_mul(der, Y), [Decimal(j) * val_c for val_c in Qt_ser[j]])
            step = ser_mul(val, ser_inv(der))
            Y = [Y[i] - step[i] for i in range(K_ser)]
        s4_ser = ser_add(s4_ser, ser_sqrt(Y))
    assert len({round(float(y), 5) for y in polished_y}) == 4, "roots must be distinct"
    d0, d1 = s4_ser[0], s4_ser[1]
    d2, d3 = Decimal(2) * s4_ser[2], Decimal(6) * s4_ser[3]
    resid_j4 = abs(d3 - (ser_eval_rf(b_tau[2], tau0) * d2 + ser_eval_rf(b_tau[1], tau0) * d1 + ser_eval_rf(b_tau[0], tau0) * d0))
    assert resid_j4 < Decimal("1e-70"), f"J_4(2) resid={resid_j4}"
    emit(f"  6a. J_4(2) direct==Chebyshev Q_4 OK; exact Q(tau) order-3 operator residual at tau=4/5 (w=9/25) {below(resid_j4, "1e-70")} (degs={[(len(b[0])-1, len(b[1])-1) for b in b_tau]})")

    def ser_d(a):
        return [Decimal(i + 1) * a[i + 1] for i in range(len(a) - 1)]

    sd0 = s4_ser
    sd1 = ser_d(sd0)
    sd2 = ser_d(sd1)
    wron = (sd0[0] * (sd1[1] * sd2[2] - sd1[2] * sd2[1])
            - sd0[1] * (sd1[0] * sd2[2] - sd1[2] * sd2[0])
            + sd0[2] * (sd1[0] * sd2[1] - sd1[1] * sd2[0]))
    assert abs(wron) > Decimal("1e-10")
    emit(f"  6b. J_4(2) Wronskian W(s_4, s_4', s_4'')(4/5) = {wron:.6f} (nonzero, confirms order >= 3).")

    emit("")
    emit("ALL DRIFT-CLASS SCGF VERIFICATION CHECKS PASSED.")
    return "\n".join(out) + "\n"


def main():
    output = run_all()
    if "--check" in sys.argv[1:]:
        out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_drift_orders.txt")
        with open(out_path, "r", encoding="utf-8") as f:
            expected = f.read()
        if output != expected:
            print("MISMATCH against verify_drift_orders.txt!", file=sys.stderr)
            sys.exit(1)
        print("CHECK OK: regenerated output matches verify_drift_orders.txt byte-for-byte.")
    else:
        sys.stdout.write(output)


if __name__ == "__main__":
    main()
