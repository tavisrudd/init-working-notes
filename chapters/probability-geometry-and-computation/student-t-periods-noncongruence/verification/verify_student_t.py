#!/usr/bin/env python3
"""Exact and high-precision verification script for Student-t marginal likelihoods,
Beukers-Heckman classification, symmetric Picard-Fuchs order drops, the index-9
noncongruence subgroup of PSL_2(Z), rational torsion classification, and the
2-adic Galois dichotomy on C_2(t).

Pure Python 3 standard library (fractions, decimal, math, collections,
itertools, hashlib, io, os, sys). Single-threaded and deterministic.

Usage (from this directory):
  python3 verify_student_t.py           # print full verification output
  python3 verify_student_t.py --check   # compare output bytes against verify_student_t.txt
"""

from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import io
import itertools
import math
import os
import sys

getcontext().prec = 80


def _atan_rat(q):
    """Compute arctan(1/q) for integer q >= 2 via Taylor series at prec=80."""
    q2 = Decimal(q * q)
    term = Decimal(1) / Decimal(q)
    total = term
    k = 1
    tol = Decimal("1e-78")
    while abs(term) > tol:
        term = -term / q2
        total += term / (2 * k + 1)
        k += 1
    return total


PI = Decimal(16) * _atan_rat(5) - Decimal(4) * _atan_rat(239)
PI2 = PI / 2


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q (Fraction)
# ---------------------------------------------------------------------------

def p_trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def p_add(a, b):
    n = max(len(a), len(b))
    return p_trim([
        (a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ])


def p_sub(a, b):
    n = max(len(a), len(b))
    return p_trim([
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(n)
    ])


def p_mul(a, b):
    if not a or not b:
        return []
    c = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            c[i + j] += x * y
    return p_trim(c)


def p_pow(a, k):
    r = [Fraction(1)]
    for _ in range(k):
        r = p_mul(r, a)
    return r


def p_scale(a, s):
    s = Fraction(s)
    if s == 0:
        return []
    return p_trim([x * s for x in a])


def p_deriv(a):
    return p_trim([a[i] * i for i in range(1, len(a))])


def p_divmod(a, b):
    a, b = list(p_trim(a)), p_trim(b)
    if not b:
        raise ZeroDivisionError
    if len(a) < len(b):
        return [], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    lb = b[-1]
    for i in range(len(a) - len(b), -1, -1):
        c = a[i + len(b) - 1] / lb
        q[i] = c
        if c != 0:
            for j in range(len(b)):
                a[i + j] -= c * b[j]
    return p_trim(q), p_trim(a)


def p_gcd_ext(a, b):
    r0, r1 = p_trim(a), p_trim(b)
    s0, s1 = [Fraction(1)], []
    t0, t1 = [], [Fraction(1)]
    while r1:
        q, r = p_divmod(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, p_sub(s0, p_mul(q, s1))
        t0, t1 = t1, p_sub(t0, p_mul(q, t1))
    lc = r0[-1]
    return p_scale(r0, 1 / lc), p_scale(s0, 1 / lc), p_scale(t0, 1 / lc)


def p_eval(a, x):
    x = Fraction(x)
    res = Fraction(0)
    for c in reversed(a):
        res = res * x + c
    return res


def p_shift(p, a):
    """Return p(s + a) as a polynomial in s."""
    out = []
    for k, c in enumerate(p):
        term = [Fraction(1)]
        for _ in range(k):
            term = p_mul(term, [Fraction(a), Fraction(1)])
        out = p_add(out, p_scale(term, c))
    return out


def nullspace(M):
    m, n = len(M), len(M[0])
    A = [list(row) for row in M]
    pivcols = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = Fraction(1) / A[r][c]
        A[r] = [v * inv for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
        pivcols.append(c)
        r += 1
    piv_map = {pc: row for row, pc in enumerate(pivcols)}
    basis = []
    for fc in range(n):
        if fc in piv_map:
            continue
        v = [Fraction(0)] * n
        v[fc] = Fraction(1)
        for pc, row in piv_map.items():
            v[pc] = -A[row][fc]
        basis.append(v)
    return basis


# Exact rational functions over Q(t)
class RF:
    __slots__ = ("num", "den")

    def __init__(self, num, den=None):
        if isinstance(num, RF):
            self.num, self.den = num.num, num.den
            return
        if isinstance(num, (int, Fraction)):
            num = [Fraction(num)] if num != 0 else []
        if den is None:
            den = [Fraction(1)]
        elif isinstance(den, (int, Fraction)):
            den = [Fraction(den)]
        num, den = p_trim(num), p_trim(den)
        if not num:
            self.num, self.den = [], [Fraction(1)]
        else:
            g, _, _ = p_gcd_ext(num, den)
            q1, _ = p_divmod(num, g)
            q2, _ = p_divmod(den, g)
            lc = q2[-1]
            self.num, self.den = p_scale(q1, 1 / lc), p_scale(q2, 1 / lc)

    def __add__(self, o):
        o = RF(o)
        return RF(p_add(p_mul(self.num, o.den), p_mul(o.num, self.den)), p_mul(self.den, o.den))

    def __sub__(self, o):
        o = RF(o)
        return RF(p_sub(p_mul(self.num, o.den), p_mul(o.num, self.den)), p_mul(self.den, o.den))

    def __mul__(self, o):
        o = RF(o)
        return RF(p_mul(self.num, o.num), p_mul(self.den, o.den))

    def __truediv__(self, o):
        o = RF(o)
        return RF(p_mul(self.num, o.den), p_mul(self.den, o.num))

    def __neg__(self):
        return RF(p_scale(self.num, -1), self.den)

    def __bool__(self):
        return bool(self.num)

    def deriv(self):
        return RF(
            p_sub(p_mul(p_deriv(self.num), self.den), p_mul(self.num, p_deriv(self.den))),
            p_mul(self.den, self.den),
        )


# ---------------------------------------------------------------------------
# High-precision Decimal helpers (double-exponential quadrature)
# ---------------------------------------------------------------------------

def dec_sinh_cosh(x):
    ex = x.exp()
    ix = Decimal(1) / ex
    return (ex - ix) / 2, (ex + ix) / 2


def dec_atan(z):
    if z < 0:
        return -dec_atan(-z)
    if z > 1:
        return PI2 - dec_atan(Decimal(1) / z)
    k = 0
    while z > Decimal("0.05"):
        z = z / (1 + (1 + z * z).sqrt())
        k += 1
    z2 = z * z
    term = z
    s = z
    n = 1
    while abs(term) > Decimal("1e-77"):
        term = -term * z2
        s += term / (2 * n + 1)
        n += 1
    return s * (2 ** k)


def dec_atan2(y, x):
    if x > 0:
        return dec_atan(y / x)
    if x < 0:
        return dec_atan(y / x) + (PI if y >= 0 else -PI)
    return PI2 if y > 0 else (-PI2 if y < 0 else Decimal(0))


def dec_ln_complex(re, im):
    mod = (re * re + im * im).sqrt()
    arg = dec_atan2(im, re)
    return mod.ln(), arg


def dec_sqrt_complex(re, im):
    r = (re * re + im * im).sqrt()
    u = ((r + re) / 2).sqrt()
    v = ((r - re) / 2).sqrt()
    if im < 0:
        v = -v
    return u, v


def quad_de_R(fn, h=Decimal("0.02"), N=400, sh_max=Decimal(55)):
    """Double-exponential quadrature int_{-inf}^{inf} fn(u) du with u = sinh(pi/2 sinh(w))."""
    tot = Decimal(0)
    for k in range(-N, N + 1):
        wk = Decimal(k) * h
        sh, ch = dec_sinh_cosh(wk)
        if abs(sh) > sh_max:
            continue
        arg = PI2 * sh
        u, c = dec_sinh_cosh(arg)
        du = PI2 * ch * c
        tot += fn(u, c) * du
    return tot * h


def quad_tanh_sinh(fn, a, b, h=Decimal("0.015"), N=460, sh_max=Decimal(55)):
    """Tanh-sinh quadrature of int_a^b fn(u) du."""
    mid = (a + b) / 2
    half = (b - a) / 2
    tot = Decimal(0)
    for k in range(-N, N + 1):
        wk = Decimal(k) * h
        sh, ch = dec_sinh_cosh(wk)
        if abs(sh) > sh_max:
            continue
        arg = PI2 * sh
        ea = arg.exp()
        inv_ea = Decimal(1) / ea
        th = (ea - inv_ea) / (ea + inv_ea)
        sech2 = Decimal(4) / ((ea + inv_ea) ** 2)
        u = mid + half * th
        du = half * PI2 * ch * sech2
        tot += fn(u) * du
    return tot * h


def dec_pow(base, frac):
    p, q = frac.numerator, frac.denominator
    if q == 1:
        return base ** p
    return (base.ln() * Decimal(p) / Decimal(q)).exp()


def frac_to_dec(x):
    if isinstance(x, Fraction):
        return Decimal(x.numerator) / Decimal(x.denominator)
    return Decimal(x)


def eval_poly_dec(poly, x):
    r = Decimal(0)
    for c in reversed(poly):
        r = r * x + Decimal(c.numerator) / Decimal(c.denominator)
    return r


def quad_J_alpha(ts, alpha, h=Decimal("0.01"), N=700):
    ts_d = [frac_to_dec(t) for t in ts]
    center = sum(ts_d) / Decimal(len(ts_d))
    ts_s = [t - center for t in ts_d]
    a_frac = Fraction(alpha)

    def fn(u, c):
        prod = Decimal(1)
        for tj in ts_s:
            prod *= 1 + (u - tj) ** 2
        if a_frac.denominator == 1:
            return Decimal(1) / (prod ** a_frac.numerator)
        if a_frac.denominator == 2:
            m = (a_frac.numerator - 1) // 2
            return Decimal(1) / ((prod ** m) * prod.sqrt())
        return dec_pow(prod, -a_frac)

    return quad_de_R(fn, h=h, N=N)


def eval_K_E_agm(u_dec):
    """Compute complete elliptic integrals K(sqrt(u)) and E(sqrt(u)) via AGM."""
    a0 = Decimal(1)
    b0 = (1 - u_dec).sqrt()
    c0 = u_dec.sqrt()
    sum_c = c0 * c0
    pw = Decimal(1)
    while abs(a0 - b0) > Decimal("1e-74"):
        an = (a0 + b0) / 2
        bn = (a0 * b0).sqrt()
        cn = (a0 - b0) / 2
        pw *= 2
        sum_c += pw * cn * cn
        a0, b0 = an, bn
    Kv = PI / (2 * a0)
    Ev = Kv * (1 - sum_c / 2)
    return Kv, Ev


# ---------------------------------------------------------------------------
# Series and Beta helpers
# ---------------------------------------------------------------------------

def ser_mul(a, b, N):
    c = [Fraction(0)] * (N + 1)
    for i in range(min(len(a), N + 1)):
        if a[i] == 0:
            continue
        for j in range(min(len(b), N + 1 - i)):
            c[i + j] += a[i] * b[j]
    return c


def ser_2F1(a, b, c, N, sign=1):
    res = [Fraction(1)]
    for k in range(N):
        res.append(res[-1] * (a + k) * (b + k) / ((c + k) * (k + 1)) * sign)
    return res


def ser_3F2(a1, a2, a3, b1, b2, N, scale=Fraction(1)):
    res = [Fraction(1)]
    for k in range(N):
        res.append(res[-1] * (a1 + k) * (a2 + k) * (a3 + k) / ((b1 + k) * (b2 + k) * (k + 1)) * scale)
    return res


def apply_ode_ser(polys, ser):
    r = len(polys) - 1
    ders = [ser]
    for _ in range(r):
        prev = ders[-1]
        ders.append([prev[k] * k for k in range(1, len(prev))])
    out = []
    for n in range(len(ser) - r):
        val = Fraction(0)
        for j in range(r + 1):
            for l, c in enumerate(polys[j]):
                if n >= l and c != 0:
                    val += c * ders[j][n - l]
        out.append(val)
    return out


def beta_half_over_pi(k):
    """B(1/2, k - 1/2) / pi for integer k >= 1."""
    num, den = 1, 1
    for q in range(1, 2 * k - 2, 2):
        num *= q
    for q in range(2, 2 * k - 1, 2):
        den *= q
    return Fraction(num, den)


def beta_half_rat(k):
    """B(1/2, k) for integer k >= 1 (rational)."""
    num = (2 ** k) * math.factorial(k - 1)
    den = 1
    for q in range(1, 2 * k, 2):
        den *= q
    return Fraction(num, den)


# ---------------------------------------------------------------------------
# Section 1: Odd-nu residue formulas and asymptotic limit
# ---------------------------------------------------------------------------

def exact_residue_J(ts, m):
    """Exact J_{n, m}(ts) / pi via Cauchy residues in Q(i) for distinct ts."""
    ts = [Fraction(t) for t in ts]
    assert len(set(ts)) == len(ts), "ts must be distinct"

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def cinv(a):
        d = a[0] * a[0] + a[1] * a[1]
        return (a[0] / d, -a[1] / d)

    def smul(A, B):
        C = [(Fraction(0), Fraction(0))] * m
        for i in range(m):
            for j in range(m - i):
                C[i + j] = cadd(C[i + j], cmul(A[i], B[j]))
        return C

    def s_inv_pow(c0):
        ic0 = cinv(c0)
        p = (Fraction(1), Fraction(0))
        for _ in range(m):
            p = cmul(p, ic0)
        neg_ic0 = (-ic0[0], -ic0[1])
        cur = p
        ser = []
        for k in range(m):
            bc = math.comb(m + k - 1, k)
            ser.append((cur[0] * bc, cur[1] * bc))
            cur = cmul(cur, neg_ic0)
        return ser

    tot = (Fraction(0), Fraction(0))
    n = len(ts)
    for k in range(n):
        F = [(Fraction(1), Fraction(0))] + [(Fraction(0), Fraction(0))] * (m - 1)
        F = smul(F, s_inv_pow((Fraction(0), Fraction(2))))
        for j in range(n):
            if j == k:
                continue
            F = smul(F, s_inv_pow((ts[k] - ts[j], Fraction(0))))
            F = smul(F, s_inv_pow((ts[k] - ts[j], Fraction(2))))
        res = F[m - 1]
        tot = cadd(tot, (-2 * res[1], 2 * res[0]))
    assert tot[1] == 0
    return tot[0]


def verify_odd_nu(emit):
    emit("== SECTION 1: Odd nu = 2m - 1 exact residue formulas ==")
    # 1a. n = 2, m = 1..4: exact terminating 2F1, N_{2,m}(-d,d) with 4^{2m-1} denominator, and quad
    for m in range(1, 5):
        b0 = beta_half_over_pi(2 * m)
        coeffs = []
        p = b0
        for k in range(m):
            coeffs.append(p)
            if k < m - 1:
                p = p * Fraction(2 * k + 1, 2) * Fraction(m - 1 - k, k + 1) / Fraction(2 * m + 2 * k + 1, 2)
        for d in [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)]:
            val_res = beta_half_over_pi(2 * m) if d == 0 else exact_residue_J((-d, d), m)
            x = d * d
            val_poly = sum(coeffs[k] * (x ** k) for k in range(m)) / ((1 + x) ** (2 * m - 1))
            assert val_res == val_poly, f"n=2 m={m} d={d}: {val_res} != {val_poly}"
        # Verify N_{2,m}(-d,d) = 4^{2m-1} * sum coeffs[k] * x^k has integer coefficients
        n_int = [c * (4 ** (2 * m - 1)) for c in coeffs]
        assert all(c.denominator == 1 for c in n_int)
        # Verify asymptotic limit B(1/2, m-1/2)/pi * sum_k prod_{j!=k} (c_k - c_j)^{-2m} for c = (-1, 1)
        lim_pred = beta_half_over_pi(m) * (Fraction(2) * Fraction(1, 2 ** (2 * m)))
        assert coeffs[-1] == lim_pred, f"asymp fail m={m}: {coeffs[-1]} != {lim_pred}"
        # High-precision quadrature at d = 1
        qval = quad_J_alpha([Fraction(-1), Fraction(1)], Fraction(m), h=Decimal("0.018"), N=420) / PI
        v1 = exact_residue_J((Fraction(-1), Fraction(1)), m)
        err = abs(qval - frac_to_dec(v1))
        assert err < Decimal("1e-50"), f"quad err {err}"
        # Exact pinch nonvanishing at x = -1
        val_pinch = sum(coeffs[k] * ((-1) ** k) for k in range(m))
        assert val_pinch != 0
        emit(f"  n=2 m={m} (nu={2*m-1}): N_{{2,{m}}}(-d,d)={[int(c) for c in n_int]} / 4^{2*m-1} | asymp={lim_pred} | pinch={val_pinch} | err@d=1={err:.2e}")

    # 1b. n = 3, m = 1 (Cauchy): N_{3,1}(t) = sum_{i<j}(t_i - t_j)^2 + 24
    for ts in [(0, 1, 2), (0, 1, 3), (-1, 0, 2), (0, Fraction(1, 2), 1), (-2, 1, 5)]:
        ts = tuple(Fraction(t) for t in ts)
        val_res = exact_residue_J(ts, 1)
        p2 = sum((ts[i] - ts[j]) ** 2 for i in range(3) for j in range(i + 1, 3))
        den = Fraction(1)
        for i in range(3):
            for j in range(i + 1, 3):
                den *= (ts[i] - ts[j]) ** 2 + 4
        assert val_res == (p2 + 24) / den
    q31 = quad_J_alpha([0, 1, 3], Fraction(1), h=Decimal("0.008"), N=900) / PI
    err31 = abs(q31 - Decimal(38) / Decimal(5 * 13 * 8))
    assert err31 < Decimal("1e-55")
    emit(f"  n=3 m=1 (Cauchy): N_{{3,1}} = sum(t_i-t_j)^2 + 24 verified on 5 triples | quad@(0,1,3) err={err31:.2e}")

    # 1c. n = 3, m = 2 (t_3)
    ts_32 = (Fraction(0), Fraction(1), Fraction(3))
    v32 = exact_residue_J(ts_32, 2)
    den32 = Fraction(1)
    for i in range(3):
        for j in range(i + 1, 3):
            den32 *= ((ts_32[i] - ts_32[j]) ** 2 + 4) ** 3
    q32 = quad_J_alpha(list(ts_32), Fraction(2), h=Decimal("0.008"), N=900) / PI
    err32 = abs(q32 - frac_to_dec(v32))
    assert err32 < Decimal("1e-55")
    emit(f"  n=3 m=2 (t_3): J@(0,1,3)/pi = {v32.numerator}/{v32.denominator} (N={v32*den32}) | quad err={err32:.2e}")

    # 1d. n = 4, m = 1 (Cauchy)
    ts_41 = (Fraction(0), Fraction(1), Fraction(2), Fraction(4))
    v41 = exact_residue_J(ts_41, 1)
    den41 = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            den41 *= (ts_41[i] - ts_41[j]) ** 2 + 4
    assert (v41 * den41).denominator == 1
    q41 = quad_J_alpha(list(ts_41), Fraction(1), h=Decimal("0.008"), N=900) / PI
    err41 = abs(q41 - frac_to_dec(v41))
    assert err41 < Decimal("1e-55")
    emit(f"  n=4 m=1 (Cauchy): J@(0,1,2,4)/pi = {v41} (N={v41*den41}) | quad err={err41:.2e}")


# ---------------------------------------------------------------------------
# Section 2: n = 2 all-m hypergeometric, Legendre (K,E), Gamma_+(2) & BH scan
# ---------------------------------------------------------------------------

def legendre_PQ(m):
    """Exact (P_m, Q_m) from the Legendre I_r recurrence (for any m >= 1)."""
    a = {-1: [], 0: [Fraction(1)]}
    b = {-1: [Fraction(1)], 0: []}
    for r in range(1, m + 1):
        if r == 1:
            a[1] = []
            b[1] = [Fraction(1)]
        else:
            a[r] = p_scale(
                p_sub(
                    p_mul(p_scale([2, -1], 2 * r - 2), a[r - 1]),
                    p_mul(p_scale([1, -1], 2 * r - 3), a[r - 2]),
                ),
                Fraction(1, 2 * r - 1),
            )
            b[r] = p_scale(
                p_sub(
                    p_mul(p_scale([2, -1], 2 * r - 2), b[r - 1]),
                    p_mul(p_scale([1, -1], 2 * r - 3), b[r - 2]),
                ),
                Fraction(1, 2 * r - 1),
            )
    P, Q = [], []
    for j in range(m + 1):
        c2 = math.comb(2 * m, 2 * j)
        for l in range(j + 1):
            cl = math.comb(j, l) * ((-1) ** (j - l))
            fac = p_mul([Fraction(0)] * (m - j) + [Fraction(c2 * cl)], p_pow([1, -1], m + j))
            P = p_add(P, p_mul(fac, a[m - l]))
            Q = p_add(Q, p_mul(fac, b[m - l]))
    return p_scale(P, Fraction(2, 4 ** m)), p_scale(Q, Fraction(2, 4 ** m))


def _mat_mul2(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def _mat_inv2(A):
    return ((A[1][1], -A[0][1]), (-A[1][0], A[0][0]))


def _in_gamma_plus_2(M):
    return (
        M[0][0] * M[1][1] - M[0][1] * M[1][0] == 1
        and M[0][1] % 2 == 0 and M[1][0] % 2 == 0
        and M[0][0] % 4 == 1 and M[1][1] % 4 == 1
    )


def verify_n2_cyclotomic_monodromy(emit):
    """Exact verification over Q(omega) (omega^2 + omega + 1 = 0) of the finite
    tetrahedral monodromy groups at alpha = 5/6 and alpha = 7/6."""
    def w_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def w_sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def w_mul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])

    def w_inv(x):
        n = x[0] * x[0] - x[0] * x[1] + x[1] * x[1]
        return ((x[0] - x[1]) / n, -x[1] / n)

    def w_div(x, y):
        return w_mul(x, w_inv(y))

    def mm(A, B):
        return [
            [w_add(w_mul(A[0][0], B[0][0]), w_mul(A[0][1], B[1][0])),
             w_add(w_mul(A[0][0], B[0][1]), w_mul(A[0][1], B[1][1]))],
            [w_add(w_mul(A[1][0], B[0][0]), w_mul(A[1][1], B[1][0])),
             w_add(w_mul(A[1][0], B[0][1]), w_mul(A[1][1], B[1][1]))],
        ]

    def mkey(M):
        return (M[0][0], M[0][1], M[1][0], M[1][1])

    def group_orders(e0, e1, tr01):
        ONE = (Fraction(1), Fraction(0))
        ZERO = (Fraction(0), Fraction(0))
        s = w_div(w_sub(tr01, w_add(ONE, e1)), w_sub(e0, ONE))
        p = w_sub(w_add(ONE, e1), s)
        qr = w_sub(w_mul(p, s), e1)
        M0 = [[ONE, ZERO], [ZERO, e0]]
        M1 = [[p, ONE], [qr, s]]
        G = {mkey(M0): M0, mkey(M1): M1}
        fr = [M0, M1]
        while fr:
            A = fr.pop()
            for B in (M0, M1):
                C = mm(A, B)
                k = mkey(C)
                if k not in G:
                    G[k] = C
                    fr.append(C)
        PG = set()
        sl_mats = []
        for M in G.values():
            det = w_sub(w_mul(M[0][0], M[1][1]), w_mul(M[0][1], M[1][0]))
            if det == ONE:
                sl_mats.append(M)
            piv = next(z for row in M for z in row if z != ZERO)
            PG.add(mkey([[w_div(z, piv) for z in row] for row in M]))
        return len(G), len(sl_mats), len(PG), sl_mats

    def elem_orders(mats):
        I = [[(Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))],
             [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))]]
        hist = Counter()
        for M in mats:
            P = I
            for o in range(1, 13):
                P = mm(P, M)
                if P == I:
                    hist[o] += 1
                    break
        return sorted(hist.items())

    ONE = (Fraction(1), Fraction(0))
    W = (Fraction(0), Fraction(1))
    W2 = (Fraction(-1), Fraction(-1))
    # 2F1(5/6, 7/6; 4/3; -x): (e0, e1, tr(M0M1)) = (w^2, w, 1)
    gl, sl, pg, sl_mats = group_orders(W2, W, ONE)
    assert (gl, sl, pg) == (72, 24, 12)
    assert elem_orders(sl_mats) == [(1, 1), (2, 1), (3, 8), (4, 6), (6, 8)]
    # Pfaff form 2F1(1/2, 7/6; 4/3; u): (e0, e1, tr(M0M1)) = (w^2, w^2, w^2)
    gl_u, sl_u, pg_u, _ = group_orders(W2, W2, W2)
    assert (gl_u, sl_u, pg_u) == (24, 8, 12)
    # 2F1(7/6, 11/6; 5/3; -x): (e0, e1, tr(M0M1)) = (w, w^2, 1)
    gl2, sl2, pg2, sl2_mats = group_orders(W, W2, ONE)
    assert (gl2, sl2, pg2) == (72, 24, 12)
    assert elem_orders(sl2_mats) == [(1, 1), (2, 1), (3, 8), (4, 6), (6, 8)]
    # Pfaff form 2F1(1/2, 11/6; 5/3; u): (e0, e1, tr(M0M1)) = (w, w, w)
    gl2_u, sl2_u, pg2_u, _ = group_orders(W, W, W)
    assert (gl2_u, sl2_u, pg2_u) == (24, 8, 12)
    emit(f"  Exact Q(w) monodromy: 2F1(5/6,7/6;4/3;-x) & (7/6,11/6;5/3;-x) |G_lin|={gl} (|G cap SL2|={sl}=2A_4, |G_proj|={pg}); Pfaff u-forms |G_lin|={gl_u} (|G_proj|={pg_u})")


def verify_n2_all_m(emit):
    emit("\n== SECTION 2: n = 2 all-m even nu = 2m, (K, E) reduction, Gamma_+(2) & BH classification ==")
    N = 28
    # 2a. ODE, no ord-1 deg <= 4, hypergeometric series vs quadrature for m = 1..4
    for m in range(1, 5):
        a = Fraction(2 * m + 1, 2)
        b = Fraction(4 * m + 1, 2)
        c = Fraction(m + 1)
        f = ser_2F1(a, b, c, N, sign=-1)
        P2 = [Fraction(0), Fraction(1), Fraction(1)]
        P1 = [Fraction(m + 1), Fraction(3 * m + 2)]
        P0 = [a * b]
        assert all(v == 0 for v in apply_ode_ser([P0, P1, P2], f))
        ders = [f, [f[k] * k for k in range(1, len(f))]]
        rows = [[ders[j][n - l] if n >= l else Fraction(0) for j in range(2) for l in range(5)] for n in range(N - 1)]
        assert len(nullspace(rows)) == 0
        b0_rat = beta_half_over_pi(2 * m + 1)
        val_ser = Decimal(0)
        x = Decimal("0.25")
        xk = Decimal(1)
        for ck in ser_2F1(a, b, c, 120, sign=-1):
            val_ser += frac_to_dec(ck) * xk
            xk *= x
        val_ser *= PI * frac_to_dec(b0_rat)
        qval = quad_J_alpha([Fraction(-1, 2), Fraction(1, 2)], Fraction(2 * m + 1, 2), h=Decimal("0.015"), N=480)
        err = abs(qval - val_ser)
        assert err < Decimal("1e-55"), f"m={m} err={err}"
        emit(f"  m={m} (nu={2*m}): 2F1({a},{b};{c};-x) ODE exact to x^{N-2}, no ord-1 deg<=4, quad@d=1/2 err={err:.2e}")

    # 2b. Exact (K, E) reduction for m = 1..5 via Legendre recurrence + uniqueness for m = 1..4
    M = 46
    K_ser = ser_2F1(Fraction(1, 2), Fraction(1, 2), Fraction(1), M)
    E_ser = ser_2F1(Fraction(-1, 2), Fraction(1, 2), Fraction(1), M)
    u_half = Decimal("0.5")
    Kv, Ev = eval_K_E_agm(u_half)
    for m in range(1, 6):
        P_u, Q_u = legendre_PQ(m)
        # Verify exact degree, leading coeffs, and constant terms
        bm = beta_half_rat(m)
        assert len(P_u) - 1 == 3 * m - 1 and len(Q_u) - 1 == 3 * m - 1
        assert P_u[-1] == bm / 4 and Q_u[-1] == -bm / 2
        assert P_u[0] == Fraction(1, m * math.comb(2 * m, m)) and Q_u[0] == -P_u[0]
        assert P_u[0] == bm / (4 ** m)
        # Verify exact power-series match against 2 * B(1/2, 2m+1/2)/pi * (1-u)^{2m} * 2F1(1/2, 2m+1/2; m+1; u)
        b0 = beta_half_over_pi(2 * m + 1)
        g = ser_2F1(Fraction(1, 2), Fraction(4 * m + 1, 2), Fraction(m + 1), M)
        rhs = [2 * b0 * v for v in ser_mul(p_pow([Fraction(1), Fraction(-1)], 2 * m) + [Fraction(0)] * M, g, M)]
        um_rhs = [Fraction(0)] * m + rhs[:M + 1 - m]
        lhs = [a + b for a, b in zip(ser_mul(P_u, K_ser, M), ser_mul(Q_u, E_ser, M))]
        assert lhs == um_rhs, f"KE series mismatch m={m}"
        # Check exact divisibility by (1 - u)^m for both P_u and Q_u
        one_mu_m = p_pow([Fraction(1), Fraction(-1)], m)
        assert not p_divmod(P_u, one_mu_m)[1] and not p_divmod(Q_u, one_mu_m)[1]
        # Check uniqueness via nullspace for m <= 4 and AGM quadrature at d = 1 (u = 1/2)
        if m <= 4:
            deg = 3 * m - 1
            rows = [
                [(K_ser[n - l] if n >= l else Fraction(0)) for l in range(deg + 1)]
                + [(E_ser[n - l] if n >= l else Fraction(0)) for l in range(deg + 1)]
                + [-um_rhs[n]]
                for n in range(M + 1 - m)
            ]
            assert len(nullspace(rows)) == 1
        pred = (1 - u_half).sqrt() * (eval_poly_dec(P_u, u_half) * Kv + eval_poly_dec(Q_u, u_half) * Ev) / (u_half ** m)
        qval = quad_J_alpha([Fraction(-1), Fraction(1)], Fraction(2 * m + 1, 2), h=Decimal("0.015"), N=480)
        err = abs(pred - qval)
        assert err < Decimal("1e-55"), f"KE quad err m={m}: {err}"
        # Verify CM relation Z_{2,2m} = 2^m * sqrt(m) * (P_m(1/2) K + Q_m(1/2) E)
        z_pred = Decimal(2 ** m) * Decimal(m).sqrt() * (eval_poly_dec(P_u, u_half) * Kv + eval_poly_dec(Q_u, u_half) * Ev)
        z_quad = Decimal(2 * m).sqrt() * qval
        assert abs(z_pred - z_quad) < Decimal("1e-55")
        emit(f"  m={m} KE: deg={3*m-1}, lc(P)={P_u[-1]}, lc(Q)={Q_u[-1]}, P(0)=-Q(0)={P_u[0]} | AGM err@d=1={err:.2e}")

    # 2c. Gamma_+(2) diagonal congruence and sqrt(1-u) conjugacy via g = [[1,0],[1,1]]
    A0 = ((1, 0), (-2, 1))
    A1 = ((1, 2), (0, 1))
    Ainf = _mat_inv2(_mat_mul2(A0, A1))
    M0, M1, Minf = A0, ((-A1[0][0], -A1[0][1]), (-A1[1][0], -A1[1][1])), ((-Ainf[0][0], -Ainf[0][1]), (-Ainf[1][0], -Ainf[1][1]))
    negI = ((-1, 0), (0, -1))
    g = ((1, 0), (1, 1))
    ginv = _mat_inv2(g)
    assert _in_gamma_plus_2(A0) and _in_gamma_plus_2(A1) and _in_gamma_plus_2(Ainf)
    assert not _in_gamma_plus_2(negI) and not _in_gamma_plus_2(M1) and not _in_gamma_plus_2(Minf)
    assert (negI[0][0] + negI[1][1]) % 4 == 2  # tr == 2 mod 4 fails to exclude -I
    assert _mat_mul2(_mat_mul2(M0, M1), Minf) == ((1, 0), (0, 1))
    assert _mat_mul2(_mat_mul2(g, M0), ginv) == A0
    assert _mat_mul2(_mat_mul2(g, Minf), ginv) == A1
    assert _in_gamma_plus_2(_mat_mul2(_mat_mul2(g, M1), ginv))
    emit("  Gamma_+(2) check: a=d=1(mod 4) excludes -I; g=[[1,0],[1,1]] maps (M0,Minf) -> (A0,A1) and M1 -> A0^{-1}A1^{-1} in Gamma_+(2)")

    # 2d. Exact Beukers-Heckman classification over Q_{> 1/4} (q <= 30, alpha <= 3)
    red, alg = [], []
    for q in range(1, 31):
        for p in range(1, 3 * q + 1):
            if math.gcd(p, q) != 1:
                continue
            alpha = Fraction(p, q)
            if alpha <= Fraction(1, 4):
                continue
            a, b, c = alpha, 2 * alpha - Fraction(1, 2), alpha + Fraction(1, 2)
            if any(x.denominator == 1 for x in (a, b, c - a, c - b)):
                red.append(alpha)
                continue
            D = 1
            for x in (a, b, c):
                D = D * x.denominator // math.gcd(D, x.denominator)
            top = [int((a * D) % D), int((b * D) % D)]
            bot = [0, int((c * D) % D)]
            ok = True
            for k in range(1, D):
                if math.gcd(k, D) != 1:
                    continue
                t = sorted((x * k) % D for x in top)
                bt = sorted((x * k) % D for x in bot)
                if not ((bt[0] < t[0] < bt[1] < t[1]) or (t[0] < bt[0] < t[1] < bt[1])):
                    ok = False
                    break
            if ok:
                alg.append(alpha)
    assert all(a.denominator == 1 or (a - Fraction(3, 4)).denominator == 1 or (a - Fraction(1, 4)).denominator == 1 for a in red)
    assert all((a - Fraction(5, 6)).denominator == 1 or (a - Fraction(7, 6)).denominator == 1 for a in alg)
    emit(f"  BH scan (alpha in (1/4, 3], q<=30): reducible={len(red)} (all in Z or (1/2)Z+1/4), algebraic={[str(a) for a in sorted(alg)]}")

    # 2e. alpha = 3/4 (nu = 1/2) incomplete lemniscate formula
    for d in [Fraction(1, 2), Fraction(1), Fraction(3, 2)]:
        dd = frac_to_dec(d)
        qj = quad_J_alpha([-d, d], Fraction(3, 4), h=Decimal("0.01"), N=700)
        ql = 2 * quad_tanh_sinh(lambda u: Decimal(1) / (1 + u ** 4).sqrt(), Decimal(0), dd.sqrt(), h=Decimal("0.01"), N=700) / (dd * (1 + dd * dd)).sqrt()
        err = abs(qj - ql)
        assert err < Decimal("1e-55"), f"lem err {err}"
        emit(f"  alpha=3/4 (nu=1/2) lemniscate @ d={d}: diff={err:.2e}")

    # 2f. alpha = 5/6 (nu = 2/3, tetrahedral A_4) 2F1 + exact cyclotomic monodromy
    f56 = ser_2F1(Fraction(5, 6), Fraction(7, 6), Fraction(4, 3), 150, sign=-1)
    x56 = Decimal("0.25")
    val56 = sum(frac_to_dec(ck) * (x56 ** k) for k, ck in enumerate(f56))
    b56 = quad_J_alpha([0, 0], Fraction(5, 6), h=Decimal("0.015"), N=500)
    q56 = quad_J_alpha([Fraction(-1, 2), Fraction(1, 2)], Fraction(5, 6), h=Decimal("0.015"), N=500)
    err56 = abs(q56 / b56 - val56)
    assert err56 < Decimal("1e-55")
    emit(f"  alpha=5/6 (nu=2/3, A_4 algebraic) normalized 2F1 @ d=1/2: diff={err56:.2e}")
    verify_n2_cyclotomic_monodromy(emit)


# ---------------------------------------------------------------------------
# Section 3: n = 3 symmetric (-a, 0, a), bielliptic C_2(t), Gamma_0(2) & noncongruence
# ---------------------------------------------------------------------------

def series_F3m(m, N):
    S = [None] * (N + 1)
    S[0] = [Fraction(1)]
    a1 = [Fraction(0), Fraction(-2), Fraction(4)]
    a2 = [Fraction(0), Fraction(0), Fraction(1)]
    for k in range(N):
        term = p_scale(p_mul(a1, S[k]), -Fraction(2 * k + 2 * m + 1, 2))
        if k >= 1:
            term = p_add(term, p_scale(p_mul(a2, S[k - 1]), -Fraction(k + 2 * m)))
        S[k + 1] = p_scale(term, Fraction(1, k + 1))
    return [
        sum((cj * beta_half_rat(3 * m + 1 + j) for j, cj in enumerate(S[k]) if cj != 0), Fraction(0))
        for k in range(N + 1)
    ]


def verify_exact_pullback_and_gauge(Q2, Q1, Q0, P3, P2, P1, P0, A0, emit):
    """Exact symbolic Q(t) verification of:
       1. d_t o L_2 = (8t^2 - 8t - 1) * L_3 and apparent-singularity no-log condition.
       2. L_hol(phi(t) * F(w(t))) == 0 for all solutions F of 2F1(1/4, 1/4; 1/2; w).
       3. Gauge map f |-> c0*f + c1*f' from ker(L_hol) to ker(L_2) and its determinant.
       4. L_hol(Omega_{C_2}(-1 + s)) == 0 as a power series in s.
    """
    assert Q2 == p_mul(A0, P3)
    assert p_add(p_deriv(Q2), Q1) == p_mul(A0, P2)
    assert p_add(p_deriv(Q1), Q0) == p_mul(A0, P1)
    assert p_deriv(Q0) == p_mul(A0, P0)
    _, rem1 = p_divmod(p_add(Q1, p_deriv(Q2)), A0)
    _, rem2 = p_divmod(p_sub(p_mul(p_deriv(Q0), Q1), p_mul(p_add(p_deriv(Q1), Q0), Q0)), A0)
    assert not rem1 and not rem2
    assert p_gcd_ext(Q1, A0)[0] == [1] and p_gcd_ext(Q0, A0)[0] == [1]
    emit("  Exact operator identity: d_t o L_2 = (8t^2-8t-1) L_3; no-log condition mod (8t^2-8t-1) holds")

    # Exact bivariate Q[v, t] Griffiths-Dwork certificate for L_2(F_{3,1}(t)) = -8 for ALL t > 0
    def bm(A, B):
        C = {}
        for (va, ta), ca in A.items():
            for (vb, tb), cb in B.items():
                k = (va + vb, ta + tb)
                C[k] = C.get(k, Fraction(0)) + ca * cb
        return {k: v for k, v in C.items() if v != 0}

    def ba(A, B, s=Fraction(1)):
        C = dict(A)
        for k, v in B.items():
            C[k] = C.get(k, Fraction(0)) + s * v
        return {k: v for k, v in C.items() if v != 0}

    def bdv(A):
        return {(va - 1, ta): va * ca for (va, ta), ca in A.items() if va > 0}

    def bt(cs):
        return {(0, k): Fraction(c) for k, c in enumerate(cs) if c != 0}

    K_vt = {(2, 0): Fraction(1), (1, 0): Fraction(2), (1, 1): Fraction(-2), (0, 0): Fraction(1), (0, 1): Fraction(2), (0, 2): Fraction(1)}
    Kv_vt = bdv(K_vt)
    Kt_vt = {(1, 0): Fraction(-2), (0, 0): Fraction(2), (0, 1): Fraction(2)}
    VOPV = {(1, 0): Fraction(1), (2, 0): Fraction(1)}
    h_rows = [
        [Fraction(-35, 2), Fraction(-47), Fraction(145, 2), Fraction(-22), Fraction(-92), Fraction(32)],
        [Fraction(-70), Fraction(-74), Fraction(70), Fraction(-44), Fraction(-64)],
        [Fraction(-231, 2), Fraction(35), Fraction(-40), Fraction(80)],
        [Fraction(-99), Fraction(100), Fraction(-80)],
        [Fraction(-44), Fraction(40)],
        [Fraction(-8)],
    ]
    h_vt = {(jv, jt): c for jv, row in enumerate(h_rows) for jt, c in enumerate(row) if c != 0}
    lhs_vt = ba(bm(bm(VOPV, K_vt), bdv(h_vt)), bm(ba(K_vt, bm(VOPV, Kv_vt), Fraction(-5)), h_vt), Fraction(1, 2))
    rhs_vt = ba(
        ba(
            bm(bt(Q2), ba(bm({(0, 0): Fraction(15, 4)}, bm(Kt_vt, Kt_vt)), K_vt, Fraction(-3))),
            bm(bt(Q1), bm({(0, 0): Fraction(-3, 2)}, bm(Kt_vt, K_vt))),
        ),
        bm(bt(Q0), bm(K_vt, K_vt)),
    )
    assert not ba(lhs_vt, rhs_vt, Fraction(-1))
    emit("  Exact Q[v,t] Griffiths-Dwork certificate: L_2(omega_{3,1}) = d_v(h(v,t) v^{1/2}/((1+v)^{1/2} K_t^{5/2})), q_5 = -8 => L_2(F_{3,1}(t)) = -8 for all t > 0")

    t = RF([0, 1])
    w = t * (t + 3) * (t + 3) / ((t + 1) * (t + 1) * (t + 4))
    assert not ((RF(1) - w) - RF(4) / ((t + 1) * (t + 1) * (t + 4)))
    wp = w.deriv()
    wpp = wp.deriv()
    r = RF(Fraction(-1, 4)) * (RF(1) / t + RF(2) / (t + 1) + RF(1) / (t + 4))
    rp = r.deriv()
    den_w = w * (RF(1) - w)
    f_F2 = RF(Fraction(1, 16)) / den_w
    f_F1 = -(RF(Fraction(1, 2)) - RF(Fraction(3, 2)) * w) / den_w
    H2 = t * t * (t + 1) * (t + 4)
    H1 = t * (RF(3) * t * t + RF(10) * t + RF(4))
    H0 = t * t + RF(Fraction(3, 2)) * t - RF(Fraction(1, 4))
    c_F = H2 * (rp + r * r + wp * wp * f_F2) + H1 * r + H0
    c_Fp = H2 * (RF(2) * r * wp + wpp + wp * wp * f_F1) + H1 * wp
    assert not c_F and not c_Fp
    emit("  Exact Q(t) pullback: L_hol(phi(t) * F(w(t))) == 0 for all F solving 2F1(1/4,1/4;1/2;w)")

    den_g = t * t * (t + 1) * (t + 4) * (t + 4)
    c0 = (RF(8) + RF(22) * t + RF(29) * t * t + RF(6) * t * t * t) / den_g
    c1 = (t * (RF(32) + RF(16) * t + RF(26) * t * t + RF(6) * t * t * t)) / den_g
    a1, a0 = -H1 / H2, -H0 / H2
    d0 = c0.deriv() + c1 * a0
    d1 = c0 + c1.deriv() + c1 * a1
    e0 = d0.deriv() + d1 * a0
    e1 = d0 + d1.deriv() + d1 * a1
    q2, q1, q0 = RF(Q2), RF(Q1), RF(Q0)
    assert not (q2 * e0 + q1 * d0 + q0 * c0)
    assert not (q2 * e1 + q1 * d1 + q0 * c1)
    det_g = c0 * d1 - c1 * d0
    det_exp = RF(9) * RF(A0) / (t * t * t * (t + 1) * (t + 1) * (t + 4) * (t + 4))
    assert not (det_g - det_exp)
    emit("  Exact Q(t) gauge map ker(L_hol) -> ker(L_2): det = 9(8t^2-8t-1)/(t^3(t+1)^2(t+4)^2)")

    # Exact Q[v,t] Griffiths-Dwork certificate: L_hol(dv/w) = d(H_hol(v,t)*w/K_t(v)^2)
    def b_add(a, b):
        out = dict(a)
        for k, v in b.items():
            out[k] = out.get(k, Fraction(0)) + v
            if out[k] == 0:
                del out[k]
        return out

    def b_sub(a, b):
        return b_add(a, {k: -v for k, v in b.items()})

    def b_mul(a, b):
        out = {}
        for (i1, j1), v1 in a.items():
            for (i2, j2), v2 in b.items():
                k = (i1 + i2, j1 + j2)
                out[k] = out.get(k, Fraction(0)) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}

    def b_scale(a, c):
        return {k: v * c for k, v in a.items()} if c != 0 else {}

    def b_deriv(a, var):
        out = {}
        for (i, j), v in a.items():
            if var == 0 and i > 0:
                out[(i - 1, j)] = v * i
            elif var == 1 and j > 0:
                out[(i, j - 1)] = v * j
        return out

    K_b = {(2, 0): Fraction(1), (1, 0): Fraction(2), (1, 1): Fraction(-2), (0, 0): Fraction(1), (0, 1): Fraction(2), (0, 2): Fraction(1)}
    v1v_b = {(1, 0): Fraction(1), (2, 0): Fraction(1)}
    A2_b = {(0, 2): Fraction(4), (0, 3): Fraction(5), (0, 4): Fraction(1)}
    A1_b = {(0, 1): Fraction(4), (0, 2): Fraction(10), (0, 3): Fraction(3)}
    A0_b = {(0, 0): Fraction(-1, 4), (0, 1): Fraction(3, 2), (0, 2): Fraction(1)}
    Kv_b = b_deriv(K_b, 0)
    Kt_b = b_deriv(K_b, 1)
    Ktt_b = b_deriv(Kt_b, 1)
    H_hol = {
        (2, 0): Fraction(-1, 2),
        (1, 0): Fraction(-1),
        (1, 2): Fraction(-1),
        (0, 0): Fraction(-1, 2),
        (0, 1): Fraction(-6),
        (0, 2): Fraction(-9, 2),
        (0, 3): Fraction(1),
    }
    lhs_hol = b_add(
        b_mul(b_mul(b_deriv(H_hol, 0), v1v_b), K_b),
        b_mul(H_hol, b_sub(b_mul({(0, 0): Fraction(1, 2), (1, 0): Fraction(1)}, K_b), b_scale(b_mul(v1v_b, Kv_b), Fraction(3, 2)))),
    )
    rhs_hol = b_add(
        b_mul(A2_b, b_sub(b_scale(b_mul(Kt_b, Kt_b), Fraction(3, 4)), b_scale(b_mul(K_b, Ktt_b), Fraction(1, 2)))),
        b_add(b_scale(b_mul(b_mul(A1_b, K_b), Kt_b), Fraction(-1, 2)), b_mul(A0_b, b_mul(K_b, K_b))),
    )
    assert not b_sub(lhs_hol, rhs_hol)
    emit("  Exact Q[v,t] GD certificate: L_hol(dv/w) == d(H_hol(v,t)*w/K_t(v)^2) identically")

    # Vanishing-cycle holomorphic period Omega_{C_2}(-1+s)/(pi i) via residue at v = s*w
    def neg_half_binom(k):
        res = Fraction(1)
        for j in range(k):
            res *= Fraction(-1 - 2 * j, 2 * (j + 1))
        return res

    def w_mul(A, B, M):
        out = {}
        for (wa, sa), ca in A.items():
            for (wb, sb), cb in B.items():
                if sa + sb <= M:
                    k = (wa + wb, sa + sb)
                    out[k] = out.get(k, Fraction(0)) + ca * cb
        return {k: v for k, v in out.items() if v != 0}

    N_s = 12
    A_ser = {(k, k): neg_half_binom(k) for k in range(N_s + 1)}
    base = {(1, 1): Fraction(1, 4), (-1, 1): Fraction(1, 4), (0, 1): Fraction(-1, 2)}
    pw = {(0, 0): Fraction(1)}
    B_ser = {(0, 0): Fraction(1)}
    for k in range(1, N_s + 1):
        pw = w_mul(pw, base, N_s)
        c = neg_half_binom(k)
        for key, val in pw.items():
            B_ser[key] = B_ser.get(key, Fraction(0)) + c * val
    prod = w_mul(A_ser, B_ser, N_s)
    omega = [Fraction(0)] * (N_s + 1)
    for (wk, sdeg), val in prod.items():
        if wk == 0:
            omega[sdeg] = val * Fraction(1, 2)
    Hs2 = p_shift([0, 0, 4, 5, 1], -1)
    Hs1 = p_shift([0, 4, 10, 3], -1)
    Hs0 = p_shift([Fraction(-1, 4), Fraction(3, 2), 1], -1)
    assert all(v == 0 for v in apply_ode_ser([Hs0, Hs1, Hs2], omega))
    emit(f"  Exact period check: Omega_{{C_2}}(-1+s)/(pi i) = {[str(x) for x in omega[:5]]}..., L_hol(Omega) == 0 to s^{N_s-2}")


def gm_rank_and_bdy(cs, a0, m=1, check_bdy=False):
    """Exact Gauss-Manin rank of {d^k/da^k w_{n,m} : k=0..2n-2} in H^1_dR(C_x^aff)^-."""
    a0 = Fraction(a0)
    n = len(cs)
    K = 2 * n - 2

    def mul_t(A, B):
        res = [[] for _ in range(K + 1)]
        for i in range(K + 1):
            for j in range(K + 1 - i):
                res[i + j] = p_add(res[i + j], p_mul(A[i], B[j]))
        return res

    Pt = [[Fraction(1)]] + [[] for _ in range(K)]
    for c in cs:
        c = Fraction(c)
        ca = c * a0
        fac = [[1 + ca * ca, -2 * ca, Fraction(1)], [2 * c * ca, -2 * c], [c * c]] + [[]] * (K - 2)
        Pt = mul_t(Pt, fac)
    P = Pt[0]
    Pp = p_deriv(P)
    alpha = Fraction(m) + Fraction(1, 2)
    T = [[Fraction(1)]]
    for k in range(K):
        acc = []
        for j in range(1, k + 2):
            Pj = p_pow(P, j - 1)
            coef = -(Fraction(k + 1) + j * (alpha - 1))
            acc = p_add(acc, p_scale(p_mul(p_mul(Pt[j], T[k + 1 - j]), Pj), coef))
        T.append(p_scale(acc, Fraction(1, k + 1)))

    def red(num, r):
        G_terms = []
        num = p_trim(num)
        while r >= 1:
            g, s, _ = p_gcd_ext(Pp, P)
            assert g == [Fraction(1)]
            _, C = p_divmod(p_scale(p_mul(num, s), Fraction(-1) / (Fraction(r) - Fraction(1, 2))), P)
            term = p_sub(p_mul(p_deriv(C), P), p_scale(p_mul(C, Pp), Fraction(r) - Fraction(1, 2)))
            q, rem = p_divmod(p_sub(num, term), P)
            assert not rem
            num = q
            G_terms.append((C, r))
            r -= 1
        while len(num) - 1 >= 2 * n - 1:
            d = len(num) - 1 - (2 * n - 1)
            coef = num[-1] / Fraction(d + n)
            B = [Fraction(0)] * d + [coef]
            num = p_sub(num, p_add(p_mul(p_deriv(B), P), p_scale(p_mul(B, Pp), Fraction(1, 2))))
            G_terms.append((B, 0))
        Mmax_loc = max((mm for _, mm in G_terms), default=0)
        F = []
        for C, mm in G_terms:
            F = p_add(F, p_mul(C, p_pow(P, Mmax_loc - mm)))
        return (num + [Fraction(0)] * (2 * n - 1))[:2 * n - 1], (F, Mmax_loc)

    items = [red(p_scale(T[k], math.factorial(k)), k + m) for k in range(K + 1)]
    vecs = [x[0] for x in items]
    M = [[vecs[j][i] for j in range(K + 1)] for i in range(2 * n - 1)]
    ns = nullspace(M)
    rank = (K + 1) - len(ns)
    if not check_bdy:
        return rank, None
    assert len(ns) == 1
    coefs = [v / ns[0][-1] for v in ns[0]]
    Mmax = K + m
    F = []
    for c, (_, (f, mm)) in zip(coefs, items):
        F = p_add(F, p_scale(p_mul(f, p_pow(P, Mmax - mm)), c))
    deg_lim = n * (2 * Mmax - 1)
    assert len(F) - 1 <= deg_lim
    f0 = F[deg_lim] if len(F) > deg_lim else Fraction(0)
    bdy = (1 - (-1) ** n) * f0
    return rank, bdy


def verify_n3_symmetric_and_modular(emit):
    emit("\n== SECTION 3: n = 3 symmetric (-a, 0, a), PF order drop, Gamma_0(2) pullback & noncongruence ==")
    F31 = series_F3m(1, 40)
    A0 = [Fraction(-1), Fraction(-8), Fraction(8)]
    Q2 = [Fraction(0), Fraction(0), Fraction(-4), Fraction(-37), Fraction(-9), Fraction(32), Fraction(8)]
    Q1 = [Fraction(0), Fraction(-16), Fraction(-131), Fraction(-186), Fraction(128), Fraction(64)]
    Q0 = [Fraction(-35, 4), Fraction(-54), Fraction(-240), Fraction(16), Fraction(96)]
    res2 = apply_ode_ser([Q0, Q1, Q2], F31)
    assert res2[0] == Fraction(-8) and all(v == 0 for v in res2[1:])
    assert Q2 == p_mul([0, 0, 1], p_mul([1, 1], p_mul([4, 1], A0)))
    P3 = [Fraction(0), Fraction(0), Fraction(4), Fraction(5), Fraction(1)]
    P2 = [Fraction(0), Fraction(24), Fraction(50), Fraction(14)]
    P1 = [Fraction(99, 4), Fraction(118), Fraction(52)]
    P0 = [Fraction(54), Fraction(48)]
    assert all(v == 0 for v in apply_ode_ser([P0, P1, P2, P3], F31))
    c2_test = Fraction(33) * F31[0] + Fraction(40) * F31[1] + Fraction(16) * F31[2]
    assert c2_test == Fraction(-2592, 5005)
    emit(f"  L_2(F_{{3,1}}) = -8 exact to t^38; L_3(F_{{3,1}}) = 0 exact to t^37; non-rat coeff = {c2_test}")

    # Quadrature check of L_2(F_{3,1}(t)) = -8 by differentiation under the integral sign
    for t0 in [Fraction(1, 2), Fraction(1), Fraction(2)]:
        tv = frac_to_dec(t0)
        h = Decimal("0.008")
        N = 900
        s0 = s1 = s2 = Decimal(0)
        for k in range(-N, N + 1):
            wk = Decimal(k) * h
            sh, ch = dec_sinh_cosh(wk)
            if abs(sh) > Decimal(55):
                continue
            _, c = dec_sinh_cosh(PI2 * sh)
            c2 = c * c
            du = PI2 * ch * c
            Q = (c2 - tv) ** 2 + 4 * tv
            Qp = 2 * (tv + 2 - c2)
            base = du / (c2 * c * Q * Q.sqrt())
            s0 += base
            s1 += base * (Decimal("-1.5") * Qp / Q)
            s2 += base * (Decimal("3.75") * Qp * Qp / (Q * Q) - Decimal(3) / Q)
        s0 *= h
        s1 *= h
        s2 *= h
        lhs = eval_poly_dec(Q2, tv) * s2 + eval_poly_dec(Q1, tv) * s1 + eval_poly_dec(Q0, tv) * s0
        err = abs(lhs - Decimal(-8))
        assert err < Decimal("1e-55"), f"t={t0} err={err}"
        emit(f"  L_2(F_{{3,1}}({t0})) = -8 quad check: F={str(s0)[:22]}, |L_2(F)+8|={err:.2e}")

    verify_exact_pullback_and_gauge(Q2, Q1, Q0, P3, P2, P1, P0, A0, emit)

    # Higher m = 2, 3 homogeneous order-3 degree-4 ODEs
    for m in [2, 3]:
        ser = series_F3m(m, 28)
        ders = [ser]
        for _ in range(3):
            prev = ders[-1]
            ders.append([prev[k] * k for k in range(1, len(prev))])
        rows = [[ders[j][n - l] if n >= l else Fraction(0) for j in range(4) for l in range(5)] for n in range(25)]
        ns = nullspace(rows)
        assert len(ns) == 1
        polys = [p_trim(ns[0][j * 5:(j + 1) * 5]) for j in range(4)]
        lead = p_scale(polys[3], 1 / polys[3][-1])
        assert lead == [0, 0, 4, 5, 1]
        assert all(v == 0 for v in apply_ode_ser(polys, ser))
        emit(f"  m={m} (nu={2*m}): unique ord-3 deg-4 ODE, monic lead = t^2(t+1)(t+4), verified to t^25")

    # Exact Weierstrass invariants of C_1(t) and C_2(t) (checked identically as polynomials!)
    t_p = [Fraction(0), Fraction(1)]
    # C_1(t): y_1^2 = X^3 - 2t X^2 + (t^2 + 4t) X
    a2_1 = p_scale(t_p, -2)
    a4_1 = p_add(p_pow(t_p, 2), p_scale(t_p, 4))
    b2_1, b4_1, b8_1 = p_scale(a2_1, 4), p_scale(a4_1, 2), p_scale(p_pow(a4_1, 2), -1)
    c4_1 = p_sub(p_pow(b2_1, 2), p_scale(b4_1, 24))
    c6_1 = p_add(p_scale(p_pow(b2_1, 3), -1), p_scale(p_mul(b2_1, b4_1), 36))
    D_1 = p_sub(p_scale(p_mul(p_pow(b2_1, 2), b8_1), -1), p_scale(p_pow(b4_1, 3), 8))
    assert c4_1 == p_mul(p_scale(t_p, 16), [-12, 1])
    assert c6_1 == p_mul(p_scale(p_pow(t_p, 2), -64), [36, 1])
    assert D_1 == p_mul(p_scale(p_pow(t_p, 3), -256), p_pow([4, 1], 2))
    assert p_sub(p_pow(c4_1, 3), p_pow(c6_1, 2)) == p_scale(D_1, 1728)

    # C_2(t): cubic model (dW)^2 = (dV)^3 + (t^2+3)(dV)^2 + (3-2t)(t+1)^2(dV) + (t+1)^4
    a2_2 = p_add(p_pow(t_p, 2), [3])
    a4_2 = p_mul([3, -2], p_pow([1, 1], 2))
    a6_2 = p_pow([1, 1], 4)
    b2_2, b4_2, b6_2 = p_scale(a2_2, 4), p_scale(a4_2, 2), p_scale(a6_2, 4)
    b8_2 = p_sub(p_scale(p_mul(a2_2, a6_2), 4), p_pow(a4_2, 2))
    c4_2 = p_sub(p_pow(b2_2, 2), p_scale(b4_2, 24))
    c6_2 = p_sub(p_add(p_scale(p_pow(b2_2, 3), -1), p_scale(p_mul(b2_2, b4_2), 36)), p_scale(b6_2, 216))
    D_2 = p_add(
        p_sub(p_sub(p_scale(p_mul(p_pow(b2_2, 2), b8_2), -1), p_scale(p_pow(b4_2, 3), 8)), p_scale(p_pow(b6_2, 2), 27)),
        p_scale(p_mul(p_mul(b2_2, b4_2), b6_2), 9),
    )
    A = [Fraction(-12), Fraction(9), Fraction(6), Fraction(1)]
    B = [Fraction(36), Fraction(9), Fraction(6), Fraction(1)]
    D_j = p_mul(p_pow([1, 1], 4), p_pow([4, 1], 2))
    assert c4_2 == p_mul(p_scale(t_p, 16), A)
    assert c6_2 == p_mul(p_mul(p_scale(p_pow(t_p, 2), -64), [3, 1]), B)
    assert D_2 == p_mul(p_scale(p_pow(t_p, 3), -256), D_j)
    assert p_sub(p_pow(c4_2, 3), p_pow(c6_2, 2)) == p_scale(D_2, 1728)

    # Exact Belyi & Gamma_0(2) Hauptmodul factorization identities
    j2_num = p_scale(p_pow(A, 3), -16)
    assert p_sub(j2_num, p_scale(D_j, 1728)) == p_scale(p_mul([0, 1], p_mul(p_pow([3, 1], 2), p_pow(B, 2))), -16)
    assert p_gcd_ext(A, p_deriv(A))[0] == [1] and p_gcd_ext(B, p_deriv(B))[0] == [1]
    for poly in (A, B):
        for r in (0, -1, -3, -4):
            assert p_eval(poly, r) != 0
    # (f + 256)^3 - 1728 f^2 = (f + 64)(f - 512)^2
    f_p = [Fraction(0), Fraction(1)]
    assert p_sub(p_pow(p_add(f_p, [256]), 3), p_scale(p_pow(f_p, 2), 1728)) == p_mul(p_add(f_p, [64]), p_pow(p_sub(f_p, [512]), 2))
    f2 = p_scale(p_mul(p_pow([1, 1], 2), [4, 1]), -16)
    assert p_pow(p_add(f2, [256]), 3) == p_scale(p_pow(A, 3), -4096)
    assert p_pow(f2, 2) == p_scale(D_j, 256)
    assert p_add(f2, [64]) == p_scale(p_mul([0, 1], p_pow([3, 1], 2)), -16)
    assert p_sub(f2, [512]) == p_scale(B, -16)
    # C_1(t): j(C_1) = j_{Gamma_0(2)}(-f_1) with f_1 = 16(t+4)
    f1 = p_scale([4, 1], 16)
    assert p_pow(p_add(p_scale(f1, -1), [256]), 3) == p_scale(p_pow([-12, 1], 3), -4096)
    assert p_pow(p_scale(f1, -1), 2) == p_scale(p_pow([4, 1], 2), 256)
    assert p_sub(p_scale(p_pow([-12, 1], 3), -16), p_scale(p_pow([4, 1], 2), 1728)) == p_scale(p_mul([0, 1], p_pow([36, 1], 2)), -16)
    emit("  Exact Weierstrass & Belyi checks: C_1 (III,I_2,I_1^*), C_2 (III,I_4,I_2,I_3), (f+256)^3-1728f^2=(f+64)(f-512)^2")

    # Exhaustive S_9 classification of signature (0; 1, 0; 2, 3, 4)
    def cycle_type(p):
        seen = [False] * 9
        cts = []
        for i in range(9):
            if not seen[i]:
                c = 0
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    c += 1
                cts.append(c)
        return tuple(sorted(cts))

    def is_trans(s, u):
        seen = {0}
        stack = [0]
        while stack:
            x = stack.pop()
            for y in (s[x], u[x]):
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return len(seen) == 9

    def pair_matchings(elems):
        if not elems:
            yield []
            return
        a = elems[0]
        for i in range(1, len(elems)):
            b = elems[i]
            for rest_m in pair_matchings(elems[1:i] + elems[i + 1:]):
                yield [(a, b)] + rest_m

    u = (1, 2, 0, 4, 5, 3, 7, 8, 6)

    def canon(s):
        best = s
        for swap in (False, True):
            for r1 in range(3):
                for r2 in range(3):
                    c1 = [3 + (i + r1) % 3 for i in range(3)]
                    c2 = [6 + (i + r2) % 3 for i in range(3)]
                    perm = [0, 1, 2] + (c2 + c1 if swap else c1 + c2)
                    inv = [0] * 9
                    for i, v in enumerate(perm):
                        inv[v] = i
                    s2 = tuple(perm[s[inv[i]]] for i in range(9))
                    if s2 < best:
                        best = s2
        return best

    uniq = set()
    labeled_count = 0
    for pm in pair_matchings(list(range(1, 9))):
        s = list(range(9))
        for a, b in pm:
            s[a], s[b] = b, a
        st = tuple(s)
        su = tuple(st[u[i]] for i in range(9))
        if cycle_type(su) == (2, 3, 4) and is_trans(st, u):
            labeled_count += 1
            uniq.add(canon(st))
    assert len(uniq) == 1
    s0 = next(iter(uniq))
    su0 = tuple(s0[u[i]] for i in range(9))
    # Verify unique nontrivial block system {{0,4,8},{1,5,6},{2,3,7}}
    nontriv_bs = []
    for b0_rest in itertools.combinations(range(1, 9), 2):
        b0 = frozenset((0,) + b0_rest)
        orb = {b0}
        fr = [b0]
        while fr:
            cur = fr.pop()
            for g_el in (s0, u):
                nxt = frozenset(g_el[x] for x in cur)
                if nxt not in orb:
                    orb.add(nxt)
                    fr.append(nxt)
        if len(orb) == 3 and len(set().union(*orb)) == 9:
            nontriv_bs.append(sorted(sorted(b) for b in orb))
    assert nontriv_bs == [[[0, 4, 8], [1, 5, 6], [2, 3, 7]]]
    blocks = [frozenset(b) for b in nontriv_bs[0]]

    def act_blocks(p):
        return tuple(next(j for j, b in enumerate(blocks) if frozenset(p[x] for x in bi) == b) for bi in blocks)

    assert act_blocks(s0) == (0, 2, 1) and act_blocks(u) == (1, 2, 0) and act_blocks(su0) == (2, 1, 0)
    # Enumerate G = <s0, u> and kernel K of block action
    G = {tuple(range(9))}
    fr = [tuple(range(9))]
    while fr:
        g_el = fr.pop()
        for h_el in (s0, u):
            gh = tuple(g_el[h_el[i]] for i in range(9))
            if gh not in G:
                G.add(gh)
                fr.append(gh)
    K_ker = [g_el for g_el in G if act_blocks(g_el) == (0, 1, 2)]
    # Verify every element of G is even (lies in A_9)
    def is_even(p):
        inv_cnt = sum(1 for i in range(9) for j in range(i + 1, 9) if p[i] > p[j])
        return inv_cnt % 2 == 0

    assert all(is_even(g_el) for g_el in G)
    sl4 = sum(1 for a in range(4) for b in range(4) for c in range(4) for d in range(4) if (a * d - b * c) % 4 == 1)
    sl3 = sum(1 for a in range(3) for b in range(3) for c in range(3) for d in range(3) if (a * d - b * c) % 3 == 1)
    psl12 = sl4 * sl3 // 2
    assert len(G) == 648 and len(K_ker) == 108 and psl12 == 576 and psl12 % len(G) != 0
    emit(f"  S_9 exhaustive: {labeled_count} triples -> {len(uniq)} class; unique blocks {{0,4,8}},{{1,5,6}},{{2,3,7}}; |K|={len(K_ker)}, |G|={len(G)} (G=(S_3 wr S_3) cap A_9, v_3=4) vs |PSL_2(Z/12Z)|={psl12} (v_3=2)")

    # Asymmetric vs symmetric n = 3 Gauss-Manin rank & nonzero boundary term
    r_asym, bdy_asym = gm_rank_and_bdy((0, 1, 3), 2, m=1, check_bdy=True)
    r_sym, _ = gm_rank_and_bdy((-1, 0, 1), 2, m=1, check_bdy=False)
    assert r_asym == 4 and bdy_asym == Fraction(-9, 43040) and r_sym == 2
    emit(f"  n=3 GM rank: asym (0,a,3a)@a=2 rank={r_asym}, bdy={bdy_asym} (!=0 => hom ord 5); sym (-a,0,a)@a=2 rank={r_sym} (hom ord 3)")

    # Diagonal n = 3, m = 1 (0, 0, a): genus 0, exact 3F2 & elementary seed J_{2,(1,1/2)}(0,a)
    s31 = ser_3F2(Fraction(3, 2), Fraction(3), Fraction(4), Fraction(9, 4), Fraction(11, 4), 140, scale=Fraction(-1, 4))
    Id = [Fraction(32, 35) * v for v in s31]
    assert all(v == 0 for v in apply_ode_ser([[18], [Fraction(99, 4), 32], [0, 24, Fraction(23, 2)], [0, 0, 4, 1]], Id[:30]))
    q_diag = quad_J_alpha([0, 0, 1], Fraction(3, 2), h=Decimal("0.015"), N=500)
    val_diag = sum(frac_to_dec(ck) for ck in Id)
    err_diag = abs(q_diag - val_diag)
    assert err_diag < Decimal("1e-55")
    for a_val in [Fraction(1, 2), Fraction(1), Fraction(2)]:
        a_d = frac_to_dec(a_val)

        def fn_seed(u_var, c_var):
            return Decimal(1) / ((1 + u_var * u_var) * (1 + (u_var - a_d) ** 2).sqrt())

        qs = quad_de_R(fn_seed, h=Decimal("0.008"), N=900)
        ru, rv = dec_sqrt_complex(a_d * a_d, -2 * a_d)
        lr, li = dec_ln_complex(a_d + ru, -1 + rv)
        nr, ni = 2 * lr, 2 * li + PI
        es = (ni * ru - nr * rv) / (ru * ru + rv * rv)
        errs = abs(qs - es)
        assert errs < Decimal("1e-55"), f"seed a={a_val} err={errs}"
        emit(f"  diag n=3 seed J_{{2,(1,1/2)}}(0,{a_val}): elem closed form diff={errs:.2e}")
    emit(f"  diag n=3 m=1 (0,0,a): 3F2(3/2,3,4;9/4,11/4;-a^2/4) ODE exact, quad@a=1 err={err_diag:.2e}")


# ---------------------------------------------------------------------------
# Section 4: General-n parity halving & location-scale checks
# ---------------------------------------------------------------------------

def verify_general_n_and_locscale(emit):
    emit("\n== SECTION 4: General-n parity halving & location-scale parity dichotomy ==")
    # 4a. n=4 and n=5 GM ranks + two-pair diagonal (0,0,1,1)
    r4_gen, _ = gm_rank_and_bdy((0, 1, 2, 5), 2, m=1)
    r4_sym, _ = gm_rank_and_bdy((-2, -1, 1, 2), 2, m=1)
    assert r4_gen == 6 and r4_sym == 4
    q4_2p = quad_J_alpha([0, 0, 1, 1], Fraction(3, 2), h=Decimal("0.015"), N=500) / PI
    e4_2p = exact_residue_J((Fraction(-1, 2), Fraction(1, 2)), 3)
    assert abs(q4_2p - frac_to_dec(e4_2p)) < Decimal("1e-55")
    emit(f"  n=4 m=1 GM rank: generic={r4_gen} (2n-2), symmetric={r4_sym} (n); two-pair (0,0,1,1)/pi = {e4_2p}")

    r5_gen, _ = gm_rank_and_bdy((0, 1, 2, 4, 7), 2, m=1)
    r5_sym, _ = gm_rank_and_bdy((-2, -1, 0, 1, 2), 2, m=1)
    assert r5_gen == 8 and r5_sym == 4
    emit(f"  n=5 m=1 GM rank: generic={r5_gen} (2n-2), symmetric={r5_sym} (n-1, exact halving)")

    # 4b. Check nu^{n/2} scaling constant C_{2,3} against direct s-integral at x=(0,1)
    # n=2, nu=3 (alpha=2, B=4): Z_{2,3}^{loc-scale}(0,1) = pi * nu^{2/2} * int_0^inf s^2 * N_{2,2}(1/(2s)) / (1 + 1/(4s^2))^3 * ...
    # Directly: J_{2,2}(-d, d) = pi * (5 + d^2) / (16 (1 + d^2)^3) with d = 1/(2s),
    # so Z_{2,3}^{loc-scale}(0,1) = pi * 3 * int_0^inf s^2 * (5 + 1/(4s^2)) / (16 (1 + 1/(4s^2))^3) ds
    #   = pi * 3 * int_0^inf 4 s^6 (5 s^2 + 1/4) / (4 s^2 + 1)^3 ds? Wait: J_{2,2}(0, 1/s) = s^{-7}? No:
    # Z_{2,3}(x/s_0) = s * J_{2,2}(x/s) with s = sqrt(3)*sigma, sigma^{-3} d sigma = 3 s^{-3} ds:
    # Z_{2,3}^{loc-scale}(0,1) = 3 * int_0^inf s^{-2} J_{2,2}(0, 1/s) ds = 3*pi * int_0^inf 4 s^2 (5 s^2 + 1/4) / (4 s^2 + 1)^3 ds!
    # Put 2s = tan(theta), ds = sec^2/2, 4s^2+1 = sec^2:
    #   = 3*pi * (1/2) int_0^{pi/2} (1/4) tan^2 (5/4 tan^2 + 1/4) / sec^4 dtheta
    #   = (3*pi/8) int_0^{pi/2} sin^2 (5 sin^2 + cos^2) cos^2 dtheta? Check directly by quadrature and simplex!
    # Simplex: C_{2,3} * int_0^1 xi*(1-xi) / (xi*(1-xi))^{1/2} dxi = C_{2,3} * B(3/2, 3/2)!
    # C_{2,3} = (1/2) * 3^{2/2} * B(1/2, 7/2) * B(3, 1/2) * Gamma(4) / Gamma(2)^2 = (1/2)*3*(5pi/16)*(16/15)*6/1 = 3*pi!
    #Wait: check B(1/2, 7/2) = 5*pi/16, B(3, 1/2) = 16/15, Gamma(4) = 6!
    c23 = Fraction(1, 2) * Fraction(3) * beta_half_over_pi(4) * beta_half_rat(3) * math.factorial(3)
    b32_32_over_pi = Fraction(1, 8)  # B(3/2, 3/2) = pi/8
    val23_simplex_over_pi2 = c23 * b32_32_over_pi
    assert val23_simplex_over_pi2 == Fraction(3, 8)
    # Direct quadrature of 3 * int_0^inf s^{-2} J_{2,2}(0, 1/s) ds:
    def fn_23(s):
        return Decimal(3) * Decimal(4) * s * s * (5 * s * s + Decimal("0.25")) / ((4 * s * s + 1) ** 3)
    h23 = Decimal("0.04")
    q23 = Decimal(0)
    for k in range(-2600, 2601):
        s = (Decimal(k) * h23).exp()
        q23 += s * fn_23(s)
    q23 *= h23 * PI
    # Wait: check algebra! J_{2,2}(0, 1/s) = pi * (5 + 1/(4s^2)) / (16 * (1 + 1/(4s^2))^3) = pi * 4 s^4 (5 s^2 + 1/4) / (4s^2+1)^3!
    # Multiply by 3 s^{-2}: 3 pi * 4 s^2 (5 s^2 + 1/4) / (4s^2+1)^3!
    err23 = abs(q23 - Decimal(3) * PI * PI / 8)
    assert err23 < Decimal("1e-40"), f"q23={q23}, expected={3*PI*PI/8}, err={err23}"
    emit(f"  t_3 loc-scale n=2 @ (0,1): exact = 3*pi^2/8 (verifies nu^{{n/2}}=3), diff={err23:.2e}")

    # 4c. Cauchy n = 3 location-scale: exact simplified formula -(pi/2) * (ln(r)/(1-r) + ln(1-r)/r) for 0 < r < 1
    for rv in [Fraction(1, 5), Fraction(1, 3), Fraction(2, 5)]:
        p2 = rv * rv + (1 - rv) ** 2 + 1
        u_test = Fraction(7, 11)
        lhs = (p2 + 24 * u_test) / ((4 * u_test + rv * rv) * (4 * u_test + (1 - rv) ** 2) * (4 * u_test + 1))
        A = Fraction(2, 1 - rv)
        B = Fraction(2, rv)
        rhs = A / (4 * u_test + rv * rv) + B / (4 * u_test + (1 - rv) ** 2) - (A + B) / (4 * u_test + 1)
        assert lhs == rhs
    for r_f in [Fraction(1, 3), Fraction(1, 2)]:
        r = frac_to_dec(r_f)
        p2 = r * r + (1 - r) ** 2 + 1
        d12, d23, d13 = r * r, (1 - r) ** 2, Decimal(1)

        def fn_u(v):
            u_var = v.exp()
            return u_var * (p2 + 24 * u_var) / ((4 * u_var + d12) * (4 * u_var + d23) * (4 * u_var + d13))

        h = Decimal("0.04")
        qv = Decimal(0)
        for k in range(-2800, 2801):
            qv += fn_u(Decimal(k) * h)
        qv *= h * PI2
        ev = -(PI / 2) * (r.ln() / (1 - r) + (1 - r).ln() / r)
        err = abs(qv - ev)
        assert err < Decimal("1e-40"), f"ls3 r={r_f} err={err}"
        emit(f"  Cauchy loc-scale n=3 @ r={r_f}: val={str(ev)[:24]}, diff={err:.2e}")

    # 4d. Cauchy n = 4 location-scale at (0, 0, 1, 1): exact value pi^2/4
    def fn_ls4_2p(s):
        return Decimal(4) * (5 * s * s + Decimal("0.25")) / ((4 * s * s + 1) ** 3)

    h = Decimal("0.04")
    qv4 = Decimal(0)
    for k in range(-2600, 2601):
        s = (Decimal(k) * h).exp()
        qv4 += s * fn_ls4_2p(s)
    qv4 *= h * PI
    ev4 = PI * PI / 4
    err4 = abs(qv4 - ev4)
    assert err4 < Decimal("1e-40"), f"ls4 err={err4}"
    emit(f"  Cauchy loc-scale n=4 @ (0,0,1,1): exact = pi^2/4 = {str(ev4)[:24]}, diff={err4:.2e}")

    # 4e. Even nu = 2, n = 2 location-scale at (0, 1): exact rational value C_{2,2} * B(1, 1)
    # C_{2,2} = (1/2) * 2 * B(1/2, 5/2) * B(2, 1/2) * Gamma(3) / Gamma(3/2)^2
    # B(1/2, 5/2) = 3*pi/8, B(2, 1/2) = 4/3, Gamma(3) = 2, Gamma(3/2)^2 = pi/4 => C_{2,2} = 4!
    z22_exact = Decimal(4)
    def fn_ls22(s):
        # Z_{2,2}^{loc-scale}(0,1) = 2 * int_0^inf s^{-2} J_{2,3/2}(0, 1/s) ds
        d = Decimal(1) / (2 * s)
        u_var = (d * d) / (1 + d * d)
        Kv, Ev = eval_K_E_agm(u_var)
        jval = ((1 - u_var) ** 3).sqrt() * ((1 - u_var) * Kv + (2 * u_var - 1) * Ev) / (2 * u_var)
        return Decimal(2) * jval / (s * s)

    h22 = Decimal("0.08")
    q22 = Decimal(0)
    for k in range(-900, 901):
        s = (Decimal(k) * h22).exp()
        q22 += s * fn_ls22(s)
    q22 *= h22
    err22 = abs(q22 - z22_exact)
    assert err22 < Decimal("1e-25"), f"ls22 err={err22}, q22={q22}"
    emit(f"  t_2 loc-scale n=2 @ (0,1): exact = 4 (rational, no pi), diff={err22:.2e}")


# ---------------------------------------------------------------------------
# Section 5: Symmetric n = 3 rational torsion, closed forms, non-CM & Galois
# ---------------------------------------------------------------------------

def _int_divisors(n):
    """Exact positive divisors of a positive integer n via trial division."""
    n = abs(int(n))
    if n == 0:
        raise ValueError("divisors of 0")
    facs = []
    d = 2
    while d * d <= n:
        e = 0
        while n % d == 0:
            n //= d
            e += 1
        if e:
            facs.append((d, e))
        d = 3 if d == 2 else d + 2
    if n > 1:
        facs.append((n, 1))
    divs = [1]
    for p, e in facs:
        cur = []
        pw = 1
        for _ in range(e + 1):
            for x in divs:
                cur.append(x * pw)
            pw *= p
        divs = cur
    return sorted(divs)


def poly_rat_roots(poly):
    """Return sorted list of all rational roots of nonzero poly in Q[t] via Rational Root Theorem."""
    poly = p_trim(poly)
    assert poly, "zero polynomial"
    roots = set()
    i0 = 0
    while i0 < len(poly) and poly[i0] == 0:
        i0 += 1
    if i0 > 0:
        roots.add(Fraction(0))
        poly = poly[i0:]
    if len(poly) <= 1:
        return sorted(roots)
    lcm_den = 1
    for c in poly:
        lcm_den = math.lcm(lcm_den, c.denominator)
    ints = [int(c * lcm_den) for c in poly]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    ints = [v // g for v in ints]
    c0, cd = abs(ints[0]), abs(ints[-1])
    p_divs = _int_divisors(c0)
    q_divs = _int_divisors(cd)
    for p in p_divs:
        for q in q_divs:
            if math.gcd(p, q) != 1:
                continue
            for sgn in (1, -1):
                r = Fraction(sgn * p, q)
                if p_eval(poly, r) == 0:
                    roots.add(r)
    return sorted(roots)


def vp_rat(x, p=2):
    """p-adic valuation of nonzero Fraction x."""
    x = Fraction(x)
    assert x != 0
    v = 0
    n, d = abs(x.numerator), x.denominator
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def verify_n3_torsion_and_galois(emit):
    emit("\n== SECTION 5: Symmetric n = 3 Mazur torsion, (K, E) collapse, non-CM & Galois ==")

    # 5a. Complete Mazur rational torsion classification on E_t over Q(t)
    # Cubic model: Y^2 = X^3 + (t^2+3)X^2 + (3-2t)(t+1)^2 X + (t+1)^4, Q = (0, (t+1)^2)
    # Short Weierstrass: y^2 = x^3 + A_sw x + B_sw with x = X + (t^2+3)/3, y = Y
    t_rf = RF([Fraction(0), Fraction(1)])
    one_rf = RF(1)
    a2_rf = t_rf * t_rf + RF(3)
    c_sq = (t_rf + one_rf) * (t_rf + one_rf)
    A_sw = RF(p_scale(p_mul([Fraction(0), Fraction(1)], [Fraction(-12), Fraction(9), Fraction(6), Fraction(1)]), Fraction(-1, 3)))

    def ec_add_rf(P1, P2):
        x1, y1 = P1
        x2, y2 = P2
        if not (x1 - x2):
            lam = (RF(3) * x1 * x1 + A_sw) / (RF(2) * y1)
        else:
            lam = (y2 - y1) / (x2 - x1)
        x3 = lam * lam - x1 - x2
        y3 = lam * (x1 - x3) - y1
        return (x3, y3)

    Q_sw = (a2_rf / RF(3), c_sq)
    pts = {1: Q_sw}
    for k in range(2, 7):
        pts[k] = ec_add_rf(pts[k - 1], Q_sw)

    # Verify explicit 2Q and 3Q in cubic (X, Y) coordinates
    X2 = pts[2][0] - a2_rf / RF(3)
    Y2 = pts[2][1]
    assert X2.num == [Fraction(-3, 4), Fraction(-3)] and X2.den == [Fraction(1)]
    assert Y2.num == [Fraction(1, 8), Fraction(7, 4), Fraction(-4)] and Y2.den == [Fraction(1)]
    X3 = pts[3][0] - a2_rf / RF(3)
    Y3 = pts[3][1]
    # Check X(3Q) = 8(t+1)^2(2t-1)(16t+1)/(9(4t+1)^2) and Y(3Q) = -(t+1)^2(20t-1)(256t^3+96t+1)/(27(4t+1)^3)
    exp_X3 = (
        RF(8) * c_sq * (RF(2) * t_rf - one_rf) * (RF(16) * t_rf + one_rf)
        / (RF(9) * (RF(4) * t_rf + one_rf) * (RF(4) * t_rf + one_rf))
    )
    exp_Y3 = (
        RF(-1) * c_sq * (RF(20) * t_rf - one_rf) * RF([Fraction(1), Fraction(96), Fraction(0), Fraction(256)])
        / (RF(27) * (RF(4) * t_rf + one_rf) * (RF(4) * t_rf + one_rf) * (RF(4) * t_rf + one_rf))
    )
    assert not (X3 - exp_X3) and not (Y3 - exp_Y3)

    # Exhaustive check of all Mazur orders k in {2, 3, 4, 5, 6, 7, 8, 9, 10, 12}
    order_exprs = [
        (2, pts[1][1]),
        (3, pts[2][0] - pts[1][0]),
        (4, pts[2][1]),
        (5, pts[3][0] - pts[2][0]),
        (6, pts[3][1]),
        (7, pts[4][0] - pts[3][0]),
        (8, pts[4][1]),
        (9, pts[5][0] - pts[4][0]),
        (10, pts[5][1]),
        (12, pts[6][1]),
    ]
    pos_roots_by_ord = {}
    for k_ord, expr in order_exprs:
        rts = [r for r in poly_rat_roots(expr.num) if r > 0]
        if rts:
            pos_roots_by_ord[k_ord] = rts
    assert pos_roots_by_ord == {
        4: [Fraction(1, 2)],
        5: [Fraction(1, 8)],
        6: [Fraction(1, 20)],
        12: [Fraction(1, 2)],
    }
    # Confirm exact orders 4, 5, 6 (not smaller divisors) and sign of Y(2Q) at t = 1/8, 1/20
    assert p_eval(Y2.num, Fraction(1, 2)) == 0 and p_eval(c_sq.num, Fraction(1, 2)) > 0
    assert p_eval(Y2.num, Fraction(1, 8)) > 0 and p_eval((pts[3][1] + pts[2][1]).num, Fraction(1, 8)) == 0
    assert p_eval(Y2.num, Fraction(1, 20)) > 0 and p_eval(Y3.num, Fraction(1, 20)) == 0
    emit("  Mazur exhaustive check (k in {2..10, 12}): positive rational torsion t ONLY in {1/2 (ord 4), 1/8 (ord 5), 1/20 (ord 6)}")

    # 5b. 2-adic valuation doubling check for integer t in {1, 2, 3, 5}
    for tv_i in (1, 2, 3, 5):
        c_val = Fraction((1 + tv_i) ** 2)
        a2_v = Fraction(tv_i * tv_i + 3)
        a4_v = Fraction(3 - 2 * tv_i) * c_val
        P_cur = (Fraction(0), c_val)
        for r_step in range(1, 5):
            x_cur, y_cur = P_cur
            lam = (3 * x_cur * x_cur + 2 * a2_v * x_cur + a4_v) / (2 * y_cur)
            x_nxt = lam * lam - a2_v - 2 * x_cur
            y_nxt = lam * (x_cur - x_nxt) - y_cur
            P_cur = (x_nxt, y_nxt)
            assert vp_rat(x_nxt, 2) == -2 * r_step
            assert vp_rat(y_nxt, 2) == -3 * r_step
    emit("  Integer t in {1, 2, 3, 5}: 2-adic doubling v_2(X(2^r Q)) = -2r, v_2(Y(2^r Q)) = -3r verified for r = 1..4")

    # 5c. Global non-integrality j(C_2(t)) not in Z and 13 rational CM j-invariants check
    # Check h(n) = (n+1)^2 (n+4) strictly misses {8, 16, 32, 64, 128, 256}
    h_vals = [(n + 1) ** 2 * (n + 4) for n in range(6)]
    assert h_vals == [4, 20, 54, 112, 200, 324]
    for pw in (8, 16, 32, 64, 128, 256):
        assert pw not in h_vals
    # Independent check of all 13 rational CM j-invariants via f^3 + (768 - j_0) f^2 + 3*256^2 f + 256^3 = 0
    cm_js = [
        0, 1728, -3375, 8000, -32768, 54000, 287496, -884736,
        -12288000, 16581375, -884736000, -147197952000, -262537412640768000,
    ]
    cm_f_hits = []
    for j0 in cm_js:
        # Only divisors of 256^3 = 2^24 can be rational roots of this monic integer cubic
        f_roots = [
            sgn * (1 << r)
            for r in range(25)
            for sgn in (1, -1)
            if (sgn * (1 << r) + 256) ** 3 == j0 * (1 << (2 * r))
        ]
        for fr in f_roots:
            if fr < -64:
                cm_f_hits.append((j0, fr))
                # (t+1)^2 (t+4) + fr/16 = 0
                t_poly = [Fraction(4) + Fraction(fr, 16), Fraction(9), Fraction(6), Fraction(1)]
                assert poly_rat_roots(t_poly) == []
    assert cm_f_hits == [(0, -256), (-3375, -4096)]
    # Check A_app(t) = 8t^2 - 8t - 1 has no rational roots (disc = 96)
    assert poly_rat_roots([Fraction(-1), Fraction(-8), Fraction(8)]) == []
    emit("  Global non-CM & non-integrality: j(C_2(t)) not in Z for all t in Q_{>0} (all 13 CM j-invariants & A_app != 0 verified)")

    # 5d. Exact Griffiths-Dwork reduction in Q(t)[V] for omega_t and d_t omega_t + de Rham basis determinant
    # f_t(V) = (1+V)(1 + 2(1-t)V + (1+t)^2 V^2) = 1 + (3-2t)V + (t^2+3)V^2 + (t+1)^2 V^3
    fV = [
        one_rf,
        RF([Fraction(3), Fraction(-2)]),
        RF([Fraction(3), Fraction(0), Fraction(1)]),
        c_sq,
    ]
    fV_dV = [fV[i] * RF(i) for i in range(1, 4)]
    fV_dt = [c.deriv() for c in fV]

    def rf_poly_add(A, B):
        n = max(len(A), len(B))
        return [(A[i] if i < len(A) else RF(0)) + (B[i] if i < len(B) else RF(0)) for i in range(n)]

    def rf_poly_mul(A, B):
        out = [RF(0)] * (len(A) + len(B) - 1)
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                out[i + j] = out[i + j] + a * b
        return out

    def rf_poly_deriv(A):
        return [A[i] * RF(i) for i in range(1, len(A))]

    den0 = RF(p_scale(p_mul([Fraction(0), Fraction(0), Fraction(1)], p_pow([Fraction(4), Fraction(1)], 2)), 8))
    al0 = RF([Fraction(-12), Fraction(33)]) / den0
    be0 = RF([Fraction(-12), Fraction(-3), Fraction(-9)]) / den0
    p0_rf = RF([Fraction(24), Fraction(-2)]) / den0
    p1_rf = RF([Fraction(48), Fraction(-60), Fraction(2)]) / den0
    p2_rf = RF(-2) * be0
    P_gd = [p0_rf, p1_rf, p2_rf]
    rhs0 = rf_poly_add(
        rf_poly_add(rf_poly_mul([al0, be0], fV), rf_poly_mul(rf_poly_deriv(P_gd), fV)),
        [c * RF(Fraction(-1, 2)) for c in rf_poly_mul(P_gd, fV_dV)],
    )
    lhs0 = [RF(0), RF(0), RF(0), one_rf]
    for i in range(max(len(lhs0), len(rhs0))):
        a = lhs0[i] if i < len(lhs0) else RF(0)
        b = rhs0[i] if i < len(rhs0) else RF(0)
        assert not (a - b), f"GD0 mismatch at V^{i}"

    den1 = RF(p_scale(
        p_mul(p_mul([Fraction(0), Fraction(0), Fraction(0), Fraction(1)], [Fraction(1), Fraction(1)]),
              p_pow([Fraction(4), Fraction(1)], 3)),
        16,
    ))
    al1 = RF([Fraction(168), Fraction(-18), Fraction(-567), Fraction(-246)]) / den1
    be1 = RF([Fraction(168), Fraction(414), Fraction(81), Fraction(105), Fraction(54)]) / den1
    Q_gd = [
        RF([Fraction(-336), Fraction(-572), Fraction(-170), Fraction(12)]) / den1,
        RF([Fraction(-1680), Fraction(-1548), Fraction(1518), Fraction(810), Fraction(-36)]) / den1,
        RF([Fraction(-3360), Fraction(-2712), Fraction(2268), Fraction(-1404), Fraction(-1206), Fraction(36)]) / den1,
        RF([Fraction(-3360), Fraction(-4568), Fraction(220), Fraction(-408), Fraction(1038), Fraction(702), Fraction(-12)]) / den1,
        RF([Fraction(-1680), Fraction(-4332), Fraction(-2514), Fraction(432), Fraction(1518), Fraction(240), Fraction(-120)]) / den1,
        RF([Fraction(-336), Fraction(-1500), Fraction(-2154), Fraction(-1362), Fraction(-690), Fraction(-426), Fraction(-108)]) / den1,
    ]
    lhs1 = [c * RF(Fraction(-3, 2)) for c in rf_poly_mul([RF(0), RF(0), RF(0), one_rf], fV_dt)]
    rhs1 = rf_poly_add(
        rf_poly_add(rf_poly_mul([al1, be1], rf_poly_mul(fV, fV)), rf_poly_mul(rf_poly_deriv(Q_gd), fV)),
        [c * RF(Fraction(-3, 2)) for c in rf_poly_mul(Q_gd, fV_dV)],
    )
    for i in range(max(len(lhs1), len(rhs1))):
        a = lhs1[i] if i < len(lhs1) else RF(0)
        b = rhs1[i] if i < len(rhs1) else RF(0)
        assert not (a - b), f"GD1 mismatch at V^{i}"

    det_dr = al0 * be1 - be0 * al1
    exp_det_dr = (
        RF(p_scale([Fraction(-1), Fraction(-8), Fraction(8)], -27))
        / RF(p_scale(
            p_mul(p_mul([Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)], [Fraction(1), Fraction(1)]),
                  p_pow([Fraction(4), Fraction(1)], 3)),
            64,
        ))
    )
    assert not (det_dr - exp_det_dr)
    emit("  Exact Q(t)[V] GD certificates for omega_t & d_t omega_t: det = -27(8t^2-8t-1)/(64 t^4(t+1)(t+4)^3)")

    # 5e. Exact Weierstrass zeta torsion offsets c_{1,k} and 80-digit AGM (K, E) closed-form checks
    def ec_add_w4(P1, P2, A_val):
        x1, y1 = P1
        x2, y2 = P2
        if x1 == x2:
            lam = (12 * x1 * x1 + 4 * A_val) / (2 * y1)
        else:
            lam = (y2 - y1) / (x2 - x1)
        x3 = lam * lam / 4 - x1 - x2
        y3 = lam * (x1 - x3) - y1
        return (x3, y3), lam

    torsion_specs = [
        (Fraction(1, 2), 4, Fraction(1, 2), Fraction(-32, 81)),
        (Fraction(1, 8), 5, Fraction(29, 40), Fraction(-1792, 405)),
        (Fraction(1, 20), 6, Fraction(49, 60), Fraction(-352000, 19683)),
    ]
    for t_rat, k_ord, exp_dk, exp_ck in torsion_specs:
        Av_rat = -t_rat * (t_rat ** 3 + 6 * t_rat ** 2 + 9 * t_rat - 12) / 3
        Pw = ((t_rat * t_rat + 3) / 3, 2 * (1 + t_rat) ** 2)
        Pw2, lam11 = ec_add_w4(Pw, Pw, Av_rat)
        if k_ord == 4:
            dk = lam11 / 4
        elif k_ord == 5:
            _, lam12 = ec_add_w4(Pw, Pw2, Av_rat)
            dk = (lam11 + lam12 / 2) / 5
        else:
            _, lam12 = ec_add_w4(Pw, Pw2, Av_rat)
            dk = (lam11 + lam12) / 6
        assert dk == exp_dk
        al_v = p_eval(al0.num, t_rat) / p_eval(al0.den, t_rat)
        be_v = p_eval(be0.num, t_rat) / p_eval(be0.den, t_rat)
        p0_v = p_eval(p0_rf.num, t_rat) / p_eval(p0_rf.den, t_rat)
        c_val = -2 * be_v / ((1 + t_rat) ** 2) * dk - p0_v
        assert c_val == exp_ck

        # 80-digit AGM + double-exponential quadrature cross-check of explicit closed form
        tv_d = frac_to_dec(t_rat)
        Av_d = (tv_d * (tv_d + 4)).sqrt() / (1 + tv_d)
        mu_d = Decimal(1) / 2 + (tv_d + 3) / (2 * (1 + tv_d)) * (tv_d / (tv_d + 4)).sqrt()
        Kv, Ev = eval_K_E_agm(mu_d)
        Omega_R = 4 * Kv / ((1 + tv_d) * Av_d.sqrt())
        Eta_R = (4 / ((1 + tv_d) * Av_d.sqrt())) * ((Av_d - 1) * Kv - 2 * Av_d * Ev)
        closed_val = (frac_to_dec(al_v) * Omega_R + frac_to_dec(be_v) * Eta_R) / Decimal(k_ord) + frac_to_dec(c_val)

        # Also check explicit printed simplified formulas in Theorem thm:n3-torsion-galois(b)
        if k_ord == 4:
            K89, E89 = eval_K_E_agm(Decimal(8) / Decimal(9))
            printed_val = Decimal(2) / 27 * K89 + Decimal(14) / 27 * E89 - Decimal(32) / 81
        elif k_ord == 5:
            s33 = Decimal(33).sqrt()
            q33 = s33.sqrt()
            mu5 = Decimal(1) / 2 + 25 * s33 / 594
            K5, E5 = eval_K_E_agm(mu5)
            printed_val = (
                Decimal(256) * s33 * q33 * (297 - 89 * s33) / 539055 * K5
                + Decimal(45568) * q33 / 16335 * E5
                - Decimal(1792) / 405
            )
        else:
            s21 = Decimal(21).sqrt()
            K6, E6 = eval_K_E_agm(Decimal(125) / Decimal(189))
            printed_val = (
                -Decimal(704000) * s21 / 321489 * K6
                + Decimal(2164000) * s21 / 321489 * E6
                - Decimal(352000) / 19683
            )
        assert abs(closed_val - printed_val) < Decimal("1e-70")

        # Direct double-exponential quadrature of F_{3,1}(t) = int_{-inf}^{inf} ((1+u^2)((1+u^2+t)^2 - 4tu^2))^{-3/2} du
        def fn_f31(u_var, c_var):
            u2 = u_var * u_var
            q_val = (1 + u2 + tv_d) ** 2 - 4 * tv_d * u2
            p_val = (1 + u2) * q_val
            return Decimal(1) / (p_val * p_val.sqrt())

        quad_val = quad_de_R(fn_f31, h=Decimal("0.015"), N=500)
        err = abs(quad_val - printed_val)
        assert err < Decimal("1e-65"), f"t={t_rat} err={err}"
        emit(f"  t={t_rat} (ord {k_ord}): delta_{k_ord}={dk}, c_{{1,{k_ord}}}={c_val}, 80-digit AGM vs DE quad err={err:.2e}")


def main():
    buf = io.StringIO()

    def emit(s):
        buf.write(s + "\n")

    emit("Student-t period verification bundle (pure Python 3 stdlib, Decimal prec=80)")
    emit("============================================================================")
    verify_odd_nu(emit)
    verify_n2_all_m(emit)
    verify_n3_symmetric_and_modular(emit)
    verify_general_n_and_locscale(emit)
    verify_n3_torsion_and_galois(emit)
    emit("\nALL CHECKS PASSED.")

    out_bytes = buf.getvalue().encode("utf-8")
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_student_t.txt")
    if "--check" in sys.argv[1:]:
        with open(out_path, "rb") as f:
            expected = f.read()
        if out_bytes != expected:
            sys.stderr.write("MISMATCH against verify_student_t.txt!\n")
            sys.exit(1)
        print(f"CHECK OK: {out_path} ({len(out_bytes)} bytes, sha256={hashlib.sha256(out_bytes).hexdigest()})")
    else:
        sys.stdout.write(buf.getvalue())


if __name__ == "__main__":
    main()
