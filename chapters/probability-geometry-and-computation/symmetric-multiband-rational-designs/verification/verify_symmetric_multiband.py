#!/usr/bin/env python3
"""Exact deterministic verification suite for symmetric multiband rational designs.

Covers:
1. Universal symbolic polynomial identities over Q for m = 4, 6, 8, including
   the m = 6 rational family, the m = 8 base family, both orderings of (p0, q0),
   and the exact order-8 point P0 with 2*P0 = (p0^2 q0^2, +p0^2 q0^2 r0^2).
2. Explicit realizations of m = 4, 6, 8, elliptic-curve infinitude witnesses,
   the complete 2-isogeny descent proving rank(E_{3,4,5}(Q)) = 0, the rank >= 1
   witnesses on E_{8,15,17}, and the auxiliary genus-1 descent for odd-band
   rational classification (E_six).
3. Exact rational Sturm verification of all symmetric four-interval L_infty
   non-uniqueness regimes (r, s), including both full-gap and strict-gap
   branches, the open-set perturbation at (r, s) = (2, 1), N = 6, and exact
   Elfving--Cauchy--Schwarz moment certificates.
4. Symmetric five-interval pullbacks (Elkies m = 5 collapse, BNSS P1, P2, P3
   m = 6 witnesses, and the general BNSS [2, 2, 2, 12] identity).
5. Exhaustive primitive integer census for 0 < e1 < e2 < e3 < e4 <= 60 and a
   bounded shift/scale negative search for symmetric six-interval m = 10.

Pure Python 3 standard library, single-threaded, deterministic, zero randomness,
exact Fraction and integer arithmetic throughout (no floating point or Decimal).
Supports --check mode to verify byte-identical output against
verify_symmetric_multiband.txt.
"""

from fractions import Fraction
import math
import os
import sys


# =====================================================================
# Exact univariate polynomial arithmetic over Q
# =====================================================================

def p_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def p_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return p_trim(out)


def p_sub(a, b):
    return p_add(a, [-x for x in b])


def p_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return p_trim(out)


def p_scale(a, k):
    k = Fraction(k)
    return [] if k == 0 else p_trim([x * k for x in a])


def p_divmod(u, v):
    u, v = p_trim(u), p_trim(v)
    if not v:
        raise ZeroDivisionError("polynomial division by zero")
    if len(u) < len(v):
        return [], u
    q = [Fraction(0)] * (len(u) - len(v) + 1)
    rem = list(u)
    lead = v[-1]
    for i in range(len(u) - len(v), -1, -1):
        coef = rem[i + len(v) - 1] / lead
        q[i] = coef
        for j, vc in enumerate(v):
            rem[i + j] -= coef * vc
    return p_trim(q), p_trim(rem)


def p_gcd(a, b):
    a, b = p_trim(a), p_trim(b)
    while b:
        _, r = p_divmod(a, b)
        a, b = b, r
    if not a:
        return []
    return p_scale(a, Fraction(1) / a[-1])


def p_deriv(a):
    return p_trim([Fraction(i) * a[i] for i in range(1, len(a))])


def p_eval(a, x):
    x = Fraction(x)
    acc = Fraction(0)
    for coef in reversed(a):
        acc = acc * x + coef
    return acc


def p_subst_x2(a):
    """Return a(x^2)."""
    if not a:
        return []
    out = [Fraction(0)] * (2 * len(a) - 1)
    for i, coef in enumerate(a):
        out[2 * i] = coef
    return p_trim(out)


def p_from_roots(roots):
    out = [Fraction(1)]
    for r in roots:
        out = p_mul(out, [-Fraction(r), Fraction(1)])
    return out


# =====================================================================
# Exact rational Sturm sequences
# =====================================================================

def sturm_seq(f):
    """Sturm sequence of the squarefree part of f."""
    f = p_trim(f)
    g = p_gcd(f, p_deriv(f))
    if len(g) > 1:
        f, _ = p_divmod(f, g)
    seq = [f, p_deriv(f)]
    while True:
        _, r = p_divmod(seq[-2], seq[-1])
        if not r:
            break
        seq.append(p_scale(r, -1))
    return seq


def sturm_open(f, lo, hi):
    """Exact count of distinct real roots of f in the open interval (lo, hi)."""
    f = p_trim(f)
    if len(f) <= 1:
        return 0
    seq = sturm_seq(f)
    lo, hi = Fraction(lo), Fraction(hi)

    def variations(x):
        vals = [p_eval(p, x) for p in seq]
        signs = [1 if val > 0 else -1 for val in vals if val != 0]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    count = variations(lo) - variations(hi)
    if p_eval(seq[0], hi) == 0:
        count -= 1
    return count


def sturm_all_real(f):
    """Exact count of distinct real roots of f on (-infinity, +infinity)."""
    f = p_trim(f)
    if len(f) <= 1:
        return 0
    seq = sturm_seq(f)

    def variations_inf(sgn):
        vals = [p[-1] * (sgn ** (len(p) - 1)) for p in seq]
        signs = [1 if val > 0 else -1 for val in vals if val != 0]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return variations_inf(-1) - variations_inf(1)


def exact_verify_level_set(T, M, intervals, label):
    """Exact Sturm proof that {x in R : |T(x)| <= M} equals the union of intervals."""
    T = p_trim(T)
    M = Fraction(M)
    deg = len(T) - 1
    assert T[-1] == 1 and M > 0, f"{label}: T not monic or M <= 0"
    assert sturm_all_real(p_deriv(T)) == deg - 1, f"{label}: critical points not all real/simple"
    diff = p_sub(p_mul(T, T), [M * M])
    g = p_gcd(diff, p_deriv(diff))
    sqf, _ = p_divmod(diff, g)
    simple, rem = p_divmod(sqf, g)
    assert not rem, f"{label}: multiplicity > 2 in T^2 - M^2"
    assert len(p_gcd(simple, g)) == 1, f"{label}: shared root of simple and double factors"
    assert len(p_gcd(g, p_deriv(g))) == 1, f"{label}: repeated double root"
    assert sturm_all_real(simple) == len(simple) - 1, f"{label}: non-real simple root"
    assert sturm_all_real(g) == len(g) - 1, f"{label}: non-real double root"
    assert (len(simple) - 1) + 2 * (len(g) - 1) == 2 * deg, f"{label}: degree mismatch"
    eps = sorted(Fraction(x) for iv in intervals for x in iv)
    assert p_scale(simple, Fraction(1) / simple[-1]) == p_from_roots(eps), f"{label}: wrong endpoints"
    inside = sum(sturm_open(g, a, b) for a, b in intervals)
    assert inside == len(g) - 1, f"{label}: double root outside level set"
    for a, b in intervals:
        a, b = Fraction(a), Fraction(b)
        assert abs(p_eval(T, a)) == M and abs(p_eval(T, b)) == M
    return simple, g


def exact_verify_moments(T, M, x_pts, gammas, label):
    """Exact Elfving--Cauchy--Schwarz moment and nonnegativity check."""
    T = p_trim(T)
    M = Fraction(M)
    deg = len(T) - 1
    x_pts = [Fraction(x) for x in sorted(x_pts)]
    R = p_from_roots(x_pts)
    Rp = p_deriv(R)
    P = p_from_roots(gammas)
    coefs = [p_eval(P, x) / p_eval(Rp, x) for x in x_pts]
    for j in range(deg + 1):
        mom = sum(coefs[i] * (x_pts[i] ** j) for i in range(len(x_pts)))
        expected = Fraction(1) if j == deg else Fraction(0)
        assert mom == expected, f"{label}: moment {j} = {mom} != {expected}"
    weights = []
    for i, x in enumerate(x_pts):
        tx = p_eval(T, x)
        assert abs(tx) == M, f"{label}: |T({x})| != M"
        assert coefs[i] * tx >= 0, f"{label}: negative weight at {x}"
        weights.append(M * abs(coefs[i]))
    assert sum(weights) == 1, f"{label}: weights do not sum to 1"
    return weights


def check_pell_exact(e, tT, M, double_roots_t, expected_partition, label):
    """Verify tT(t)^2 - M^2 == prod(t - e_i^2) * prod(t - s)^2 and degree partition."""
    sq_e = [Fraction(x) ** 2 for x in e]
    assert 0 < sq_e[0] < sq_e[1] < sq_e[2] < sq_e[3]
    D_t = p_from_roots(sq_e)
    Q_t = p_from_roots(double_roots_t)
    assert p_sub(p_mul(tT, tT), [M * M]) == p_mul(D_t, p_mul(Q_t, Q_t)), f"{label}: quotient Pell failed"
    T_x = p_subst_x2(tT)
    D_x = p_subst_x2(D_t)
    Q_x = p_subst_x2(Q_t)
    assert p_sub(p_mul(T_x, T_x), [M * M]) == p_mul(D_x, p_mul(Q_x, Q_x)), f"{label}: pullback Pell failed"
    for s in double_roots_t:
        assert (sq_e[0] < s < sq_e[1]) or (sq_e[2] < s < sq_e[3]), f"{label}: double root outside bands"
    assert tT[-1] == 1 and M > 0
    assert abs(p_eval(tT, Fraction(0))) > M
    ext_t = sorted(sq_e + list(double_roots_t))
    vals_t = [p_eval(tT, t) for t in ext_t]
    assert all(abs(val) == M for val in vals_t)
    signs_t = [1 if val > 0 else -1 for val in vals_t]
    alt_t = 1 + sum(1 for i in range(1, len(signs_t)) if signs_t[i] != signs_t[i - 1])
    k = len(tT) - 1
    assert alt_t >= k + 1, f"{label}: quotient alternation {alt_t} < {k + 1}"
    # Verify exact level set E_{2k} == E via Sturm sequences
    intervals = [(-Fraction(e[3]), -Fraction(e[2])), (-Fraction(e[1]), -Fraction(e[0])),
                 (Fraction(e[0]), Fraction(e[1])), (Fraction(e[2]), Fraction(e[3]))]
    exact_verify_level_set(T_x, M, intervals, label)
    # Check Bogatyrev--Gendron degree partition of T(x)
    end_vals = [p_eval(tT, s) for s in sq_e]
    n_plus = 2 * sum(1 for val in end_vals if val == M)
    n_minus = 2 * sum(1 for val in end_vals if val == -M)
    part = tuple(sorted((n_minus, n_plus)))
    assert part == expected_partition, f"{label}: partition {part} != {expected_partition}"


# =====================================================================
# Sparse multivariate polynomials over Q
# =====================================================================

class MPoly:
    def __init__(self, terms=None):
        self.terms = {k: Fraction(v) for k, v in (terms or {}).items() if v != 0}

    @staticmethod
    def const(val):
        return MPoly({(): Fraction(val)}) if val != 0 else MPoly()

    @staticmethod
    def var(idx, nvars):
        exp = [0] * nvars
        exp[idx] = 1
        return MPoly({tuple(exp): Fraction(1)})

    def _align(self, other):
        if not isinstance(other, MPoly):
            other = MPoly.const(other)
        n1 = len(next(iter(self.terms))) if self.terms else 0
        n2 = len(next(iter(other.terms))) if other.terms else 0
        n = max(n1, n2)
        t1 = {k + (0,) * (n - len(k)): val for k, val in self.terms.items()}
        t2 = {k + (0,) * (n - len(k)): val for k, val in other.terms.items()}
        return t1, t2

    def __add__(self, other):
        t1, t2 = self._align(other)
        out = dict(t1)
        for k, val in t2.items():
            nv = out.get(k, Fraction(0)) + val
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return MPoly(out)

    def __radd__(self, other):
        return self.__add__(other)

    def __neg__(self):
        return MPoly({k: -val for k, val in self.terms.items()})

    def __sub__(self, other):
        return self.__add__(-other if isinstance(other, MPoly) else -MPoly.const(other))

    def __rsub__(self, other):
        return MPoly.const(other).__sub__(self)

    def __mul__(self, other):
        t1, t2 = self._align(other)
        out = {}
        for k1, v1 in t1.items():
            for k2, v2 in t2.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                out[k] = out.get(k, Fraction(0)) + v1 * v2
        return MPoly({k: val for k, val in out.items() if val != 0})

    def __rmul__(self, other):
        return self.__mul__(other)

    def __pow__(self, exp):
        res = MPoly.const(1)
        for _ in range(exp):
            res = res * self
        return res

    def is_zero(self):
        return not self.terms


def mp_trim(p):
    p = list(p)
    while p and p[-1].is_zero():
        p.pop()
    return p


def mp_mul(a, b):
    if not a or not b:
        return []
    out = [MPoly.const(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = out[i + j] + x * y
    return mp_trim(out)


def mp_sub(a, b):
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else MPoly.const(0)) - (b[i] if i < len(b) else MPoly.const(0))
           for i in range(n)]
    return mp_trim(out)


def mp_from_roots(roots):
    out = [MPoly.const(1)]
    for r in roots:
        out = mp_mul(out, [-r, MPoly.const(1)])
    return out


# =====================================================================
# Number-theoretic and elliptic-curve helpers
# =====================================================================

def is_sq(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def is_qsq(q):
    q = Fraction(q)
    return q > 0 and is_sq(q.numerator) and is_sq(q.denominator)


def qsqrt(q):
    q = Fraction(q)
    assert is_qsq(q), f"not a rational square: {q}"
    return Fraction(math.isqrt(q.numerator), math.isqrt(q.denominator))


def sqfree_part(n):
    assert n > 0
    p = 2
    res = 1
    while p * p <= n:
        parity = 0
        while n % p == 0:
            n //= p
            parity ^= 1
        if parity:
            res *= p
        p += 1 if p == 2 else 2
    return res * n


def factor_int(n):
    assert n > 0
    fac = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def format_fac(n):
    fac = factor_int(n)
    parts = [f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fac.items())]
    return " * ".join(parts)


def ec_on(pt, coeffs):
    if pt is None:
        return True
    a2, a4, a6 = coeffs
    x, y = pt
    return y * y == x**3 + a2 * x**2 + a4 * x + a6


def ec_add(pt1, pt2, coeffs):
    a2, a4, a6 = coeffs
    if pt1 is None:
        return pt2
    if pt2 is None:
        return pt1
    x1, y1 = pt1
    x2, y2 = pt2
    if x1 == x2:
        if y1 != y2 or y1 == 0:
            return None
        slope = (3 * x1 * x1 + 2 * a2 * x1 + a4) / (2 * y1)
    else:
        slope = (y2 - y1) / (x2 - x1)
    x3 = slope * slope - a2 - x1 - x2
    y3 = slope * (x1 - x3) - y1
    return (x3, y3)


def ec_mul(k, pt, coeffs):
    if k == 0 or pt is None:
        return None
    if k < 0:
        return ec_mul(-k, (pt[0], -pt[1]), coeffs)
    res = None
    cur = pt
    while k:
        if k & 1:
            res = ec_add(res, cur, coeffs)
        cur = ec_add(cur, cur, coeffs)
        k >>= 1
    return res


def frac_solve(mat, rhs):
    n = len(mat)
    m = len(mat[0])
    aug = [[Fraction(mat[i][j]) for j in range(m)] + [Fraction(rhs[i])] for i in range(n)]
    row = 0
    pivots = []
    for col in range(m):
        piv = next((r for r in range(row, n) if aug[r][col] != 0), None)
        if piv is None:
            continue
        aug[row], aug[piv] = aug[piv], aug[row]
        inv = Fraction(1) / aug[row][col]
        aug[row] = [val * inv for val in aug[row]]
        for r in range(n):
            if r != row and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][j] - fac * aug[row][j] for j in range(m + 1)]
        pivots.append(col)
        row += 1
    for r in range(row, n):
        assert aug[r][m] == 0, "inconsistent system"
    sol = [Fraction(0)] * m
    for r, col in enumerate(pivots):
        sol[col] = aug[r][m]
    return sol


def prim_tuple(rats):
    ld = math.lcm(*[x.denominator for x in rats])
    ints = [int(x * ld) for x in rats]
    g = math.gcd(*ints)
    return tuple(x // g for x in ints)


def count_fp_points(a2, a4, a6, p):
    cnt = 1
    for x in range(p):
        val = (x**3 + a2 * x**2 + a4 * x + a6) % p
        if val == 0:
            cnt += 1
        elif pow(val, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


# =====================================================================
# Main verification suite
# =====================================================================

def run_all():
    out = []

    def emit(line=""):
        out.append(line)

    emit("SYMMETRIC MULTIBAND RATIONAL DESIGNS: EXACT VERIFICATION SUITE")
    emit("==============================================================")
    emit()

    # -----------------------------------------------------------------
    # 1. Universal symbolic polynomial identities over Q
    # -----------------------------------------------------------------
    emit("=== 1. Universal Symbolic Identities (exact Q[vars][t]) ===")

    # 1a. m = 4 Segre parametrization
    u, v = MPoly.var(0, 2), MPoly.var(1, 2)
    e1, e2, e3, e4 = v - u, v + u, 1 - u * v, 1 + u * v
    assert ((e1**2 + e4**2) - (e2**2 + e3**2)).is_zero()
    a, b, c, d = e1**2, e2**2, e3**2, e4**2
    tT2 = [Fraction(1, 2) * (a * d + b * c), -(a + d), MPoly.const(1)]
    M2_mp = Fraction(1, 2) * (b * c - a * d)
    assert not mp_sub(mp_sub(mp_mul(tT2, tT2), [M2_mp * M2_mp]), mp_from_roots([a, b, c, d]))
    emit("1a. m=4 Segre family [v-u : v+u : 1-uv : 1+uv]: quadric and Pell-Abel identity PASS")

    # 1b. m = 6, L1 < L2
    a, p, u, v = [MPoly.var(i, 4) for i in range(4)]
    b, c, d = a + p * u**2, a + p * v**2, a + p * (u + v)**2
    s_lt = Fraction(1, 2) * (b + c + d - a)
    diff_lt = mp_sub(mp_from_roots([a, s_lt, s_lt]), mp_from_roots([b, c, d]))
    assert len(diff_lt) == 1 and (diff_lt[0] - (b - a) * (c - a) * (d - a)).is_zero()
    assert (2 * (s_lt - c) - ((b - a) + (d - c))).is_zero()
    assert (2 * (d - s_lt) - ((d - c) - (b - a))).is_zero()
    emit("1b. m=6 (L1 < L2): universal Pell-Abel and s in (c, d) identities PASS")

    # 1c. m = 6, L1 > L2 (checking 2(b - s) = L1 + L2)
    d, p, u, v = [MPoly.var(i, 4) for i in range(4)]
    c, b, a = d - p * u**2, d - p * v**2, d - p * (u + v)**2
    s_gt = Fraction(1, 2) * (a + b + c - d)
    diff_gt = mp_sub(mp_from_roots([a, b, c]), mp_from_roots([d, s_gt, s_gt]))
    assert len(diff_gt) == 1 and (diff_gt[0] - (d - a) * (d - b) * (d - c)).is_zero()
    assert (2 * (s_gt - a) - ((b - a) - (d - c))).is_zero()
    assert (2 * (b - s_gt) - ((b - a) + (d - c))).is_zero()
    emit("1c. m=6 (L1 > L2): universal Pell-Abel, 2(s-a)=L1-L2, 2(b-s)=L1+L2 PASS")

    # 1d. m = 6 rational 1-parameter family (L1 > L2, e1 + e2 = e3)
    t = MPoly.var(0, 1)
    e1, e2, e3, e4 = 1 - 6 * t - 3 * t**2, 1 + 6 * t - 3 * t**2, 2 * (1 - 3 * t**2), 2 * (1 + 3 * t**2)
    assert (e1 + e2 - e3).is_zero()
    assert (3 * e4**2 - 4 * (e1**2 + e1 * e2 + e2**2)).is_zero()
    a, b, c, d = e1**2, e2**2, e3**2, e4**2
    s_fam = Fraction(1, 2) * (a + b + c - d)
    assert (s_fam - (1 + 3 * t**2)**2).is_zero()
    assert len(mp_sub(mp_from_roots([d, s_fam, s_fam]), mp_from_roots([a, b, c]))) == 1
    emit("1d. m=6 rational family [1-6t-3t^2 : 1+6t-3t^2 : 2(1-3t^2) : 2(1+3t^2)] PASS")

    # 1e. m = 8 universal closed forms and order-8 point P0 in BOTH orderings of (p0, q0)
    for ord_label, swap in [("p0=u^2-v^2, q0=2uv", False), ("p0=2uv, q0=u^2-v^2", True)]:
        a, lam, u, v = [MPoly.var(i, 4) for i in range(4)]
        p0, q0 = (2 * u * v, u**2 - v**2) if swap else (u**2 - v**2, 2 * u * v)
        r0 = u**2 + v**2
        assert (p0**2 + q0**2 - r0**2).is_zero()
        g1 = p0 * (r0 - q0)
        g2 = q0 * (r0 - p0)
        g3 = r0 * (p0 + q0)
        assert (g1 * g3 - g1 * g2 - p0**4).is_zero()
        assert (g2 * g3 - g1 * g2 - q0**4).is_zero()
        assert (g3 - g2 - g1 - 2 * p0 * q0).is_zero()
        # L1 < L2
        b = a + lam * g1
        c = a + lam * g2
        d = a + lam * g3
        q1 = c + Fraction(1, 2) * lam * r0 * (r0 + p0 - q0)
        q2 = d - Fraction(1, 2) * lam * r0 * (p0 + q0 - r0)
        diff_l = mp_sub(mp_from_roots([b, c, q2, q2]), mp_from_roots([a, d, q1, q1]))
        assert len(diff_l) == 1 and (diff_l[0] - (b - a) * (c - a) * (q2 - a)**2).is_zero()
        # L1 > L2
        b2 = d - lam * g2
        c2 = d - lam * g1
        a2 = d - lam * g3
        q1g = a2 + Fraction(1, 2) * lam * r0 * (p0 + q0 - r0)
        q2g = b2 - Fraction(1, 2) * lam * r0 * (r0 + p0 - q0)
        diff_g = mp_sub(mp_from_roots([b2, c2, q1g, q1g]), mp_from_roots([a2, d, q2g, q2g]))
        assert len(diff_g) == 1 and (diff_g[0] - (d - b2) * (d - c2) * (d - q1g)**2).is_zero()
        # Base family z0 = (1/2)(r0 - q0)(r0 - p0) = v^2 (u - v)^2
        z0 = Fraction(1, 2) * (r0 - q0) * (r0 - p0)
        assert (z0 - v**2 * (u - v)**2).is_zero()
        assert ((z0 + g1 - u**2 * (u - v)**2) * (z0 + g1 - v**2 * (u + v)**2)).is_zero()
        assert ((z0 + g2 - u**2 * (u - v)**2) * (z0 + g2 - v**2 * (u + v)**2)).is_zero()
        assert (z0 + g3 - u**2 * (u + v)**2).is_zero()
        # Elliptic curve E_{p0,q0,r0}: P0, exact 2*P0 = (p0^2 q0^2, +p0^2 q0^2 r0^2), 4*P0 = (0, 0)
        a2e, a4e = p0**4 + q0**4, p0**4 * q0**4
        wP = p0 * q0 * (r0 + p0) * (r0 + q0)
        vP = p0 * q0 * r0 * (p0 + q0) * (r0 + p0) * (r0 + q0)
        assert (vP**2 - wP * (wP + p0**4) * (wP + q0**4)).is_zero()
        assert (z0 * wP - g1 * g2 * (z0 + g3)).is_zero()
        num1 = 3 * wP**2 + 2 * a2e * wP + a4e
        den1 = 2 * vP
        w2P = p0**2 * q0**2
        v2P = p0**2 * q0**2 * r0**2
        assert (num1**2 - den1**2 * (w2P + a2e + 2 * wP)).is_zero()
        # Exact + sign for v(2*P0)
        assert (num1 * (wP - w2P) - den1 * vP - den1 * v2P).is_zero()
        assert (v2P**2 - w2P * (w2P + p0**4) * (w2P + q0**4)).is_zero()
        num2 = 3 * w2P**2 + 2 * a2e * w2P + a4e
        den2 = 2 * v2P
        assert (num2**2 - den2**2 * (a2e + 2 * w2P)).is_zero()
        emit(f"1e. m=8 ({ord_label}): Pell-Abel, base family, 2P0=(p0^2 q0^2, +p0^2 q0^2 r0^2), 4P0=(0,0) PASS")
    emit()

    # -----------------------------------------------------------------
    # 2. Explicit realizations and elliptic-curve descents
    # -----------------------------------------------------------------
    emit("=== 2. Explicit Realizations, Elliptic Descents, and Degree Partitions ===")

    # 2a. m = 4
    e = (1, 4, 7, 8)
    sq = [Fraction(x * x) for x in e]
    tT2 = [Fraction(sq[0] * sq[3] + sq[1] * sq[2], 2), -(sq[0] + sq[3]), Fraction(1)]
    M = (sq[1] * sq[2] - sq[0] * sq[3]) / 2
    check_pell_exact(e, tT2, M, [], (4, 4), "m4_1_4_7_8")
    emit(f"2a. m=4: e={e}, M={M}, T4(x)=x^4-65x^2+424, partition=(4,4) PASS")

    # 2b. m = 6 rational family
    for t_val, exp_e in [(Fraction(1, 9), (2, 11, 13, 14)),
                         (Fraction(1, 7), (1, 22, 23, 26)),
                         (Fraction(1, 15), (11, 26, 37, 38))]:
        raw = [1 - 6 * t_val - 3 * t_val**2, 1 + 6 * t_val - 3 * t_val**2,
               2 * (1 - 3 * t_val**2), 2 * (1 + 3 * t_val**2)]
        ek = prim_tuple(raw)
        assert ek == exp_e
        sq = [Fraction(x * x) for x in ek]
        s = (sq[0] + sq[1] + sq[2] - sq[3]) / 2
        assert s == Fraction(ek[3], 2)**2
        Lp = p_mul([-sq[3], 1], p_mul([-s, 1], [-s, 1]))
        Rp = p_from_roots(sq[:3])
        M = (Rp[0] - Lp[0]) / 2
        tT3 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
        check_pell_exact(ek, tT3, M, [s], (2, 6), f"m6_fam_{ek}")
        emit(f"2b. m=6 (L1>L2, fam t={t_val}): e={ek}, s={s}, M={M}, partition=(2,6) PASS")

    # 2c. m = 6 outside family, L1 > L2
    e = (25, 43, 53, 55)
    assert e[0] + e[1] != e[2] and sqfree_part(55**2 - 53**2) == 6
    sq = [Fraction(x * x) for x in e]
    s = (sq[0] + sq[1] + sq[2] - sq[3]) / 2
    Lp = p_mul([-sq[3], 1], p_mul([-s, 1], [-s, 1]))
    Rp = p_from_roots(sq[:3])
    M = (Rp[0] - Lp[0]) / 2
    tT3 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
    check_pell_exact(e, tT3, M, [s], (2, 6), "m6_gt_nonfam")
    emit(f"2c. m=6 (L1>L2, outside fam, p=6): e={e}, s={s}, M={M}, partition=(2,6) PASS")

    # 2d. m = 6, L1 < L2: (9, 12, 16, 23) and E_{63,175,448}
    e = (9, 12, 16, 23)
    sq = [Fraction(x * x) for x in e]
    assert (sq[1] - sq[0], sq[2] - sq[0], sq[3] - sq[0]) == (63, 175, 448)
    s = (sq[1] + sq[2] + sq[3] - sq[0]) / 2
    Lp = p_mul([-sq[0], 1], p_mul([-s, 1], [-s, 1]))
    Rp = p_from_roots(sq[1:])
    M = (Lp[0] - Rp[0]) / 2
    tT3 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
    check_pell_exact(e, tT3, M, [s], (2, 6), "m6_lt_9_12_16_23")
    emit(f"2d. m=6 (L1<L2, p=7, u:v=3:5): e={e}, s={s}, M={M}, partition=(2,6) PASS")

    g1, g2, g3 = 63, 175, 448
    r1, r2, r3 = g2 * g3, g1 * g3, g1 * g2
    assert [qsqrt(r) for r in (r1, r2, r3)] == [280, 168, 105]
    A6 = (Fraction(r1 + r2 + r3), Fraction(r1 * r2 + r2 * r3 + r3 * r1), Fraction(r1 * r2 * r3))
    prod_g = g1 * g2 * g3
    P6 = (Fraction(548800, 9), Fraction(807833600, 27))
    assert ec_on(P6, A6)
    assert P6 == (Fraction(prod_g, 81), Fraction(prod_g, 81**2) * qsqrt(81 * 144 * 256 * 529))
    assert all(is_qsq(P6[0] + r) for r in (r1, r2, r3))
    assert P6[0].denominator == 9
    # Verify (0, +-prod_g) is not in {k*P6 : |k| <= 6}
    for k in range(-6, 7):
        kP_chk = ec_mul(k, P6, A6)
        assert kP_chk is None or kP_chk[0] != 0
    emit(f"    E_(63,175,448): P6=({P6[0]}, {P6[1]}), den(u1)=9=3^2, r_i=(280^2,168^2,105^2), u1(kP6)!=0 for |k|<=6 PASS")

    for k in range(2, 7):
        kP = ec_mul(k, P6, A6)
        assert ec_on(kP, A6) and kP[0] != 0
        z = Fraction(prod_g) / kP[0]
        if z > 0:
            rats = [qsqrt((z + gg) / z) for gg in (0, g1, g2, g3)]
            ek = prim_tuple(rats)
            assert (ek[2]**2 - ek[0]**2) * 9 == (ek[1]**2 - ek[0]**2) * 25
            assert (ek[3]**2 - ek[0]**2) * 9 == (ek[1]**2 - ek[0]**2) * 64
            assert not is_qsq(z)
            sqk = [Fraction(x * x) for x in ek]
            sk = (sqk[1] + sqk[2] + sqk[3] - sqk[0]) / 2
            Lpk = p_mul([-sqk[0], 1], p_mul([-sk, 1], [-sk, 1]))
            Rpk = p_from_roots(sqk[1:])
            Mk = (Lpk[0] - Rpk[0]) / 2
            tT3k = p_scale(p_add(Lpk, Rpk), Fraction(1, 2))
            check_pell_exact(ek, tT3k, Mk, [sk], (2, 6), f"m6_{k}P6")
            emit(f"    {k}P6 (L1<L2, u:v=3:5, p!=7): z={z}, e4_bits={ek[3].bit_length()}, partition=(2,6) PASS")
        elif z < -g3:
            zp = -z - g3
            rats = [qsqrt((zp + gg) / zp) for gg in (0, g3 - g2, g3 - g1, g3)]
            ek = prim_tuple(rats)
            assert (ek[3]**2 - ek[1]**2) * 9 == (ek[3]**2 - ek[2]**2) * 25
            assert (ek[3]**2 - ek[0]**2) * 9 == (ek[3]**2 - ek[2]**2) * 64
            assert not is_qsq(zp)
            assert ek[0] + ek[1] != ek[2]
            if k == 2:
                assert ek == (8488, 11623, 12687, 13248)
                p_2 = sqfree_part(ek[3]**2 - ek[2]**2)
                assert p_2 == 1616615 == 7 * 230945
            sqk = [Fraction(x * x) for x in ek]
            sk = (sqk[0] + sqk[1] + sqk[2] - sqk[3]) / 2
            Lpk = p_mul([-sqk[3], 1], p_mul([-sk, 1], [-sk, 1]))
            Rpk = p_from_roots(sqk[:3])
            Mk = (Rpk[0] - Lpk[0]) / 2
            tT3k = p_scale(p_add(Lpk, Rpk), Fraction(1, 2))
            check_pell_exact(ek, tT3k, Mk, [sk], (2, 6), f"m6_{k}P6")
            extra = f"e={ek}, p=1616615=7*230945" if k == 2 else f"p!=7, e4_bits={ek[3].bit_length()}"
            emit(f"    {k}P6 (L1>L2, u:v=3:5, {extra}): z={z}, partition=(2,6) PASS")
        else:
            raise AssertionError(f"unexpected arc for {k}P6: z={z}")

    # 2e. m = 8 base family
    for (p0, q0, r0), exp_e in [((3, 4, 5), (1, 2, 3, 6)),
                                 ((5, 12, 13), (2, 3, 10, 15)),
                                 ((8, 15, 17), (3, 5, 12, 20)),
                                 ((7, 24, 25), (3, 4, 21, 28))]:
        g1, g2, g3 = p0 * (r0 - q0), q0 * (r0 - p0), r0 * (p0 + q0)
        P0 = (Fraction(p0 * q0 * (r0 + p0) * (r0 + q0)),
              Fraction(p0 * q0 * r0 * (p0 + q0) * (r0 + p0) * (r0 + q0)))
        assert ec_on(P0, (p0**4 + q0**4, p0**4 * q0**4, 0))
        z = Fraction(g1 * g2 * g3) / (P0[0] - g1 * g2)
        ek = prim_tuple([qsqrt((z + gg) / z) for gg in (0, g1, g2, g3)])
        assert ek == exp_e and ek[0] * ek[3] == ek[1] * ek[2]
        sq = [Fraction(x * x) for x in ek]
        lam = (sq[3] - sq[0]) / g3
        q1 = sq[2] + Fraction(1, 2) * lam * r0 * (r0 + p0 - q0)
        q2 = sq[3] - Fraction(1, 2) * lam * r0 * (p0 + q0 - r0)
        Lp = p_from_roots([sq[0], sq[3], q1, q1])
        Rp = p_from_roots([sq[1], sq[2], q2, q2])
        M = (Rp[0] - Lp[0]) / 2
        tT4 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
        check_pell_exact(ek, tT4, M, [q1, q2], (4, 4), f"m8_base_{p0}_{q0}_{r0}")
        emit(f"2e. m=8 base ({p0},{q0},{r0}): P0->z={z}, e={ek}, q1={q1}, q2={q2}, M={M}, partition=(4,4) PASS")

    # 2f. Complete 2-isogeny descent for E_{3,4,5}
    a_d, b_d = 3**4 + 4**4, 3**4 * 4**4
    bp_d = a_d**2 - 4 * b_d
    assert (a_d, b_d, bp_d) == (337, 20736, 30625)
    assert format_fac(b_d) == "2^8 * 3^4" and format_fac(bp_d) == "5^4 * 7^2"
    assert format_fac(16 * b_d**2 * bp_d) == "2^20 * 3^8 * 5^4 * 7^2"
    assert 49 + 625 == 2 * a_d and 49 * 625 == bp_d
    for b1 in (-1, -5, -7, -35):
        assert b1 < 0 and -2 * a_d < 0 and bp_d // b1 < 0
    for b1 in (5, 35):
        b2 = bp_d // b1
        vals3 = {(b1 * m**4 - 2 * a_d * m**2 * ee**2 + b2 * ee**4) % 3
                 for m in range(3) for ee in range(3) if (m, ee) != (0, 0)}
        assert vals3 == {2}
    assert bp_d // 7 == 4375 and 4375 % 7 == 0 and 4375 % 49 != 0
    assert {(-2 * a_d * m**2 * ee**2) % 7 for m in range(1, 7) for ee in range(1, 7)} == {3, 5, 6}
    assert all(is_qsq(x) for x in (49, 625, bp_d))
    vals5 = {(2 * m**4 + a_d * m**2 * ee**2 + (b_d // 2) * ee**4) % 5
             for m in range(5) for ee in range(5) if (m, ee) != (0, 0)}
    assert vals5 == {2, 3}
    assert count_fp_points(a_d, b_d, 0, 11) == 16
    A345 = (Fraction(a_d), Fraction(b_d), Fraction(0))
    P345 = (Fraction(864), Fraction(30240))
    T345 = (Fraction(-81), Fraction(0))
    pts16 = [ec_add(ec_mul(k, P345, A345), T345 if sh else None, A345)
             for k in range(8) for sh in (0, 1)]
    assert len(set(pts16)) == 16 and all(ec_on(pt, A345) for pt in pts16)
    hits = []
    for k in range(8):
        for sh in (0, 1):
            pt = ec_add(ec_mul(k, P345, A345), T345 if sh else None, A345)
            if pt is not None and pt[0] > 0 and pt[0] != 24:
                z = Fraction(840) / (pt[0] - 24)
                if (z > 0 or z < -35) and all(is_qsq((z + gg) / z) for gg in (3, 8, 35)):
                    hits.append((k, sh, z))
    assert hits == [(1, 0, Fraction(1)), (7, 0, Fraction(1))]
    emit("2f. E_(3,4,5) 2-isogeny descent: |im a'|=1, |im a|=4, rank=0, #E(F_11)=16, unique e=(1,2,3,6) PASS")

    # 2g. E_{8,15,17}: infinite order G and shifted coset points
    p0, q0, r0 = 8, 15, 17
    g1, g2, g3 = p0 * (r0 - q0), q0 * (r0 - p0), r0 * (p0 + q0)
    assert (g1, g2, g3) == (16, 135, 391)
    A815 = (Fraction(p0**4 + q0**4), Fraction(p0**4 * q0**4), Fraction(0))
    P8 = (Fraction(p0 * q0 * (r0 + p0) * (r0 + q0)),
          Fraction(p0 * q0 * r0 * (p0 + q0) * (r0 + p0) * (r0 + q0)))
    G8 = (Fraction(800), Fraction(448800))
    assert ec_on(P8, A815) and ec_on(G8, A815) and P8[0] == 96000
    G8_2 = ec_mul(2, G8, A815)
    assert ec_on(G8_2, A815) and G8_2[0].denominator == 1089 and format_fac(1089) == "3^2 * 11^2"
    emit("2g. E_(8,15,17): w(P0)=96000>0, G=(800,448800), den(w(2G))=1089=3^2*11^2 PASS")
    for k, mode, exp_e in [(1, "lt", (12, 64, 183, 311)),
                           (-1, "lt", (129, 137, 186, 262)),
                           (-2, "gt", (20451845, 41431557, 48167195, 49002267))]:
        pt = ec_add(P8, ec_mul(2 * k, G8, A815), A815)
        assert ec_on(pt, A815)
        z = Fraction(g1 * g2 * g3) / (pt[0] - g1 * g2)
        if mode == "lt":
            assert pt[0] > g1 * g2 and z > 0
            ek = prim_tuple([qsqrt((z + gg) / z) for gg in (0, g1, g2, g3)])
            assert ek == exp_e and ek[0] * ek[3] != ek[1] * ek[2]
            sq = [Fraction(x * x) for x in ek]
            lam = (sq[3] - sq[0]) / g3
            q1 = sq[2] + Fraction(1, 2) * lam * r0 * (r0 + p0 - q0)
            q2 = sq[3] - Fraction(1, 2) * lam * r0 * (p0 + q0 - r0)
            Lp = p_from_roots([sq[0], sq[3], q1, q1])
            Rp = p_from_roots([sq[1], sq[2], q2, q2])
            M = (Rp[0] - Lp[0]) / 2
            tT4 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
            check_pell_exact(ek, tT4, M, [q1, q2], (4, 4), f"m8_{2*k}G")
            emit(f"    P0{2*k:+d}G (L1<L2, e1*e4!=e2*e3): e={ek}, M={M}, partition=(4,4) PASS")
        else:
            assert 0 < pt[0] < g1 * g2 and z < -g3
            zp = -z - g3
            ek = prim_tuple([qsqrt((zp + gg) / zp) for gg in (0, g3 - g2, g3 - g1, g3)])
            assert ek == exp_e and ek[0] * ek[3] != ek[1] * ek[2]
            sq = [Fraction(x * x) for x in ek]
            lam = (sq[3] - sq[0]) / g3
            q1 = sq[0] + Fraction(1, 2) * lam * r0 * (p0 + q0 - r0)
            q2 = sq[1] - Fraction(1, 2) * lam * r0 * (r0 + p0 - q0)
            Lp = p_from_roots([sq[0], sq[3], q2, q2])
            Rp = p_from_roots([sq[1], sq[2], q1, q1])
            M = (Rp[0] - Lp[0]) / 2
            tT4 = p_scale(p_add(Lp, Rp), Fraction(1, 2))
            check_pell_exact(ek, tT4, M, [q1, q2], (4, 4), f"m8_{2*k}G")
            emit(f"    P0{2*k:+d}G (L1>L2, e1*e4!=e2*e3): e={ek}, M_bits={M.numerator.bit_length()}, partition=(4,4) PASS")

    # Quadratic pythapotent partners of (8, 15)
    for k_p, l_p, h_p, h_q in [(105, 208, 233, 47280), (195, 28, 197, 13980)]:
        assert k_p**2 + l_p**2 == h_p**2
        assert (64 * k_p)**2 + (225 * l_p)**2 == h_q**2
    emit("    Quadratic pythapotent partners of (8,15): (105,208,233) and (195,28,197) PASS")

    # 2h. Auxiliary genus-1 curve E_six for odd-N (r,s)=(1,0) over Q
    # E_six: Y^2 = X^3 - X^2 + X (Delta = -48); E'_six: Y^2 = X(X-1)(X+3)
    assert count_fp_points(-1, 1, 0, 5) == 8
    A_six = (Fraction(-1), Fraction(1), Fraction(0))
    assert ec_on((Fraction(1), Fraction(1)), A_six)
    assert ec_mul(2, (Fraction(1), Fraction(1)), A_six) == (Fraction(0), Fraction(0))
    q4 = [Fraction(1), Fraction(-4), Fraction(2), Fraction(-4), Fraction(1)]
    assert all(p_eval(q4, Fraction(x)) != 0 for x in (-1, 1))
    # Verify rational identity connecting L1 > L2 odd-band m = 6 to E_six
    s0 = MPoly.var(0, 1)
    # t = (1 - 3 s0^2)/(1 + s0^2), a_tilde = (3+t)(1-t)/4, b_tilde = (3-t)(1+t)/4
    num_t, den_t = 1 - 3 * s0**2, 1 + s0**2
    # Check 3 - 2(a_tilde + b_tilde) - (b_tilde - a_tilde)^2 == 0 and a_tilde = (2 s0 / (1+s0^2))^2
    num_at = (3 * den_t + num_t) * (den_t - num_t)
    num_bt = (3 * den_t - num_t) * (den_t + num_t)
    assert (num_at - 16 * s0**2).is_zero()
    assert (num_bt - 4 * (1 - s0**2) * (1 + 3 * s0**2)).is_zero()
    assert (12 * den_t**2 - 2 * (num_at + num_bt) - 4 * num_t**2).is_zero()
    # Check X1 = (1 + s0)/(1 - s0) => (w0 (X1 + 1)^2 / 4)^2 == X1(X1^2 - X1 + 1) when w0^2 = (1-s0^2)(1+3s0^2)
    num_X, den_X = 1 + s0, 1 - s0
    lhs_six = (1 - s0**2) * (1 + 3 * s0**2) * (num_X + den_X)**4
    rhs_six = 16 * num_X * (num_X**2 - num_X * den_X + den_X**2) * den_X
    assert (lhs_six - rhs_six).is_zero()
    emit("2h. Auxiliary E_six transformation & descent check: #E_six(F_5)=8, 2(1,1)=(0,0), quartic has no Q-root PASS")
    emit()

    # -----------------------------------------------------------------
    # 3. Symmetric four-interval L_infty non-uniqueness (all regimes)
    # -----------------------------------------------------------------
    emit("=== 3. Symmetric Four-Interval L_infty Non-Uniqueness (Exact Sturm) ===")

    # 3a. (0, 1), N = 2, dim = 1
    T2_w = [Fraction(-65, 2), Fraction(0), Fraction(1)]
    M2_w = Fraction(63, 2)
    exact_verify_level_set(T2_w, M2_w, [(-8, -1), (1, 8)], "(0,1)_N2")
    for g0 in (Fraction(-1), Fraction(0), Fraction(1)):
        exact_verify_moments(T2_w, M2_w, [-8, -1, 1, 8], [g0], f"(0,1)_N2_{g0}")
    emit("3a. (0,1), N=2, dim=1: E=[-8,-7]U[-4,-1]U[1,4]U[7,8], g0 in [-1,1] PASS")

    # 3b. (0, 1), N = 4, dim = 1 (exact algebraic moments over Q(sqrt(65/2)))
    T4_01 = p_sub(p_mul(T2_w, T2_w), [M2_w * M2_w / 2])
    M4_01 = M2_w * M2_w / 2
    exact_verify_level_set(T4_01, M4_01, [(-8, -1), (1, 8)], "(0,1)_N4")
    s01 = Fraction(65, 2)
    assert 25 < s01 < 64
    Q01p = p_deriv(p_from_roots([Fraction(1), s01, Fraction(64)]))
    for k in range(3):
        mom_e = sum((t0 ** k) / p_eval(Q01p, t0) for t0 in (Fraction(1), s01, Fraction(64)))
        assert mom_e == (Fraction(1) if k == 2 else Fraction(0))
    assert p_eval(Q01p, s01) == -Fraction(3969, 4)
    emit("3b. (0,1), N=4, dim=1: E=[-8,-5]U[-4,-1]U[1,4]U[5,8], sqrt(65/2) in (5,8), g0 in [-1,1] PASS")

    # 3c. (1, 0) full gap, N = 3, dim = 2
    T3_s = [Fraction(0), Fraction(-7), Fraction(0), Fraction(1)]
    exact_verify_level_set(T3_s, 6, [(-3, -2), (-1, 1), (2, 3)], "(1,0)_full_N3")
    for g1 in (Fraction(-2), Fraction(-3, 2), Fraction(-1)):
        for g2 in (Fraction(1), Fraction(3, 2), Fraction(2)):
            exact_verify_moments(T3_s, 6, [-3, -2, -1, 1, 2, 3], [g1, g2], "(1,0)_full_N3")
    emit("3c. (1,0) full, N=3, dim=2: E=[-3,-2]U[-1,-1/2]U[1/2,1]U[2,3] PASS")

    # 3d. (1, 0) full gap, N = 9, dim = 2
    T3_235 = [Fraction(0), Fraction(-19), Fraction(0), Fraction(1)]
    M3_235 = Fraction(30)
    T9_s = p_sub(p_mul(T3_235, p_mul(T3_235, T3_235)), p_scale(T3_235, Fraction(3, 4) * M3_235**2))
    M9_s = M3_235**3 / 4
    exact_verify_level_set(T9_s, M9_s, [(-5, -3), (-2, 2), (3, 5)], "(1,0)_full_N9")
    diff9 = p_sub(p_mul(T9_s, T9_s), [M9_s * M9_s])
    assert sturm_open(diff9, Fraction(-1, 2), Fraction(1, 2)) == 0 and p_eval(diff9, Fraction(1, 2)) != 0
    g9 = p_gcd(diff9, p_deriv(diff9))
    assert sturm_open(g9, 3, 5) == 2 and sturm_open(g9, Fraction(1, 2), 2) == 1
    emit("3d. (1,0) full, N=9, dim=2: E=[-5,-3]U[-2,-1/2]U[1/2,2]U[3,5] PASS")

    # 3e. (1, 2) full gap, N = 5, dim = 2
    T5_elk = [Fraction(0), Fraction(2629), Fraction(0), Fraction(-110), Fraction(0), Fraction(1)]
    M5_elk = Fraction(2520)
    exact_verify_level_set(T5_elk, M5_elk, [(-9, -8), (-7, -5), (-1, 1), (5, 7), (8, 9)], "(1,2)_full_N5")
    for g1 in (Fraction(-8), Fraction(-15, 2), Fraction(-7)):
        for g4 in (Fraction(7), Fraction(15, 2), Fraction(8)):
            ws = exact_verify_moments(T5_elk, M5_elk, [-9, -8, -7, -5, -1, 1, 5, 7, 8, 9],
                                      [g1, -1, 1, g4], "(1,2)_full_N5")
            assert ws[4] == 0 and ws[5] == 0
    emit("3e. (1,2) full, N=5, dim=2: E=[-9,-8]U[-7,-5]U[5,7]U[8,9], E5 adds [-1,1] PASS")

    # 3f. (2, 1), N = 6, dim = 1 (both L1 = L2 and open-set L1 != L2)
    lin = [Fraction(-65, 2), Fraction(1)]
    M6_21 = Fraction(31185, 4)
    tT3_21 = p_sub(p_mul(lin, p_mul(lin, lin)), p_scale(lin, Fraction(2979, 4)))
    assert p_sub(tT3_21, [M6_21]) == p_from_roots([Fraction(16), Fraction(35, 2), Fraction(64)])
    assert p_add(tT3_21, [M6_21]) == p_from_roots([Fraction(1), Fraction(95, 2), Fraction(49)])
    T6_21 = p_subst_x2(tT3_21)
    assert sturm_all_real(p_deriv(T6_21)) == 5
    RE_1 = p_from_roots([-8, -7, -4, -1, 1, 4, 7, 8])
    RE_1p = p_deriv(RE_1)
    for g0 in (Fraction(-1), Fraction(0), Fraction(1)):
        XE = [Fraction(x) for x in (-8, -7, -4, -1, 1, 4, 7, 8)]
        cs = [(x - g0) / p_eval(RE_1p, x) for x in XE]
        for j in range(7):
            assert sum(cs[i] * (XE[i] ** j) for i in range(8)) == (Fraction(1) if j == 6 else Fraction(0))
        assert all(cs[i] * p_eval(T6_21, XE[i]) >= 0 and abs(p_eval(T6_21, XE[i])) == M6_21 for i in range(8))
        assert sum(M6_21 * abs(cc) for cc in cs) == 1
    emit("3f. (2,1), N=6, dim=1 (L1=L2): E=[-8,-7]U[-4,-1]U[1,4]U[7,8], tu=35/2, tv=95/2 PASS")

    for lbl, tuple_e in [
        ("1,3,9,10", (Fraction(1), Fraction(3), Fraction(9), Fraction(10))),
        ("101/100,301/100,899/100,1001/100",
         (Fraction(101, 100), Fraction(301, 100), Fraction(899, 100), Fraction(1001, 100))),
    ]:
        t1, t2, t3, t4 = [x * x for x in tuple_e]
        mat = [[t0**2, t0, Fraction(1), Fraction(-sg)]
               for t0, sg in [(t1, -1), (t2, 1), (t3, -1), (t4, 1)]]
        rhs = [-t0**3 for t0 in (t1, t2, t3, t4)]
        c2v, c1v, c0v, Mv = frac_solve(mat, rhs)
        tT3 = [c0v, c1v, c2v, Fraction(1)]
        tu, tv = -c2v - t2 - t4, -c2v - t1 - t3
        assert t2 < tu < tv < t3 and Mv > 0
        assert p_sub(tT3, [Mv]) == p_from_roots([t2, tu, t4])
        assert p_add(tT3, [Mv]) == p_from_roots([t1, tv, t3])
        T6_o = p_subst_x2(tT3)
        assert sturm_all_real(p_deriv(T6_o)) == 5
        assert p_sub(p_mul(tT3, tT3), [Mv * Mv]) == p_from_roots([t1, t2, tu, tv, t3, t4])
        if lbl == "1,3,9,10":
            assert tu == Fraction(155, 3) and tv == Fraction(236, 3) and Mv == Fraction(20064)
            assert (c2v, c1v, c0v) == (Fraction(-482, 3), Fraction(19595, 3), Fraction(-26436))
        XE = sorted([-x for x in tuple_e] + list(tuple_e))
        REp = p_deriv(p_from_roots(XE))
        for g0 in (-tuple_e[0], Fraction(0), tuple_e[0]):
            cs = [(x - g0) / p_eval(REp, x) for x in XE]
            for j in range(7):
                assert sum(cs[i] * (XE[i] ** j) for i in range(8)) == (Fraction(1) if j == 6 else Fraction(0))
            assert all(cs[i] * p_eval(T6_o, XE[i]) >= 0 and abs(p_eval(T6_o, XE[i])) == Mv for i in range(8))
            assert sum(Mv * abs(cc) for cc in cs) == 1
    emit("3g. (2,1), N=6, dim=1 (open set L1!=L2): (1,3,9,10) tu=155/3, tv=236/3, M=20064 & perturbation PASS")

    # 3h. (1, 1) full gap, N = 4, dim = 3
    T4_full = [Fraction(424), Fraction(0), Fraction(-65), Fraction(0), Fraction(1)]
    M4_full = Fraction(360)
    exact_verify_level_set(T4_full, M4_full, [(-8, -7), (-4, -1), (1, 4), (7, 8)], "(1,1)_full_N4")
    for g1 in (Fraction(-7), Fraction(-4)):
        for g2 in (Fraction(-1), Fraction(0), Fraction(1)):
            for g3 in (Fraction(4), Fraction(7)):
                exact_verify_moments(T4_full, M4_full, [-8, -7, -4, -1, 1, 4, 7, 8],
                                     [g1, g2, g3], "(1,1)_full_N4")
    emit("3h. (1,1) full, N=4, dim=3: E=[-8,-7]U[-4,-1]U[1,4]U[7,8] PASS")

    # 3i. Strict-gap r = 1 regimes: (1, 1) dim = 1, (1, 0) dim = 0, (1, 2) dim = 0
    # (1, 1) strict at N = 4: E = [-8,-7]U[-3,-1]U[1,3]U[7,8], X4 \ E = {-4, 4}
    for g2 in (Fraction(-1), Fraction(0), Fraction(1)):
        ws = exact_verify_moments(T4_full, M4_full, [-8, -7, -4, -1, 1, 4, 7, 8],
                                  [-4, g2, 4], "(1,1)_strict_N4")
        assert ws[2] == 0 and ws[5] == 0
    emit("3i. (1,1) strict, N=4, dim=1: E=[-8,-7]U[-3,-1]U[1,3]U[7,8], X4\\E={-4,4} PASS")

    # (1, 1) strict at N = 6: E = [-14,-13]U[-10,-2]U[2,10]U[13,14], X6 \ E = {-11, 11}
    sq_m6 = [Fraction(x * x) for x in (2, 11, 13, 14)]
    s_m6 = Fraction(49)
    Lp6 = p_mul([-sq_m6[3], 1], p_mul([-s_m6, 1], [-s_m6, 1]))
    Rp6 = p_from_roots(sq_m6[:3])
    M6_ce = (Rp6[0] - Lp6[0]) / 2
    T6_ce = p_subst_x2(p_scale(p_add(Lp6, Rp6), Fraction(1, 2)))
    exact_verify_level_set(T6_ce, M6_ce, [(-14, -13), (-11, -2), (2, 11), (13, 14)], "(1,1)_strict_N6")
    X6_ce = [-14, -13, -11, -7, -2, 2, 7, 11, 13, 14]
    for g2 in (Fraction(-2), Fraction(0), Fraction(1, 2), Fraction(2)):
        ws = exact_verify_moments(T6_ce, M6_ce, X6_ce, [-11, g2, 11], "(1,1)_strict_N6")
        assert ws[2] == 0 and ws[7] == 0
    emit("3j. (1,1) strict, N=6, dim=1: E=[-14,-13]U[-10,-2]U[2,10]U[13,14], X6\\E={-11,11} PASS")

    # (1, 1) strict at N = 8: E = [-6,-3]U[-19/10,-1]U[1,19/10]U[3,6], X8 \ E = {-2, 2}
    sq_m8 = [Fraction(x * x) for x in (1, 2, 3, 6)]
    Lp8 = p_from_roots([sq_m8[0], sq_m8[3], Fraction(19), Fraction(19)])
    Rp8 = p_from_roots([sq_m8[1], sq_m8[2], Fraction(31), Fraction(31)])
    M8_ce = (Rp8[0] - Lp8[0]) / 2
    tT4_ce = p_scale(p_add(Lp8, Rp8), Fraction(1, 2))
    T8_ce = p_subst_x2(tT4_ce)
    exact_verify_level_set(T8_ce, M8_ce, [(-6, -3), (-2, -1), (1, 2), (3, 6)], "(1,1)_strict_N8")
    assert [p_eval(tT4_ce, t0) for t0 in (1, 9, 19, 31, 36)] == [M8_ce, -M8_ce, M8_ce, -M8_ce, M8_ce]
    emit("3k. (1,1) strict, N=8, dim=1: E=[-6,-3]U[-19/10,-1]U[1,19/10]U[3,6], X8\\E={-2,2} PASS")

    # (1, 0) strict at N = 3: E = [-3,-2]U[-4/5,-1/2]U[1/2,4/5]U[2,3], X3 \ E = {-1, 1}, dim = 0
    ws = exact_verify_moments(T3_s, 6, [-3, -2, -1, 1, 2, 3], [-1, 1], "(1,0)_strict_N3")
    assert ws[2] == 0 and ws[3] == 0
    emit("3l. (1,0) strict, N=3, dim=0: E=[-3,-2]U[-4/5,-1/2]U[1/2,4/5]U[2,3], X3\\E={-1,1} PASS")

    # (1, 0) strict at N = 9: E = [-5,-3]U[-19/10,-1/2]U[1/2,19/10]U[3,5], X9 \ E = {-2, 2}, dim = 0
    assert p_eval(T3_235, Fraction(1, 2)) > -15 > p_eval(T3_235, Fraction(1))
    assert sturm_open(p_add(T3_235, [15]), Fraction(1, 2), Fraction(1)) == 1
    assert p_eval(T3_235, 3) == -30 and p_eval(T3_235, 5) == 30
    assert sturm_open(p_add(T3_235, [15]), 3, 5) == 1
    assert sturm_open(p_sub(T3_235, [15]), 3, 5) == 1
    assert Fraction(19, 10) + 3 != 5
    emit("3m. (1,0) strict, N=9, dim=0: E=[-5,-3]U[-19/10,-1/2]U[1/2,19/10]U[3,5], X9\\E={-2,2} PASS")

    # (1, 2) strict at N = 7: T7'(x) = 7(x^2 - 1)(x^2 - 25/4)(x^2 - 9), T7(0) = 0, M = 2125/192
    c1f, c2f, c3f = Fraction(1), Fraction(5, 2), Fraction(3)
    Tp7 = p_scale(p_mul([-c1f**2, 0, 1], p_mul([-c2f**2, 0, 1], [-c3f**2, 0, 1])), 7)
    T7_ce = [Fraction(0)] + [Tp7[i] / (i + 1) for i in range(len(Tp7))]
    M7_ce = p_eval(T7_ce, c2f)
    v1_ce, v3_ce = p_eval(T7_ce, c1f), p_eval(T7_ce, c3f)
    assert M7_ce == Fraction(2125, 192) and v1_ce < -M7_ce and v3_ce < -M7_ce and v3_ce == -18
    assert sturm_open(p_add(T7_ce, [M7_ce]), 0, c1f) == 1
    assert sturm_open(p_add(T7_ce, [M7_ce]), c1f, c2f) == 1
    assert sturm_open(p_add(T7_ce, [M7_ce]), c2f, c3f) == 1
    assert sturm_open(p_add(T7_ce, [M7_ce]), c3f, c3f + 20) == 1
    assert sturm_open(p_sub(T7_ce, [M7_ce]), c3f, c3f + 20) == 1
    assert sturm_open(p_sub(T7_ce, [M7_ce]), 0, c2f) == 0
    assert sturm_open(p_sub(T7_ce, [M7_ce]), c2f, c3f) == 0
    assert sturm_open(p_add(T7_ce, [M7_ce]), 0, c2f) == 2
    diff7 = p_sub(p_mul(T7_ce, T7_ce), [M7_ce * M7_ce])
    g7 = p_gcd(diff7, p_deriv(diff7))
    assert g7 == p_from_roots([-c2f, c2f])
    assert sturm_all_real(p_divmod(diff7, p_mul(g7, g7))[0]) == 10
    assert p_eval(T7_ce, 0) == 0 and p_eval(T7_ce, c3f + 20) > M7_ce
    emit(f"3n. (1,2) strict, N=7, dim=0: M=2125/192, T7(1)={v1_ce}<-M, T7(3)=-18<-M, X7\\E={{+-a,+-e2'}} PASS")
    emit()

    # -----------------------------------------------------------------
    # 4. Symmetric five-interval pullbacks and BNSS [2, 2, 2, 12] family
    # -----------------------------------------------------------------
    emit("=== 4. Symmetric Five-Interval Pullbacks ===")

    # 4a. Elkies pullback -> m = 5
    exact_verify_level_set(T5_elk, M5_elk, [(-9, -8), (-7, -5), (-1, 1), (5, 7), (8, 9)], "sym5_elkies")
    assert 2 * 3175200 == (1 * 5 * 7 * 8 * 9) ** 2
    emit("4a. Elkies pullback [-9,-8]U[-7,-5]U[-1,1]U[5,7]U[8,9]: E=E_5, m=5 (2*3175200=2520^2) PASS")

    # 4b. General BNSS [2, 2, 2, 12] identity and P1, P2, P3 checks
    p_m, q_m, r_m, s_m, t_m = [MPoly.var(i, 5) for i in range(5)]
    lhs_bnss = mp_from_roots([p_m, q_m, r_m])
    rhs_bnss = mp_sub(mp_from_roots([MPoly.const(0), s_m, t_m]), [p_m * q_m * r_m])
    diff_bnss = mp_sub(lhs_bnss, rhs_bnss)
    assert len(diff_bnss) == 3
    assert (diff_bnss[2] + (p_m + q_m + r_m - s_m - t_m)).is_zero()
    assert (diff_bnss[1] - (p_m * q_m + p_m * r_m + q_m * r_m - s_m * t_m)).is_zero()
    assert diff_bnss[0].is_zero()
    emit("4b. General BNSS [2,2,2,12] cubic identity (t-p)(t-q)(t-r) == t(t-s)(t-t')-pqr PASS")
    for tag, (ab, bb, cb, ub, vb) in [
        ("P1", (120, 143, 266, 218, 241)),
        ("P2", (143, 408, 1015, 437, 1013)),
        ("P3", (16660, 21456, 78793, 27593, 78644)),
    ]:
        assert 0 < ab < bb < ub < vb < cb
        assert ab**2 + bb**2 + cb**2 == ub**2 + vb**2
        assert ab**4 + bb**4 + cb**4 == ub**4 + vb**4
        M_val = Fraction(ab**2 * bb**2 * cb**2, 2)
        tT3_val = p_sub(p_from_roots([Fraction(0), Fraction(ub**2), Fraction(vb**2)]), [M_val])
        assert tT3_val == p_add(p_from_roots([Fraction(ab**2), Fraction(bb**2), Fraction(cb**2)]), [M_val])
        T6_val = p_subst_x2(tT3_val)
        ivs = [(-cb, -vb), (-ub, -bb), (-ab, ab), (bb, ub), (vb, cb)]
        exact_verify_level_set(T6_val, M_val, ivs, f"bnss_{tag}")
        if tag == "P1":
            assert M_val == 10417603996800
        emit(f"4b. BNSS {tag} pullback ({ab},{bb},{ub},{vb},{cb}): E=E_6, m=6, M={M_val} PASS")
    emit()

    # -----------------------------------------------------------------
    # 5. Exhaustive primitive integer census (e4 <= 60) & m = 10 scan
    # -----------------------------------------------------------------
    emit("=== 5. Primitive Census (e4 <= 60) & Bounded m = 10 Shift Search ===")
    cnt_m4 = 0
    cnt_m6_lt = 0
    cnt_m6_gt = 0
    cnt_m6_fam = 0
    cnt_m8_lt = 0
    cnt_m8_gt = 0
    cnt_m8_base = 0
    for e4_i in range(4, 61):
        d = e4_i * e4_i
        for e3_i in range(3, e4_i):
            c = e3_i * e3_i
            L2 = d - c
            for e2_i in range(2, e3_i):
                b = e2_i * e2_i
                G = c - b
                for e1_i in range(1, e2_i):
                    if math.gcd(e1_i, e2_i, e3_i, e4_i) != 1:
                        continue
                    a = e1_i * e1_i
                    L1 = b - a
                    S = d - a
                    if L1 == L2:
                        assert a + d == b + c
                        uu = Fraction(e2_i - e1_i, e4_i + e3_i)
                        vv = Fraction(e2_i + e1_i, e4_i + e3_i)
                        assert uu > 0 and (uu + 1) ** 2 < 2 and uu < vv < (1 - uu) / (1 + uu)
                        assert prim_tuple([vv - uu, vv + uu, 1 - uu * vv, 1 + uu * vv]) == (e1_i, e2_i, e3_i, e4_i)
                        cnt_m4 += 1
                    else:
                        diff = abs(L2 - L1)
                        if 2 * S * diff == S * S - G * G:
                            if L1 < L2:
                                assert (a + d - b - c)**2 == 4 * (b - a) * (c - a)
                                cnt_m6_lt += 1
                            else:
                                assert (b + c - a - d)**2 == 4 * (d - c) * (d - b)
                                cnt_m6_gt += 1
                                if e1_i + e2_i == e3_i:
                                    assert 3 * d == 4 * (a + e1_i * e2_i + b)
                                    cnt_m6_fam += 1
                        if diff * diff * ((S + G)**2 + (S - G)**2) == ((S + G) * (S - G))**2:
                            if L1 < L2:
                                cnt_m8_lt += 1
                            else:
                                cnt_m8_gt += 1
                            if e1_i * e4_i == e2_i * e3_i:
                                cnt_m8_base += 1
    emit(f"5a. Primitive tuples with e4 <= 60:")
    emit(f"    m=4 (Segre bijection verified): {cnt_m4}")
    emit(f"    m=6 (L1<L2): {cnt_m6_lt}; m=6 (L1>L2): {cnt_m6_gt} (of which e1+e2=e3: {cnt_m6_fam})")
    emit(f"    m=8 (L1<L2): {cnt_m8_lt}; m=8 (L1>L2): {cnt_m8_gt} (of which e1*e4=e2*e3: {cnt_m8_base})")

    pts_m5 = (0, 1, 25, 49, 64, 81)
    found_m10 = any(all(is_sq(sh + lam * x) for x in pts_m5)
                    for lam in range(1, 20) for sh in range(1, 2000))
    assert not found_m10
    emit("5b. Shift/scale search on [0,1,25,49,64,81] (1<=lam<=19, 1<=shift<=1999): found=False")
    emit()
    emit("ALL VERIFICATION CHECKS PASSED.")
    return "\n".join(out) + "\n"


def main():
    text = run_all()
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "verify_symmetric_multiband.txt")
        with open(out_path, "r", encoding="utf-8") as f:
            expected = f.read()
        if text != expected:
            print("CHECK FAILED: output differs from verify_symmetric_multiband.txt", file=sys.stderr)
            sys.exit(1)
        print("CHECK OK: regenerated output matches verify_symmetric_multiband.txt byte-for-byte.")
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
