#!/usr/bin/env python3
"""Deterministic exact and high-precision verification for the chapter
"Singularity Taxonomy of Differential Operators and Fluctuation Phase
Transitions for Linear Diffusions".

Pure Python 3 standard library, single-threaded, zero randomness.
Replays:
  python3 -B verify_scgf_singularities.py > verify_scgf_singularities.txt
Supports --check to compare regenerated output byte-for-byte against
verify_scgf_singularities.txt.

Checks performed:
  1. Exact w = (1 - 2k)^2 convention and three-way singularity taxonomy:
     - A_3: 3 apparent poles (2 inside [0, w_*]), exact indicial exponents
       (0, 1, 3), zero logarithmic Frobenius obstruction; benign positive
       double root w_1 with symmetric finite-difference smoothness of s(w)
       vs genuine (0, 1/2, 1) regular singularity of L_cent; physical
       oscillatory edge w_* with exponents (0, 1/2, 1) and universal
       square-root constants C_w, C_k; pullback at k = 1/2 (w = 0 ordinary
       in L_cent);
     - A_tac (decoupled normal n = 4): Class 2b tacnode at w_t = -9/56 with
       Y_1 = Y_2 = 7/2 > 0 where all branches remain holomorphic;
     - A_2 (n = 2): benign w = 1/4 singular in L_odd (order 2) and ordinary
       in L_cent (order 1), plus plane Legendre tail constant check.
  2. Uncentered Wronskian sign, corrected odd-n common-denominator formula,
     unconditional Vandermonde infinity-matrix check, Fuchs apparent-degree
     reconstruction (n = 2..7 tridiagonal + dense n = 3, 4 over two primes),
     and A_noapp Galois W(D_3) certification + open-set non-forcing proof.
  3. Non-square-root (beta = 1/4) witnesses, unified Hermitian pencil
     integral cross-check, and boundary-basin preemption:
     - A_tri (pure EP, n = 4, eps = sqrt(2/7)): exact Q_+(Y, 16/9 - delta),
       Q_+(Y, 0), Q_+(Y, 1), discriminant factorization, exact den(L_tri),
       tacnode at w = -8/27, indicial roots at w = 0, 16/9, 256/81,
       60-digit residual L_tri(s)(1) = 0, exact Rellich constant cross-check,
       and Legendre tail I(-sigma);
     - A_BT (G = 0, V = diag(1, 0), n = 2): indicial roots at k = 1 and
       k = -3, exact Q(sqrt(3)) verification that the 4x4 real spinor matrix
       T_1 is a single 4x4 Jordan block (T_1^3 != 0, T_1^4 = 0), and contrast
       cases b = 0 (static) and b = sqrt(3) (oscillatory);
     - Unified Hermitian pencil midpoint quadrature vs algebraic root sum
       for A_BT and mixed (V, G);
     - A_ind (G = 0, indefinite V = diag(1, -1)): k_basin < 0.34 < k_osc,
       Lyapunov identity linking the Riccati covariance to -X_-, refined
       RK4 (dt = 0.0002) finite-time blow-up t_* = 5.016800, below/above
       k_basin Riccati flow dichotomy, and n = 1 current example.
"""

import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import io
import math
import os
import sys

getcontext().prec = 60


# =====================================================================
# Exact polynomial and rational-function arithmetic over Q
# =====================================================================

def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i, x in enumerate(a):
        res[i] += x
    for i, x in enumerate(b):
        res[i] += x
    return poly_trim(res)


def poly_sub(a, b):
    return poly_add(a, [-x for x in b])


def poly_mul(a, b):
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return poly_trim(res)


def poly_deriv(a):
    return poly_trim([Fraction(i) * a[i] for i in range(1, len(a))])


def poly_divmod(a, b):
    a, b = poly_trim(a), poly_trim(b)
    if not b:
        raise ZeroDivisionError
    if len(a) < len(b):
        return [], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    rem = list(a)
    bl = b[-1]
    for i in range(len(a) - len(b), -1, -1):
        coef = rem[i + len(b) - 1] / bl
        q[i] = coef
        if coef:
            for j, bj in enumerate(b):
                rem[i + j] -= coef * bj
    return poly_trim(q), poly_trim(rem)


def poly_eval(a, x):
    acc = Fraction(0) if isinstance(x, Fraction) else 0.0
    for coef in reversed(a):
        acc = acc * x + coef
    return acc


def poly_eval_dec(a, x):
    acc = Decimal(0)
    for coef in reversed(a):
        acc = acc * x + (Decimal(coef.numerator) / Decimal(coef.denominator))
    return acc


def poly_gcd(a, b):
    a, b = poly_trim(a), poly_trim(b)
    while b:
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a:
        lc = a[-1]
        a = [coef / lc for coef in a]
    return a


def poly_prim_int(a):
    a = poly_trim(a)
    if not a:
        return []
    lcm_d = 1
    for coef in a:
        lcm_d = math.lcm(lcm_d, coef.denominator)
    ints = [int(coef * lcm_d) for coef in a]
    g = 0
    for x in ints:
        g = math.gcd(g, abs(x))
    ints = [x // g for x in ints]
    if ints[-1] < 0:
        ints = [-x for x in ints]
    return ints


def poly_monic(a):
    a = poly_trim(a)
    lc = a[-1]
    return [coef / lc for coef in a]


def rf_norm(num, den):
    num, den = poly_trim(num), poly_trim(den)
    if not num:
        return [], [Fraction(1)]
    g = poly_gcd(num, den)
    num, _ = poly_divmod(num, g)
    den, _ = poly_divmod(den, g)
    lc = den[-1]
    return [coef / lc for coef in num], [coef / lc for coef in den]


RF_ZERO = ([], [Fraction(1)])
RF_ONE = ([Fraction(1)], [Fraction(1)])


def rf_add(a, b):
    return rf_norm(
        poly_add(poly_mul(a[0], b[1]), poly_mul(b[0], a[1])),
        poly_mul(a[1], b[1]),
    )


def rf_sub(a, b):
    return rf_norm(
        poly_sub(poly_mul(a[0], b[1]), poly_mul(b[0], a[1])),
        poly_mul(a[1], b[1]),
    )


def rf_mul(a, b):
    return rf_norm(poly_mul(a[0], b[0]), poly_mul(a[1], b[1]))


def rf_div(a, b):
    return rf_norm(poly_mul(a[0], b[1]), poly_mul(a[1], b[0]))


def rf_deriv(a):
    n, d = a
    num = poly_sub(poly_mul(poly_deriv(n), d), poly_mul(n, poly_deriv(d)))
    den = poly_mul(d, d)
    return rf_norm(num, den)


def bp_trim(p):
    p = list(p)
    while p and not p[-1][0]:
        p.pop()
    return p


def bp_add(a, b):
    n = max(len(a), len(b))
    res = [RF_ZERO] * n
    for i, x in enumerate(a):
        res[i] = rf_add(res[i], x)
    for i, x in enumerate(b):
        res[i] = rf_add(res[i], x)
    return bp_trim(res)


def bp_sub(a, b):
    return bp_add(a, [([-x for x in y[0]], y[1]) for y in b])


def bp_mul(a, b):
    if not a or not b:
        return []
    res = [RF_ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not x[0]:
            continue
        for j, y in enumerate(b):
            if not y[0]:
                continue
            res[i + j] = rf_add(res[i + j], rf_mul(x, y))
    return bp_trim(res)


def bp_scale(a, s):
    return bp_trim([rf_mul(x, s) for x in a])


def bp_divmod(a, b):
    a, b = bp_trim(a), bp_trim(b)
    if len(a) < len(b):
        return [], a
    q = [RF_ZERO] * (len(a) - len(b) + 1)
    rem = list(a)
    bl = b[-1]
    for i in range(len(a) - len(b), -1, -1):
        coef = rf_div(rem[i + len(b) - 1], bl)
        q[i] = coef
        for j, bj in enumerate(b):
            rem[i + j] = rf_sub(rem[i + j], rf_mul(coef, bj))
    return bp_trim(q), bp_trim(rem)


def bp_xgcd(a, b):
    a, b = bp_trim(a), bp_trim(b)
    s0, s1 = [RF_ONE], []
    t0, t1 = [], [RF_ONE]
    while b:
        q, r = bp_divmod(a, b)
        a, b = b, r
        s0, s1 = s1, bp_sub(s0, bp_mul(q, s1))
        t0, t1 = t1, bp_sub(t0, bp_mul(q, t1))
    inv_lc = rf_div(RF_ONE, a[-1])
    return bp_scale(a, inv_lc), bp_scale(s0, inv_lc), bp_scale(t0, inv_lc)


def bp_det(M):
    n = len(M)
    A = [[M[i][j] for j in range(n)] for i in range(n)]
    sign = 1
    det = RF_ONE
    for i in range(n):
        piv = next((r for r in range(i, n) if A[r][i][0]), None)
        if piv is None:
            return RF_ZERO
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            sign = -sign
        det = rf_mul(det, A[i][i])
        for r in range(i + 1, n):
            if A[r][i][0]:
                fac = rf_div(A[r][i], A[i][i])
                for col in range(i, n):
                    A[r][col] = rf_sub(A[r][col], rf_mul(fac, A[i][col]))
    if sign < 0:
        det = ([-x for x in det[0]], det[1])
    return det


def bp_det_poly(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return bp_sub(bp_mul(M[0][0], M[1][1]), bp_mul(M[0][1], M[1][0]))
    res = []
    for col in range(n):
        if not M[0][col]:
            continue
        sub = [[M[r][k] for k in range(n) if k != col] for r in range(1, n)]
        term = bp_mul(M[0][col], bp_det_poly(sub))
        res = bp_add(res, term) if col % 2 == 0 else bp_sub(res, term)
    return res


def rf_solve(A, b):
    n = len(A)
    m = len(A[0])
    M = [[A[i][j] for j in range(m)] + [b[i]] for i in range(n)]
    row = 0
    pivots = []
    for col in range(m):
        piv = next((r for r in range(row, n) if M[r][col][0]), None)
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = rf_div(RF_ONE, M[row][col])
        for col_idx in range(col, m + 1):
            M[row][col_idx] = rf_mul(M[row][col_idx], inv)
        for r in range(n):
            if r != row and M[r][col][0]:
                fac = M[r][col]
                for col_idx in range(col, m + 1):
                    M[r][col_idx] = rf_sub(M[r][col_idx], rf_mul(fac, M[row][col_idx]))
        pivots.append(col)
        row += 1
        if row == n:
            break
    for r in range(row, n):
        if M[r][m][0]:
            return None
    x = [RF_ZERO] * m
    for r, col in enumerate(pivots):
        x[col] = M[r][m]
    return x


def frac_det(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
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


def odd_subspace_ode(P):
    """Minimal monic ODE annihilating every root r_i of even separable P(r, t) = Q(r^2, t)."""
    degP = len(P) - 1
    assert degP % 2 == 0
    n = degP // 2
    for i in range(1, degP, 2):
        assert not P[i][0]
    P_r = bp_trim([rf_mul(P[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, degP + 1)])
    P_t = bp_trim([rf_deriv(coef) for coef in P])
    g, s, _ = bp_xgcd(P_r, P)
    assert len(g) == 1
    _, Dr = bp_divmod(bp_scale(bp_mul(s, P_t), ([-Fraction(1)], [Fraction(1)])), P)

    def apply_D(v):
        t1 = bp_trim([rf_deriv(coef) for coef in v])
        dv_dr = bp_trim([rf_mul(v[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, len(v))])
        _, t2 = bp_divmod(bp_mul(dv_dr, Dr), P)
        return bp_add(t1, t2)

    vecs = [[RF_ZERO, RF_ONE]]
    for order in range(1, n + 1):
        nxt = apply_D(vecs[-1])
        A = [[vecs[j][2 * i + 1] if 2 * i + 1 < len(vecs[j]) else RF_ZERO for j in range(order)] for i in range(n)]
        rhs = [nxt[2 * i + 1] if 2 * i + 1 < len(nxt) else RF_ZERO for i in range(n)]
        sol = rf_solve(A, rhs)
        if sol is not None:
            return order, sol
        vecs.append(nxt)
    raise RuntimeError("No dependence found")


def make_ep_poly_w(A):
    """Monic-in-r^2 polynomial Q_+(r^2, w) with w = (1 - 2k)^2."""
    n = len(A)
    AtA = [[sum(Fraction(A[k][i]) * Fraction(A[k][j]) for k in range(n)) for j in range(n)] for i in range(n)]
    S = [[Fraction(A[j][i]) - Fraction(A[i][j]) for j in range(n)] for i in range(n)]
    M = []
    for i in range(n):
        row = []
        for j in range(n):
            k0 = ([AtA[i][j]], [Fraction(1)]) if AtA[i][j] else RF_ZERO
            k1 = ([Fraction(0), S[i][j]], [Fraction(1)]) if S[i][j] else RF_ZERO
            k2 = ([-Fraction(1)], [Fraction(1)]) if i == j else RF_ZERO
            row.append(bp_trim([k0, k1, k2]))
        M.append(row)
    Pc = bp_det_poly(M)
    Pw = []
    for (num, den) in Pc:
        assert den == [Fraction(1)]
        for j in range(1, len(num), 2):
            assert num[j] == 0
        wnum = poly_trim([num[j] for j in range(0, len(num), 2)])
        if n % 2 == 1:
            wnum = [-x for x in wnum]
        Pw.append((wnum, [Fraction(1)]))
    return bp_trim(Pw)


def poly_disc_univar_rf(Q):
    d = len(Q) - 1
    Qp = bp_trim([rf_mul(Q[i], ([Fraction(i)], [Fraction(1)])) for i in range(1, d + 1)])
    dp = len(Qp) - 1
    sz = d + dp
    S = [[RF_ZERO] * sz for _ in range(sz)]
    for i in range(dp):
        for j in range(d + 1):
            S[i][i + d - j] = Q[j]
    for i in range(d):
        for j in range(dp + 1):
            S[dp + i][i + dp - j] = Qp[j]
    return rf_div(bp_det(S), Q[-1])


def bisect_roots(coeffs, lo, hi, n_scan=6000):
    def ev(x):
        acc = 0.0
        for coef in reversed(coeffs):
            acc = acc * x + coef
        return acc

    def ev_d(x):
        acc = Decimal(0)
        for coef in reversed(coeffs):
            acc = acc * x + Decimal(coef)
        return acc

    roots = []
    dx = (hi - lo) / n_scan
    prev_x = lo
    prev_f = ev(prev_x)
    for k in range(1, n_scan + 1):
        x = lo + k * dx
        f = ev(x)
        if f == 0.0:
            roots.append(Decimal(str(x)))
        elif prev_f * f < 0.0:
            a, b = Decimal(str(prev_x)), Decimal(str(x))
            fa = ev_d(a)
            for _ in range(160):
                m = (a + b) / 2
                fm = ev_d(m)
                if fa * fm <= 0:
                    b = m
                else:
                    a, fa = m, fm
            roots.append((a + b) / 2)
        prev_x, prev_f = x, f
    return roots


def falling_fact(rho, k):
    p = Fraction(1)
    for i in range(k):
        p *= (rho - i)
    return p


def indicial_eval_dec(b_list, t0_dec, rho_dec):
    """Evaluate indicial polynomial of y^(m) - sum b_j y^(j) = 0 at a simple-pole regular singular point t0."""
    m = len(b_list)

    def ff_dec(r, k):
        p = Decimal(1)
        for i in range(k):
            p *= (r - Decimal(i))
        return p

    val = ff_dec(rho_dec, m)
    for j, (num, den) in enumerate(b_list):
        if j == m - 1:
            lim_val = poly_eval_dec(num, t0_dec) / poly_eval_dec(poly_deriv(den), t0_dec)
            val -= lim_val * ff_dec(rho_dec, j)
    return val


def exact_indicial_coeffs(b_list, t0):
    """Exact coefficients lim_{t->t0} (t - t0)^{m-j} b_j(t) for y^(m) - sum b_j y^(j) = 0."""
    m = len(b_list)
    out = []
    for j, (num, den) in enumerate(b_list):
        p_ord = 0
        dr = list(den)
        while poly_eval(dr, t0) == 0:
            p_ord += 1
            dr, _ = poly_divmod(dr, [-t0, Fraction(1)])
        n_ord = 0
        nr = list(num)
        while nr and poly_eval(nr, t0) == 0:
            n_ord += 1
            nr, _ = poly_divmod(nr, [-t0, Fraction(1)])
        net = p_ord - n_ord
        assert net <= (m - j), (t0, j, net)
        out.append((poly_eval(nr, t0) / poly_eval(dr, t0)) if net == (m - j) else Fraction(0))
    return out


def frobenius_log_obstruction_dec(b_list, w0_dec, e_max=3, order=5):
    """Check that y^(m) - sum b_j y^(j) = 0 admits a full m-dim holomorphic basis at simple apparent pole w0."""
    m = len(b_list)
    D = b_list[0][1]
    assert all(bj[1] == D for bj in b_list)

    def taylor(poly_q, K):
        out = []
        p = list(poly_q)
        fac = Decimal(1)
        for k in range(K + 1):
            out.append(poly_eval_dec(p, w0_dec) / fac)
            p = poly_deriv(p)
            fac *= Decimal(k + 1)
        return out

    K = order
    d_ser = taylor(D, K)
    n_ser = [taylor(bj[0], K) for bj in b_list]
    ncols = K + m - 1
    nrows = K
    mat = [[Decimal(0)] * ncols for _ in range(nrows)]
    for r in range(nrows):
        for k in range(ncols):
            val = Decimal(0)
            if k >= m and 0 <= r - (k - m) <= K:
                fall = Decimal(1)
                for q in range(m):
                    fall *= Decimal(k - q)
                val += d_ser[r - (k - m)] * fall
            for j in range(m):
                if k >= j and 0 <= r - (k - j) <= K:
                    fall = Decimal(1)
                    for q in range(j):
                        fall *= Decimal(k - q)
                    val -= n_ser[j][r - (k - j)] * fall
            mat[r][k] = val
    max_resid = Decimal(0)
    for basis_col in (0, 1, e_max):
        a = [Decimal(0)] * ncols
        a[basis_col] = Decimal(1)
        for r in range(nrows):
            target = r + 2
            s = sum(mat[r][k] * a[k] for k in range(ncols) if k != target)
            if target == e_max:
                assert abs(mat[r][target]) < Decimal("1e-40"), mat[r][target]
                max_resid = max(max_resid, abs(s + mat[r][target] * a[target]))
            else:
                assert abs(mat[r][target]) > Decimal("1e-20"), (r, target, mat[r][target])
                a[target] = -s / mat[r][target]
        for r in range(nrows):
            res = sum(mat[r][k] * a[k] for k in range(ncols))
            max_resid = max(max_resid, abs(res))
    assert max_resid < Decimal("1e-40"), max_resid
    return m, [0, 1, e_max], max_resid


def csqrt_dec(re, im):
    """Principal square root (Re > 0) of re + i*im in 60-digit Decimal."""
    mod = (re * re + im * im).sqrt()
    x = ((mod + re) / 2).sqrt()
    y = ((mod - re) / 2).sqrt()
    if im < 0:
        y = -y
    return x, y


def cubic_disc(cs):
    d0, k1, k2, a3 = cs
    return k2 * k2 * k1 * k1 - 4 * a3 * k1**3 - 4 * k2**3 * d0 - 27 * a3 * a3 * d0 * d0 + 18 * a3 * k2 * k1 * d0


def is_sq_rat(q):
    if q < 0:
        return False
    return math.isqrt(q.numerator) ** 2 == q.numerator and math.isqrt(q.denominator) ** 2 == q.denominator


def is_prime(p):
    return p > 1 and all(p % d != 0 for d in range(2, math.isqrt(p) + 1))


# =====================================================================
# Section 1: Exact w-convention and three-way singularity taxonomy
# =====================================================================

def section1_a3_and_taxonomy():
    print("=== SECTION 1: Exact w-Convention & Three-Way Singularity Taxonomy (A_3, A_2, A_tac) ===")
    A3 = [[2, 1, 0], [-1, 3, 1], [0, -1, 4]]
    P3 = make_ep_poly_w(A3)
    Q3 = bp_trim([P3[i] for i in range(0, len(P3), 2)])
    Q3_int = [[int(x) for x in coef[0]] for coef in Q3]
    assert Q3_int == [[-900], [324, -80], [-33, 8], [1]]
    print("1a. A_3: w = (1-2k)^2 = 1 - 4k(1-k); Q_+(Y, w) =", Q3_int)
    assert Q3[0][0] == [Fraction(-900)]
    ord3, b3 = odd_subspace_ode(P3)
    assert ord3 == 3
    den3 = b3[0][1]
    assert b3[1][1] == den3 and b3[2][1] == den3
    disc3 = poly_disc_univar_rf(Q3)[0]
    app3, rem3 = poly_divmod(den3, disc3)
    assert not rem3
    disc3_i = poly_prim_int(disc3)
    app3_i = poly_prim_int(app3)
    assert app3_i == [16659, -13860, -45600, 32000]
    app3_disc = cubic_disc(app3_i)
    assert app3_disc > 0
    print(f"    ord(L_cent) = ord(L_odd) = {ord3}; deg(disc) = {len(disc3_i)-1}, deg(app) = {len(app3_i)-1}, deg(den) = {len(den3)-1}")
    print(f"    apparent factor A_3(w) = {app3_i}, cubic disc = {app3_disc} > 0 (3 simple real roots)")

    r_app = bisect_roots(app3_i, -2.0, 5.0)
    assert len(r_app) == 3
    print("1b. Class 1 (apparent singularities of A_3; exponents (0, 1, 3), log-free):")
    for wa in r_app:
        res2 = poly_eval_dec(b3[2][0], wa) / poly_eval_dec(poly_deriv(b3[2][1]), wa)
        assert abs(res2 - Decimal(1)) < Decimal("1e-40")
        for e in (0, 1, 3):
            assert abs(indicial_eval_dec(b3, wa, Decimal(e))) < Decimal("1e-40")
        nullity, free_head, _ = frobenius_log_obstruction_dec(b3, wa, e_max=3, order=6)
        assert nullity == 3 and free_head == [0, 1, 3]
        print(f"    w_a = {float(wa):11.8f}: Res(b_2) = {float(res2):.12f}, free Taylor coeffs = {free_head} (log-free)")

    r_disc = bisect_roots(disc3_i, -10.0, 20.0)
    assert len(r_disc) == 2

    def eval_q3_dec(y, w):
        return y**3 + (Decimal(8) * w - Decimal(33)) * y**2 + (Decimal(324) - Decimal(80) * w) * y - Decimal(900)

    def eval_q3_y_dec(y, w):
        return Decimal(3) * y**2 + Decimal(2) * (Decimal(8) * w - Decimal(33)) * y + (Decimal(324) - Decimal(80) * w)

    def eval_q3_yy_dec(y, w):
        return Decimal(6) * y + Decimal(2) * (Decimal(8) * w - Decimal(33))

    def eval_q3_w_dec(y, w):
        return Decimal(8) * y**2 - Decimal(80) * y

    def double_root_dec(w):
        qa, qb, qc = Decimal(3), Decimal(2) * (Decimal(8) * w - Decimal(33)), Decimal(324) - Decimal(80) * w
        sd = (qb * qb - Decimal(4) * qa * qc).sqrt()
        return min([(-qb - sd) / Decimal(6), (-qb + sd) / Decimal(6)], key=lambda y: abs(eval_q3_dec(y, w)))

    def s_a3_dec(w):
        k2 = Decimal(8) * w - Decimal(33)
        lo = Decimal("0.1")
        y1 = None
        while lo < Decimal("40"):
            hi = lo + Decimal("0.2")
            if eval_q3_dec(lo, w) * eval_q3_dec(hi, w) < 0:
                a, b = lo, hi
                fa = eval_q3_dec(a, w)
                for _ in range(180):
                    m = (a + b) / 2
                    fm = eval_q3_dec(m, w)
                    if fa * fm <= 0:
                        b = m
                    else:
                        a, fa = m, fm
                y1 = (a + b) / 2
                break
            lo = hi
        assert y1 is not None
        p = k2 + y1
        q0 = Decimal(900) / y1
        disc = p * p - Decimal(4) * q0
        if disc >= 0:
            sd = disc.sqrt()
            y2, y3 = (-p - sd) / 2, (-p + sd) / 2
            assert y2 > 0 and y3 > 0
            return y1.sqrt() + y2.sqrt() + y3.sqrt()
        u, v = -p / 2, (-disc).sqrt() / 2
        rx, _ = csqrt_dec(u, v)
        return y1.sqrt() + Decimal(2) * rx

    w1, w_star = r_disc[0], r_disc[1]
    y1_d, ys_d = double_root_dec(w1), double_root_dec(w_star)
    assert y1_d > 0 and ys_d < 0
    k_plus = (Decimal(1) + w_star.sqrt()) / 2
    k_minus = Decimal(1) - k_plus
    app_in_strip = [float(wa) for wa in r_app if Decimal(0) < wa < w_star]
    assert len(app_in_strip) == 2

    print("1c. Class 2a (benign positive collision) & Class 3a (physical negative collision):")
    for label, wb, yd in [("Class 2a (benign)", w1, y1_d), ("Class 3a (physical)", w_star, ys_d)]:
        res2 = poly_eval_dec(b3[2][0], wb) / poly_eval_dec(poly_deriv(b3[2][1]), wb)
        assert abs(res2 - Decimal("-1.5")) < Decimal("1e-40")
        for e in (Decimal(0), Decimal("0.5"), Decimal(1)):
            assert abs(indicial_eval_dec(b3, wb, e)) < Decimal("1e-40")
        print(f"    {label}: w = {float(wb):.8f}, Y = {float(yd):+.6f}, Res(b_2) = {float(res2):.12f} (exp 0, 1/2, 1)")

    diffs = []
    for h_str in ("1e-2", "1e-3", "1e-4", "1e-5"):
        h = Decimal(h_str)
        s0 = s_a3_dec(w1)
        sp = s_a3_dec(w1 + h)
        sm = s_a3_dec(w1 - h)
        diffs.append((h_str, float((sp - sm) / (Decimal(2) * h)), float((sp - Decimal(2) * s0 + sm) / (h * h))))
    assert abs(diffs[-1][2] - diffs[-2][2]) < 1e-4
    print(f"    s(w) finite-diff smoothness across benign w_1: s'(w_1)={diffs[-1][1]:.10f}, s''(w_1)={diffs[-1][2]:.10f}")

    omega_star = (-ys_d).sqrt()
    qw_s = eval_q3_w_dec(ys_d, w_star)
    qyy_s = eval_q3_yy_dec(ys_d, w_star)
    assert qw_s / qyy_s < 0
    C_w = (Decimal(1) / (Decimal(2) * omega_star)) * (abs(Decimal(2) * qw_s / qyy_s)).sqrt()
    C_k = C_w * (Decimal(4) * w_star.sqrt()).sqrt()
    k2_s = Decimal(8) * w_star - Decimal(33)
    y_pos_s = -(k2_s + Decimal(2) * ys_d)
    assert y_pos_s > 0
    s_star = y_pos_s.sqrt()
    ds_pos_dw = -eval_q3_w_dec(y_pos_s, w_star) / (Decimal(2) * y_pos_s.sqrt() * eval_q3_y_dec(y_pos_s, w_star))
    print(f"    w_* = {float(w_star):.8f}, k_+ = {float(k_plus):.8f}, k_- = {float(k_minus):.8f}")
    print(f"    Apparent poles strictly inside (0, w_*): {[round(x, 8) for x in app_in_strip]}")
    print(f"    Predicted C_w = {float(C_w):.10f}, C_k = {float(C_k):.10f}, theta(w_*) = {float(Decimal('4.5') - s_star / 2):.10f}")
    for d_str in ("1e-4", "1e-6", "1e-8"):
        delta = Decimal(d_str)
        lhs = (s_a3_dec(w_star - delta) - s_star) / Decimal(2) + (ds_pos_dw / Decimal(2)) * delta
        ratio = lhs / delta.sqrt()
        err = abs(ratio - C_w)
        assert err < Decimal("10") * delta
        print(f"    delta={d_str}: (theta*-theta+lin)/delta^(1/2) = {float(ratio):.10f} (err={float(err):.2e})")

    assert disc3_i[0] != 0 and app3_i[0] != 0
    print(f"    w = 0 ordinary in L_cent (disc(0)={disc3_i[0]}, app(0)={app3_i[0]}) => pullback at k=1/2 has apparent exp (0, 2, 4)")

    Atac = [[1, -1, 0, 0], [1, 1, 0, 0], [0, 0, 2, -1], [0, 0, 1, 2]]
    Ptac = make_ep_poly_w(Atac)
    Qtac = bp_trim([Ptac[i] for i in range(0, len(Ptac), 2)])
    wt = Fraction(-9, 56)
    yt = Fraction(7, 2)
    assert yt**2 + (4 * wt - 4) * yt + 4 == 0 and yt**2 + (4 * wt - 10) * yt + 25 == 0
    disc_tac = poly_disc_univar_rf(Qtac)[0]
    assert poly_eval(disc_tac, wt) == 0
    assert (2 - wt) == Fraction(121, 56) and (5 - wt) == Fraction(289, 56)
    print(f"1d. Class 2b (tacnode, M=id): A_tac at w_t = {wt} has Y_1=Y_2={yt} > 0, disc_Y(Q)=0,")
    print("    with 2-w_t = 121/56 > 0 and 5-w_t = 289/56 > 0 => all branches holomorphic, ordinary in L_cent")

    A2 = [[2, 1], [-1, 3]]
    P2 = make_ep_poly_w(A2)
    ord2_odd, b2_odd = odd_subspace_ode(P2)
    assert ord2_odd == 2
    assert poly_eval(b2_odd[0][1], Fraction(1, 4)) == 0
    tau, curl = Decimal(5), Decimal(2)
    C_k2 = curl * (Decimal(29) / Decimal(4)).sqrt().sqrt()
    K_pred = C_k2 * C_k2 / Decimal(4)
    K_exact = curl * (tau * tau + curl * curl).sqrt() / Decimal(4)
    assert abs(K_pred - K_exact) < Decimal("1e-50")
    print("1e. n = 2 A_2 contrast: w = 1/4 singular in L_odd (ord 2), ordinary in L_cent (ord 1, s'=-2/(29-4w)s)")
    print(f"    Plane Legendre tail coeff C_k^2/4 = {float(K_pred):.12f} == curl*sqrt(tau^2+curl^2)/4 = {float(K_exact):.12f}")


# =====================================================================
# Section 2: Uncentered sign, Fuchs count, Vandermonde proof, A_noapp
# =====================================================================

def deg_common_den_mod(A, MOD, max_D):
    """Compute (deg_w disc_Y(Q), deg_den b_{n-1}) over F_p(w) via Hensel-lifted odd-subspace eval."""
    n = len(A)
    AtA = [[sum(A[m][i] * A[m][j] for m in range(n)) % MOD for j in range(n)] for i in range(n)]
    S = [[(A[j][i] - A[i][j]) % MOD for j in range(n)] for i in range(n)]

    def p_trim(a):
        a = list(a)
        while a and a[-1] % MOD == 0:
            a.pop()
        return [x % MOD for x in a]

    def p_add(a, b):
        m = max(len(a), len(b))
        res = [0] * m
        for i, x in enumerate(a):
            res[i] = (res[i] + x) % MOD
        for i, x in enumerate(b):
            res[i] = (res[i] + x) % MOD
        return p_trim(res)

    def p_sub(a, b):
        m = max(len(a), len(b))
        res = [0] * m
        for i, x in enumerate(a):
            res[i] = (res[i] + x) % MOD
        for i, x in enumerate(b):
            res[i] = (res[i] - x) % MOD
        return p_trim(res)

    def p_mul(a, b):
        if not a or not b:
            return []
        res = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    res[i + j] = (res[i + j] + x * y) % MOD
        return p_trim(res)

    def p_divmod(a, b):
        a, b = p_trim(a), p_trim(b)
        if len(a) < len(b):
            return [], a
        inv_bl = pow(b[-1], MOD - 2, MOD)
        q = [0] * (len(a) - len(b) + 1)
        rem = list(a)
        for i in range(len(a) - len(b), -1, -1):
            coef = (rem[i + len(b) - 1] * inv_bl) % MOD
            q[i] = coef
            if coef:
                for j, bj in enumerate(b):
                    rem[i + j] = (rem[i + j] - coef * bj) % MOD
        return p_trim(q), p_trim(rem)

    def det_mod(M):
        sz = len(M)
        M = [row[:] for row in M]
        d = 1
        for i in range(sz):
            piv = next((r for r in range(i, sz) if M[r][i]), None)
            if piv is None:
                return 0
            if piv != i:
                M[i], M[piv] = M[piv], M[i]
                d = (-d) % MOD
            d = (d * M[i][i]) % MOD
            inv = pow(M[i][i], MOD - 2, MOD)
            for r in range(i + 1, sz):
                if M[r][i]:
                    f = (M[r][i] * inv) % MOD
                    for col in range(i, sz):
                        M[r][col] = (M[r][col] - f * M[i][col]) % MOD
        return d

    def interp(xs, ys):
        k = len(xs)
        res = [0] * k
        for i in range(k):
            basis = [1]
            den = 1
            for j in range(k):
                if i != j:
                    basis = p_mul(basis, [(-xs[j]) % MOD, 1])
                    den = (den * (xs[i] - xs[j])) % MOD
            scale = (ys[i] * pow(den, MOD - 2, MOD)) % MOD
            res = p_add(res, [(coef * scale) % MOD for coef in basis])
        return res

    mw = n // 2 + 1
    ws = [l * l for l in range(1, mw + 1)]
    ys = [r * r for r in range(1, n + 2)]
    grid = []
    for k_pt in range(1, mw + 1):
        vals = []
        for r in range(1, n + 2):
            Y = r * r
            M = [[(AtA[i][j] - (Y if i == j else 0) + k_pt * r * S[i][j]) % MOD for j in range(n)] for i in range(n)]
            d = det_mod(M)
            if n % 2 == 1:
                d = (-d) % MOD
            vals.append(d)
        grid.append(interp(ys, vals))
    Q = [interp(ws, [grid[l][j] if j < len(grid[l]) else 0 for l in range(mw)]) for j in range(n + 1)]
    assert Q[n] == [1]

    def eval_poly(p, w):
        acc = 0
        for coef in reversed(p):
            acc = (acc * w + coef) % MOD
        return acc

    def eval_disc(w):
        q = [eval_poly(coef, w) for coef in Q]
        qp = [(j * q[j]) % MOD for j in range(1, n + 1)]
        sz = 2 * n - 1
        Smat = [[0] * sz for _ in range(sz)]
        for i in range(n - 1):
            for j in range(n + 1):
                Smat[i][i + n - j] = q[j]
        for i in range(n):
            for j in range(n):
                Smat[n - 1 + i][i + n - 1 - j] = qp[j]
        return det_mod(Smat)

    def eval_b(w):
        E = n
        Z = [0] * E
        O = [1] + [0] * (E - 1)

        def ts_add(x, y):
            return [(x[i] + y[i]) % MOD for i in range(E)]

        def ts_sub(x, y):
            return [(x[i] - y[i]) % MOD for i in range(E)]

        def ts_mul(x, y):
            z = [0] * E
            for i in range(E):
                xi = x[i]
                if xi:
                    for j in range(E - i):
                        z[i + j] = (z[i + j] + xi * y[j]) % MOD
            return z

        def ts_deriv(x):
            return [((i + 1) * x[i + 1]) % MOD if i + 1 < E else 0 for i in range(E)]

        def eval_shift(p):
            res = [0] * E
            for coef in reversed(p):
                nxt = [0] * E
                for i in range(E):
                    nxt[i] = (res[i] * w + (res[i - 1] if i > 0 else 0)) % MOD
                nxt[0] = (nxt[0] + coef) % MOD
                res = nxt
            return res

        Q_ts = [eval_shift(coef) for coef in Q]
        QY_ts = [ts_mul([j] + [0] * (E - 1), Q_ts[j]) for j in range(1, n + 1)]
        Qw_ts = [ts_deriv(Q_ts[j]) for j in range(n + 1)]

        def qp_trim(p):
            p = list(p)
            while p and all(x == 0 for x in p[-1]):
                p.pop()
            return p

        def qp_add(a, b):
            m = max(len(a), len(b))
            return qp_trim([ts_add(a[i] if i < len(a) else Z, b[i] if i < len(b) else Z) for i in range(m)])

        def qp_sub(a, b):
            m = max(len(a), len(b))
            return qp_trim([ts_sub(a[i] if i < len(a) else Z, b[i] if i < len(b) else Z) for i in range(m)])

        def qp_mul(a, b):
            if not a or not b:
                return []
            res = [list(Z) for _ in range(len(a) + len(b) - 1)]
            for i, x in enumerate(a):
                if any(x):
                    for j, y in enumerate(b):
                        if any(y):
                            res[i + j] = ts_add(res[i + j], ts_mul(x, y))
            return qp_trim(res)

        def qp_mod(a):
            rem = [list(x) for x in a]
            while len(rem) >= n + 1:
                coef = rem.pop()
                if any(coef):
                    dd = len(rem) - n
                    for j in range(n):
                        rem[dd + j] = ts_sub(rem[dd + j], ts_mul(coef, Q_ts[j]))
            return qp_trim(rem)

        def qp_inv(a):
            a0 = p_trim([x[0] for x in a])
            q0 = [x[0] for x in Q_ts]
            s0, s1 = [1], []
            r0, r1 = a0, q0
            while r1:
                qu, rm = p_divmod(r0, r1)
                r0, r1 = r1, rm
                s0, s1 = s1, p_sub(s0, p_mul(qu, s1))
            if len(r0) != 1:
                return None
            inv_c = pow(r0[0], MOD - 2, MOD)
            u = [[(x * inv_c) % MOD] + [0] * (E - 1) for x in s0]
            steps = 0
            while (1 << steps) < E:
                t = qp_mod(qp_mul(a, u))
                u = qp_mod(qp_mul(u, qp_sub([[2] + [0] * (E - 1)], t)))
                steps += 1
            return u

        inv_QY = qp_inv(QY_ts)
        if inv_QY is None:
            return None
        inv_Y = qp_inv([Z, O])
        if inv_Y is None:
            return None
        DY = qp_mod(qp_mul(Qw_ts, [[(-x) % MOD for x in coef] for coef in inv_QY]))
        h = qp_mod(qp_mul(DY, qp_mul([[pow(2, MOD - 2, MOD)] + [0] * (E - 1)], inv_Y)))
        a_list = [[O]]
        for _ in range(n):
            ak = a_list[-1]
            t1 = qp_trim([ts_deriv(coef) for coef in ak])
            dak = qp_trim([ts_mul([j] + [0] * (E - 1), ak[j]) for j in range(1, len(ak))])
            t2 = qp_mod(qp_mul(dak, DY))
            t3 = qp_mod(qp_mul(h, ak))
            a_list.append(qp_add(qp_add(t1, t2), t3))
        M = [[a_list[j][i][0] if i < len(a_list[j]) else 0 for j in range(n)] + [a_list[n][i][0] if i < len(a_list[n]) else 0] for i in range(n)]
        for i in range(n):
            piv = next((r for r in range(i, n) if M[r][i]), None)
            if piv is None:
                return None
            M[i], M[piv] = M[piv], M[i]
            inv = pow(M[i][i], MOD - 2, MOD)
            for col in range(i, n + 1):
                M[i][col] = (M[i][col] * inv) % MOD
            for r in range(n):
                if r != i and M[r][i]:
                    f = M[r][i]
                    for col in range(i, n + 1):
                        M[r][col] = (M[r][col] - f * M[i][col]) % MOD
        return [M[i][n] for i in range(n)]

    d_pts = [eval_disc(k) for k in range(1, 32)]
    v = list(d_pts)
    deg_disc = -1
    for k in range(len(v)):
        if any(v):
            deg_disc = k
        else:
            break
        v = [(v[i + 1] - v[i]) % MOD for i in range(len(v) - 1)]

    samples = []
    w = 100
    need = 2 * max_D + 2
    while len(samples) < need:
        res = eval_b(w)
        if res is not None:
            samples.append((w, res[-1]))
        w += 1

    def check_rat_deg(D):
        rows = 2 * D + 2
        cols = 2 * D + 1
        M = []
        for idx in range(rows):
            wk, bk = samples[idx]
            row = [0] * cols
            pw = 1
            for i in range(D):
                row[i] = pw
                pw = (pw * wk) % MOD
            pw = 1
            for j in range(D + 1):
                row[D + j] = (-bk * pw) % MOD
                pw = (pw * wk) % MOD
            M.append(row)
        rank = 0
        for col in range(cols):
            piv = next((r for r in range(rank, rows) if M[r][col]), None)
            if piv is None:
                continue
            M[rank], M[piv] = M[piv], M[rank]
            inv = pow(M[rank][col], MOD - 2, MOD)
            for col_idx in range(col, cols):
                M[rank][col_idx] = (M[rank][col_idx] * inv) % MOD
            for r in range(rows):
                if r != rank and M[r][col]:
                    f = M[r][col]
                    for col_idx in range(col, cols):
                        M[r][col_idx] = (M[r][col_idx] - f * M[rank][col_idx]) % MOD
            rank += 1
        return rank < cols

    lo, hi = 1, max_D
    assert check_rat_deg(hi)
    while lo < hi:
        mid = (lo + hi) // 2
        if check_rat_deg(mid):
            hi = mid
        else:
            lo = mid + 1
    return deg_disc, lo, lo - deg_disc


def fuchs_pred(n):
    deg_disc = (n * n) // 2
    if n % 2 == 0:
        m = n // 2
        deg_app = m * (m - 1) * (4 * m - 3)
    else:
        m = (n - 1) // 2
        deg_app = m * m * (4 * m - 1)
    return deg_disc, deg_disc + deg_app, deg_app


def section2_fuchs_and_nonforcing():
    print("\n=== SECTION 2: Uncentered Wronskian Sign, Fuchs Count, Vandermonde Proof & Non-Forcing ===")

    # 2a. Uncentered Wronskian sign W(r_1',...,r_n') = (-1)^(n-1) b_0 W(r_1,...,r_n)
    for n in (2, 3, 4, 5):
        b = [Fraction(2 * k + 3) for k in range(n)]
        M = [[Fraction(1) if j == i + 1 else Fraction(0) for j in range(n)] for i in range(n - 1)]
        M.append(b[:])
        ratio = frac_det(M) / b[0]
        expected = Fraction((-1) ** (n - 1))
        assert ratio == expected, (n, ratio, expected)
    print("2a. Uncentered Wronskian sign W(r')/(b_0 W(r)) = (-1)^(n-1) verified for n = 2, 3, 4, 5")

    # 2b. Corrected closed-form deg(common_den) formula for n = 2..9
    vals = []
    for n in range(2, 10):
        dd, den_true, app = fuchs_pred(n)
        fixed = (
            Fraction(n**3, 2)
            - Fraction(5 * n**2, 4)
            + Fraction(3 * n, 2)
            + Fraction((1 - (-1) ** n) * (2 * n - 5), 8)
        )
        assert fixed == den_true, (n, fixed, den_true)
        vals.append((n, dd, den_true, app))
    print("2b. Corrected deg(common_den) matches piecewise Fuchs count for n = 2..9:")
    print("    " + ", ".join(f"n={n}:({dd},{den},{app})" for n, dd, den, app in vals))

    # 2c. Exact Vandermonde infinity-matrix nonvanishing for m = 1..4 (n = 2..9)
    for m in (1, 2, 3, 4):
        pts, ws, betas, gammas = [], [], [], []
        for j in range(1, m + 1):
            a_j = Fraction(4 * j + 1)
            d_j = Fraction(1)
            b_j = Fraction(1) + Fraction(j, 100 * m**3)
            beta_j = 2 * b_j
            tau_j = a_j + d_j
            det_j = a_j * d_j + b_j * b_j
            mu_j = 1 + (tau_j * tau_j) / (beta_j * beta_j)
            nu_j = (a_j - d_j) ** 2 / (beta_j * beta_j)
            pts.extend([mu_j, nu_j])
            ws.extend([beta_j, beta_j])
            betas.append(beta_j)
            gammas.append(beta_j / det_j)
        assert len(set(pts)) == 2 * m
        assert len(set(betas)) == m
        assert len(set(gammas)) == m
        assert all(gammas[i] > gammas[i + 1] for i in range(m - 1))
        N = 2 * m
        binom = [Fraction(1)]
        for k in range(1, N):
            binom.append(binom[-1] * (Fraction(1, 2) - (k - 1)) / k)
        assert all(x != 0 for x in binom)
        cols = []
        for j in range(m):
            beta_j = ws[2 * j]
            mu_j, nu_j = pts[2 * j], pts[2 * j + 1]
            s_col = [beta_j * binom[k] * ((-mu_j) ** k) for k in range(N)]
            d_col = [beta_j * binom[k] * ((-nu_j) ** k) for k in range(N)]
            cols.append([(s_col[k] + d_col[k]) / 2 for k in range(N)])
            cols.append([(s_col[k] - d_col[k]) / 2 for k in range(N)])
        M_inf = [[cols[col][r] for col in range(N)] for r in range(N)]
        det_val = frac_det(M_inf)
        assert det_val != 0
        print(f"2c. Vandermonde m={m} (n={2*m},{2*m+1}): distinct mu,nu,beta,gamma; det(M_{N}/i^{N}) != 0 (num bits={abs(det_val.numerator).bit_length()})")

    # 2d. Two-prime rational-degree reconstruction for tridiagonal n = 2..7
    tridiags = [
        [[2, 1], [-1, 3]],
        [[2, 1, 0], [-1, 3, 1], [0, -1, 4]],
        [[2, 1, 0, 0], [-1, 3, 1, 0], [0, -1, 4, 1], [0, 0, -1, 5]],
        [[2, 1, 0, 0, 0], [-1, 3, 1, 0, 0], [0, -1, 4, 1, 0], [0, 0, -1, 5, 1], [0, 0, 0, -1, 6]],
        [[2, 1, 0, 0, 0, 0], [-1, 3, 1, 0, 0, 0], [0, -1, 4, 1, 0, 0], [0, 0, -1, 5, 1, 0], [0, 0, 0, -1, 6, 1], [0, 0, 0, 0, -1, 7]],
        [[2, 1, 0, 0, 0, 0, 0], [-1, 3, 1, 0, 0, 0, 0], [0, -1, 4, 1, 0, 0, 0], [0, 0, -1, 5, 1, 0, 0], [0, 0, 0, -1, 6, 1, 0], [0, 0, 0, 0, -1, 7, 1], [0, 0, 0, 0, 0, -1, 8]],
    ]
    for A in tridiags:
        n = len(A)
        pred = fuchs_pred(n)
        for p in (1000000007, 1000000009):
            got = deg_common_den_mod(A, p, pred[1] + 4)
            assert got == pred, (n, p, got, pred)
        print(f"2d. n={n} tridiag (p=10^9+7,10^9+9): (deg_disc, deg_den, deg_app) = {pred} [MATCH]")

    # 2e. Dense drifts at n = 3, 4
    A3_exp = [[5, 0, -1], [1, 2, -2], [1, -2, 4]]
    A4_exp = [[3, 0, -2, 0], [1, 3, -1, -2], [2, -2, 7, 2], [0, -2, 0, 5]]
    for A in (A3_exp, A4_exp):
        n = len(A)
        pred = fuchs_pred(n)
        got = deg_common_den_mod(A, 1000000007, pred[1] + 4)
        assert got == pred, (n, got, pred)
        print(f"2e. n={n} dense drift (p=10^9+7): (deg_disc, deg_den, deg_app) = {got} [MATCH]")

    # 2f. Non-forcing counterexample A_noapp + W(D_3) Galois certificate
    A_noapp = [
        [Fraction(2), Fraction(1, 2), Fraction(0)],
        [Fraction(-1, 2), Fraction(3), Fraction(1, 2)],
        [Fraction(0), Fraction(-1, 2), Fraction(10)],
    ]
    Pna = make_ep_poly_w(A_noapp)
    Qna = bp_trim([Pna[i] for i in range(0, len(Pna), 2)])
    ord_na, b_na = odd_subspace_ode(Pna)
    assert ord_na == 3
    disc_na = poly_disc_univar_rf(Qna)[0]
    app_na, rem_na = poly_divmod(b_na[0][1], disc_na)
    assert not rem_na
    assert not poly_divmod(b_na[0][1], b_na[1][1])[1]
    assert not poly_divmod(b_na[0][1], b_na[2][1])[1]
    app_na_i = poly_prim_int(app_na)
    disc_na_i = poly_prim_int(disc_na)
    cub_disc = cubic_disc(app_na_i)
    assert cub_disc < 0
    r_app_na = bisect_roots(app_na_i, -20.0, 200.0)
    assert len(r_app_na) == 1 and r_app_na[0] < 0
    r_disc_na = bisect_roots(disc_na_i, 0.0, 200.0)
    assert len(r_disc_na) == 2

    def cert_wd3(Q_poly, disc_poly, w0=Fraction(1, 4)):
        q_int = poly_prim_int([poly_eval(Q_poly[j][0], w0) for j in range(len(Q_poly))])
        d0 = cubic_disc(q_int)
        assert d0 != 0 and q_int[0] != 0
        f3 = f2 = f2ns = None
        for p in range(5, 500):
            if not is_prime(p):
                continue
            if q_int[3] % p == 0 or q_int[0] % p == 0 or d0 % p == 0:
                continue
            lc_inv = pow(q_int[3] % p, p - 2, p)
            f = [(coef * lc_inv) % p for coef in q_int]
            roots = [x for x in range(p) if (f[0] + f[1] * x + f[2] * x * x + f[3] * x * x * x) % p == 0]
            if len(roots) == 0 and f3 is None:
                f3 = p
            elif len(roots) == 1 and f2 is None:
                f2 = p
            elif len(roots) == 3 and f2ns is None:
                ns = [r for r in roots if pow(r, (p - 1) // 2, p) == p - 1]
                if len(ns) == 2:
                    f2ns = (p, roots, ns)
        assert f3 and f2 and f2ns
        g_d = poly_gcd(disc_poly, poly_deriv(disc_poly))
        assert len(g_d) == 1 and len(disc_poly) - 1 == 4
        d_a = poly_eval(disc_poly, Fraction(1, 4))
        d_b = poly_eval(disc_poly, Fraction(1, 9))
        assert not is_sq_rat(d_a / d_b)
        assert poly_eval(disc_poly, Fraction(0)) != 0
        return q_int, f3, f2, f2ns

    q_int, found_3, found_2, found_2ns = cert_wd3(Qna, disc_na)
    print(f"2f. A_noapp W(D_3) cert at w=1/4: prim Q_na(Y,1/4)={q_int}, p_3={found_3}, p_2={found_2}, p_2ns={found_2ns}")
    print(f"    disc(Q_na) squarefree deg 4, disc(0)!=0, disc(1/4)/disc(1/9) nonsquare => Gal = W(D_3), ord(L_cent)=3")
    print(f"    A_3(A_noapp) = {app_na_i}, cubic disc = {cub_disc} < 0")
    print(f"    unique real apparent root w_a = {float(r_app_na[0]):.8f} < 0; [0, w_*] = [0, {float(r_disc_na[1]):.8f}]")

    A3_cert = [
        [Fraction(2), Fraction(1), Fraction(0)],
        [Fraction(-1), Fraction(3), Fraction(1)],
        [Fraction(0), Fraction(-1), Fraction(4)],
    ]
    Pa3 = make_ep_poly_w(A3_cert)
    Qa3 = bp_trim([Pa3[i] for i in range(0, len(Pa3), 2)])
    disc_a3 = poly_disc_univar_rf(Qa3)[0]
    qa3_int, a3_f3, a3_f2, a3_f2ns = cert_wd3(Qa3, disc_a3)
    print(f"2g. A_3 W(D_3) cert at w=1/4: prim Q_+(Y,1/4)={qa3_int}, p_3={a3_f3}, p_2={a3_f2}, p_2ns={a3_f2ns}")
    print(f"    disc(Q_+) squarefree deg 4, disc(0)!=0, disc(1/4)/disc(1/9) nonsquare => Gal(A_3) = W(D_3), ord(L_cent)=3")


# =====================================================================
# Section 3: Non-square-root beta=1/4 witnesses, pencil integral, X_-<0
# =====================================================================

def section3_transitions():
    print("\n=== SECTION 3: beta=1/4 Witnesses, Hermitian Pencil & Boundary-Basin Preemption ===")

    # 3a. Pure EP n = 4 tricritical witness A_tri (eps = sqrt(2/7))
    AtA = [
        [Fraction(2), Fraction(0), Fraction(2, 7), Fraction(2, 7)],
        [Fraction(0), Fraction(2), Fraction(-2, 7), Fraction(2, 7)],
        [Fraction(1), Fraction(-1), Fraction(58, 7), Fraction(0)],
        [Fraction(1), Fraction(1), Fraction(0), Fraction(58, 7)],
    ]
    S = [
        [Fraction(0), Fraction(2), Fraction(-2, 7), Fraction(0)],
        [Fraction(-2), Fraction(0), Fraction(0), Fraction(-2, 7)],
        [Fraction(1), Fraction(0), Fraction(0), Fraction(4)],
        [Fraction(0), Fraction(1), Fraction(-4), Fraction(0)],
    ]
    M = []
    for i in range(4):
        row = []
        for j in range(4):
            k0 = ([AtA[i][j]], [Fraction(1)]) if AtA[i][j] else RF_ZERO
            k1 = ([Fraction(0), S[i][j]], [Fraction(1)]) if S[i][j] else RF_ZERO
            k2 = ([-Fraction(1)], [Fraction(1)]) if i == j else RF_ZERO
            row.append(bp_trim([k0, k1, k2]))
        M.append(row)
    Pc = bp_det_poly(M)
    Pw = bp_trim([(poly_trim([num[k] for k in range(0, len(num), 2)]), [Fraction(1)]) for num, _ in Pc])
    Q_tri = bp_trim([Pw[i] for i in range(0, len(Pw), 2)])

    # Verify exact polynomial identities
    for delta in (Fraction(0), Fraction(1, 9), Fraction(7, 9), Fraction(16, 9), Fraction(-2, 9)):
        w = Fraction(16, 9) - delta
        for Y in (Fraction(-4), Fraction(-1), Fraction(0), Fraction(2), Fraction(5)):
            lhs = sum(poly_eval(Q_tri[j][0], w) * (Y ** j) for j in range(5))
            rhs = (Y + 4) ** 4 - Fraction(144, 7) * delta * Y * (Y * Y + 4 * Y + 16) + Fraction(2916, 49) * delta * delta * Y * Y
            assert lhs == rhs
    for Y in (Fraction(-4), Fraction(0), Fraction(2), Fraction(5)):
        assert sum(poly_eval(Q_tri[j][0], Fraction(0)) * (Y ** j) for j in range(5)) == (Y * Y - Fraction(72, 7) * Y + 16) ** 2
        assert sum(poly_eval(Q_tri[j][0], Fraction(1)) * (Y ** j) for j in range(5)) == (Y * Y + 4) * (Y * Y + 64)

    # Exact discriminant factorization and exact den(L_tri)
    disc_tri = poly_disc_univar_rf(Q_tri)[0]
    ord_tri, b_tri = odd_subspace_ode(Pw)
    assert ord_tri == 4
    den_tri = b_tri[0][1]
    assert all(not poly_divmod(den_tri, bj[1])[1] for bj in b_tri)

    fac_disc_exp = [Fraction(1)]
    for fac in (
        [Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-256, 81), Fraction(1)],
        [Fraction(8, 27), Fraction(1)],
        [Fraction(8, 27), Fraction(1)],
    ):
        fac_disc_exp = poly_mul(fac_disc_exp, fac)
    assert poly_monic(disc_tri) == poly_monic(fac_disc_exp)

    fac_den_exp = [Fraction(1)]
    for fac in (
        [Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-16, 9), Fraction(1)],
        [Fraction(-256, 81), Fraction(1)],
    ):
        fac_den_exp = poly_mul(fac_den_exp, fac)
    assert poly_monic(den_tri) == poly_monic(fac_den_exp)

    # Check tacnode at w = -8/27 (double root Y = +4, remaining quadratic Y^2 - 56/3 Y + 16 > 0) and double root Y = -4 at w = 256/81
    qtac = [poly_eval(Q_tri[j][0], Fraction(-8, 27)) for j in range(5)]
    gtac = poly_gcd(qtac, poly_deriv(qtac))
    assert gtac == [Fraction(-4), Fraction(1)]
    qtac_rem, qtac_r = poly_divmod(qtac, [Fraction(16), Fraction(-8), Fraction(1)])
    assert not qtac_r and qtac_rem == [Fraction(16), Fraction(-56, 3), Fraction(1)]
    assert qtac_rem[1] ** 2 - 4 * qtac_rem[0] * qtac_rem[2] > 0 and -qtac_rem[1] > 0 and qtac_rem[0] > 0
    qw3 = [poly_eval(Q_tri[j][0], Fraction(256, 81)) for j in range(5)]
    gw3 = poly_gcd(qw3, poly_deriv(qw3))
    assert gw3 == [Fraction(4), Fraction(1)]

    # Exact indicial roots of L_tri at w = 0, 16/9, 256/81
    def check_indicial_exact(b_list, w0, expected_roots):
        cs = exact_indicial_coeffs(b_list, w0)
        m = len(b_list)
        for r in expected_roots:
            val = falling_fact(r, m) - sum(cs[j] * falling_fact(r, j) for j in range(m))
            assert val == 0, (w0, r, val, cs)

    check_indicial_exact(b_tri, Fraction(0), (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3, 2)))
    check_indicial_exact(b_tri, Fraction(16, 9), (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)))
    check_indicial_exact(b_tri, Fraction(256, 81), (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)))

    # Verify rank(M(omega=2, c=4/3)) = 3 (single q=2 branch) and Rellich C_w constant
    M_crit = [[complex(float(AtA[i][j] + (4 if i == j else 0)), float(Fraction(8, 3) * S[i][j])) for j in range(4)] for i in range(4)]
    rk = 0
    for col in range(4):
        piv = max(range(rk, 4), key=lambda r: abs(M_crit[r][col]))
        if abs(M_crit[piv][col]) < 1e-10:
            continue
        M_crit[rk], M_crit[piv] = M_crit[piv], M_crit[rk]
        for r in range(rk + 1, 4):
            f = M_crit[r][col] / M_crit[rk][col]
            for cc in range(col, 4):
                M_crit[r][cc] -= f * M_crit[rk][cc]
        rk += 1
    assert rk == 3
    q_m4_1 = Fraction(144, 7) * 64
    q_m4_2 = Fraction(2916, 49) * 16
    q0_m4 = Fraction(262144, 49)
    assert q_m4_1 * Fraction(16, 9) + q_m4_2 * Fraction(256, 81) == q0_m4
    one_minus_mu2 = Fraction(16, 9) * q_m4_1 / q0_m4
    alpha_norm = (Fraction(256) / q0_m4) / (2 * one_minus_mu2)
    c_star = 4.0 / 3.0
    alpha_true = float(alpha_norm) / c_star
    C_c_rellich = 2 * (1.0 / (2.0 * math.sin(math.pi / 4.0))) * ((c_star**2 * alpha_true) ** (-0.25))
    C_w_from_rellich = C_c_rellich / ((8.0 / 3.0) ** 0.25)
    C_w_exact_flt = 2.0 * math.sqrt(3.0) / (7.0 ** 0.25)
    assert abs(C_w_from_rellich - C_w_exact_flt) < 1e-12

    def solve_qtri_s_dec(w_dec):
        delta = Decimal(16) / Decimal(9) - w_dec
        k0 = Decimal(256)
        k1 = -Decimal(2304) * delta / Decimal(7) + Decimal(256)
        k2 = Decimal(96) - Decimal(576) * delta / Decimal(7) + Decimal(2916) * delta * delta / Decimal(49)
        k3 = Decimal(16) - Decimal(144) * delta / Decimal(7)
        cs = [k0, k1, k2, k3, Decimal(1)]
        rho = (Decimal(9216) * delta / Decimal(7)).sqrt().sqrt()
        s2 = Decimal(2).sqrt() / Decimal(2)
        roots = [
            (-Decimal(4) + rho * s2, rho * s2),
            (-Decimal(4) + rho * s2, -rho * s2),
            (-Decimal(4) - rho * s2, rho * s2),
            (-Decimal(4) - rho * s2, -rho * s2),
        ]

        def cmul(a, b):
            return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

        def cdiv(a, b):
            d = b[0] * b[0] + b[1] * b[1]
            return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)

        for _ in range(40):
            nxt = []
            for i in range(4):
                z = roots[i]
                val = (cs[4], Decimal(0))
                der = (Decimal(0), Decimal(0))
                for j in range(3, -1, -1):
                    der = (cmul(der, z)[0] + val[0], cmul(der, z)[1] + val[1])
                    val = (cmul(val, z)[0] + cs[j], cmul(val, z)[1])
                corr = (Decimal(0), Decimal(0))
                for j in range(4):
                    if j != i:
                        df = (z[0] - roots[j][0], z[1] - roots[j][1])
                        iv = cdiv((Decimal(1), Decimal(0)), df)
                        corr = (corr[0] + iv[0], corr[1] + iv[1])
                vc = cmul(val, corr)
                step = cdiv(val, (der[0] - vc[0], der[1] - vc[1]))
                nxt.append((z[0] - step[0], z[1] - step[1]))
            roots = nxt
        return sum(csqrt_dec(r[0], r[1])[0] for r in roots)

    C_w_tri = Decimal(2) * Decimal(3).sqrt() / Decimal(7).sqrt().sqrt()
    C_k_tri = Decimal(4) * (Decimal(3) / Decimal(7)).sqrt().sqrt()
    h_fd = Decimal("1e-7")
    vals_fd = [solve_qtri_s_dec(Decimal(1) + Decimal(m) * h_fd) for m in (-3, -2, -1, 0, 1, 2, 3)]
    assert abs(vals_fd[3] - Decimal(6)) < Decimal("1e-45")
    s0 = vals_fd[3]
    s1 = (vals_fd[6] - 9 * vals_fd[5] + 45 * vals_fd[4] - 45 * vals_fd[2] + 9 * vals_fd[1] - vals_fd[0]) / (60 * h_fd)
    s2 = (2 * vals_fd[6] - 27 * vals_fd[5] + 270 * vals_fd[4] - 490 * vals_fd[3] + 270 * vals_fd[2] - 27 * vals_fd[1] + 2 * vals_fd[0]) / (180 * h_fd**2)
    s3 = (-vals_fd[6] + 8 * vals_fd[5] - 13 * vals_fd[4] + 13 * vals_fd[2] - 8 * vals_fd[1] + vals_fd[0]) / (8 * h_fd**3)
    s4 = (-vals_fd[6] + 12 * vals_fd[5] - 39 * vals_fd[4] + 56 * vals_fd[3] - 39 * vals_fd[2] + 12 * vals_fd[1] - vals_fd[0]) / (6 * h_fd**4)
    bv_1 = [poly_eval_dec(bj[0], Decimal(1)) / poly_eval_dec(bj[1], Decimal(1)) for bj in b_tri]
    resid_tri = s4 - (bv_1[0] * s0 + bv_1[1] * s1 + bv_1[2] * s2 + bv_1[3] * s3)
    assert abs(resid_tri) < Decimal("1e-12"), resid_tri

    print("3a. Pure EP (V=0) n=4 tricritical witness A_tri (eps=sqrt(2/7)):")
    print("    Exact Q_+(Y,0) = (Y^2 - (72/7)Y + 16)^2, Q_+(Y,1) = (Y^2+4)(Y^2+64)")
    print("    Exact disc_tri ~ w^2 (w-16/9)^3 (81w-256) (27w+8)^2; tacnode w=-8/27 (Y=4), w=256/81 (Y=-4)")
    print("    L_tri ord = 4, exact den ~ w^2 (w-16/9)^3 (81w-256) (deg 6, zero apparent poles)")
    print("    Indicial roots: w=0 -> (0,1/2,1,3/2); w=16/9 -> (0,1/4,1/2,3/4); w=256/81 -> (0,1/2,1,2)")
    print(f"    rank M(2,4/3) = {rk}; Rellich C_w diff = {abs(C_w_from_rellich - C_w_exact_flt):.2e}")
    print(f"    s(1) = {float(s0):.12f} == tr(A_tri) = 6; 60-digit |L_tri(s)(1)| = {float(abs(resid_tri)):.3e}")
    for d_str in ("1e-4", "1e-8", "1e-12"):
        delta = Decimal(d_str)
        ratio = (Decimal("0.5") * solve_qtri_s_dec(Decimal(16) / Decimal(9) - delta)) / delta.sqrt().sqrt()
        err = abs(ratio - C_w_tri)
        assert err < Decimal("2") * delta.sqrt()
        print(f"    delta={d_str}: (3 - theta(w))/delta^(1/4) = {float(ratio):.10f} (exact C_w={float(C_w_tri):.10f}, err={float(err):.2e})")

    K_tri = Decimal(3) * (Decimal(3) / Decimal(7)) ** (Decimal(1) / Decimal(3))
    for sig_val in (Decimal(100), Decimal(500), Decimal(2500)):
        dk0 = (C_k_tri / (Decimal(4) * sig_val)) ** (Decimal(4) / Decimal(3))
        lo, hi = dk0 * Decimal("0.5"), dk0 * Decimal("1.5")
        phi = (Decimal(5).sqrt() - Decimal(1)) / Decimal(2)
        for _ in range(90):
            x1 = hi - phi * (hi - lo)
            x2 = lo + phi * (hi - lo)
            f1 = -x1 * sig_val + Decimal("0.5") * solve_qtri_s_dec((Decimal(1) - 2 * (Decimal(7) / Decimal(6) - x1)) ** 2)
            f2 = -x2 * sig_val + Decimal("0.5") * solve_qtri_s_dec((Decimal(1) - 2 * (Decimal(7) / Decimal(6) - x2)) ** 2)
            if f1 < f2:
                lo = x1
            else:
                hi = x2
        dk = (lo + hi) / 2
        I_minus = (Decimal(7) / Decimal(6) - dk) * sig_val - (Decimal(3) - Decimal("0.5") * solve_qtri_s_dec((Decimal(1) - 2 * (Decimal(7) / Decimal(6) - dk)) ** 2))
        sub = (I_minus - (Decimal(7) / Decimal(6) * sig_val - Decimal(3))) * (sig_val ** (Decimal(1) / Decimal(3)))
        assert abs(sub - K_tri) < Decimal("5") / (sig_val ** (Decimal(2) / Decimal(3)))
        print(f"    Legendre sigma={int(sig_val):4d}: (I(-sigma)-(7/6)sigma+3)*sigma^(1/3) = {float(sub):.8f} (pred K={float(K_tri):.8f}, err={float(abs(sub - K_tri)):.2e})")

    # 3b. Non-current quadratic n = 2 Bogdanov-Takens A_BT (b = 1) + exact Q(sqrt(3)) Jordan check
    P_bt = [([Fraction(16), Fraction(-16)], [Fraction(1)]), RF_ZERO, ([Fraction(-4), Fraction(4)], [Fraction(1)]), RF_ZERO, RF_ONE]
    ord_bt, b_bt = odd_subspace_ode(P_bt)
    assert ord_bt == 2
    check_indicial_exact(b_bt, Fraction(1), (Fraction(1, 4), Fraction(3, 4)))
    check_indicial_exact(b_bt, Fraction(-3), (Fraction(0), Fraction(1, 2)))

    # Exact Q(sqrt(3)) arithmetic: pair (a, b) represents a + b*sqrt(3)
    q3_zero = (Fraction(0), Fraction(0))

    def q3_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def q3_mul(x, y):
        return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def q3_mm4(X, Y):
        out = [[q3_zero] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = q3_zero
                for m in range(4):
                    acc = q3_add(acc, q3_mul(X[i][m], Y[m][j]))
                out[i][j] = acc
        return out

    def eps_op(i, st):
        if i == 0:
            if st == 0: return [(1, (Fraction(1), Fraction(0)))]
            if st == 2: return [(3, (Fraction(1), Fraction(0)))]
            return []
        if st == 0: return [(2, (Fraction(1), Fraction(0)))]
        if st == 1: return [(3, (Fraction(-1), Fraction(0)))]
        return []

    def iot_op(i, st):
        if i == 0:
            if st == 1: return [(0, (Fraction(1), Fraction(0)))]
            if st == 3: return [(2, (Fraction(1), Fraction(0)))]
            return []
        if st == 2: return [(0, (Fraction(1), Fraction(0)))]
        if st == 3: return [(1, (Fraction(-1), Fraction(0)))]
        return []

    def compose(f, g):
        def h(st):
            out = []
            for s1, v1 in g(st):
                for s2, v2 in f(s1):
                    out.append((s2, q3_mul(v1, v2)))
            return out
        return h

    def add_ops(*terms):
        def h(st):
            out = []
            for coef, fn in terms:
                for s1, v1 in fn(st):
                    out.append((s1, q3_mul(coef, v1)))
            return out
        return h

    one = (Fraction(1), Fraction(0))
    neg_one = (Fraction(-1), Fraction(0))
    half = (Fraction(1, 2), Fraction(0))
    gp = [add_ops((one, lambda st, i=i: eps_op(i, st)), (one, lambda st, i=i: iot_op(i, st))) for i in range(2)]
    gm = [add_ops((one, lambda st, i=i: eps_op(i, st)), (neg_one, lambda st, i=i: iot_op(i, st))) for i in range(2)]
    A1 = [[(Fraction(0), Fraction(1, 2)), (Fraction(-1), Fraction(0))], [(Fraction(1, 2), Fraction(0)), (Fraction(0), Fraction(1))]]
    Om1_01 = (Fraction(-2), Fraction(0))
    terms = []
    for i in range(2):
        for j in range(2):
            terms.append((q3_mul(half, A1[i][j]), compose(gp[i], gm[j])))
    terms.append((q3_mul((Fraction(-1, 2), Fraction(0)), Om1_01), compose(gm[0], gm[1])))
    terms.append(((Fraction(-1, 2), Fraction(0)), gm[0]))
    op = add_ops(*terms)
    T1 = [[q3_zero] * 4 for _ in range(4)]
    for col in range(4):
        for row, val in op(col):
            T1[row][col] = q3_add(T1[row][col], val)
    def q3_sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def q3_det4(M):
        # Exact 4x4 determinant over Q(sqrt(3)) via Leibniz formula
        perms = []

        def gen(cur, rem, sign):
            if not rem:
                perms.append((cur, sign))
                return
            for idx, v in enumerate(rem):
                gen(cur + (v,), rem[:idx] + rem[idx + 1 :], sign if idx % 2 == 0 else -sign)

        gen((), (0, 1, 2, 3), 1)
        acc = q3_zero
        for perm, sgn in perms:
            prod = (Fraction(sgn), Fraction(0))
            for i in range(4):
                prod = q3_mul(prod, M[i][perm[i]])
            acc = q3_add(acc, prod)
        return acc

    def build_T_kappa(kap):
        s3 = (Fraction(0), Fraction(1))
        z = q3_zero
        m1 = (Fraction(0), Fraction(1) - kap / 4)
        m2 = (Fraction(0), kap / 4)
        return [
            [m1, (kap / 2, Fraction(0)), z, (-Fraction(2) + kap / 4, Fraction(0))],
            [(-kap / 2, Fraction(0)), m2, (-Fraction(1) + kap / 4, Fraction(0)), z],
            [z, (Fraction(1) + kap / 4, Fraction(0)), (Fraction(0), -kap / 4), (kap / 2, Fraction(0))],
            [(kap / 4, Fraction(0)), z, (-kap / 2, Fraction(0)), (Fraction(0), -(Fraction(1) - kap / 4))],
        ]

    # Exact 5x5 grid check of det(r I_4 - T_kappa) over Q(sqrt(3))
    for kap in (Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)):
        Tk = build_T_kappa(kap)
        if kap == 1:
            assert Tk == T1
        for rv in (Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(2)):
            Mr = [[q3_sub((rv, Fraction(0)) if i == j else q3_zero, Tk[i][j]) for j in range(4)] for i in range(4)]
            got = q3_det4(Mr)
            exp = (rv**4 - 2 * (1 - kap) * rv**2 + (1 - kap) ** 2 - 4 * (1 - kap), Fraction(0))
            assert got == exp, (kap, rv, got, exp)

    N2 = q3_mm4(T1, T1)
    N3 = q3_mm4(N2, T1)
    N4 = q3_mm4(N3, T1)
    assert any(N3[i][j] != q3_zero for i in range(4) for j in range(4))
    assert all(N4[i][j] == q3_zero for i in range(4) for j in range(4))
    k_osc_bt = 3.0 * (math.sqrt(2.0) - 1.0)
    assert k_osc_bt < 1.5
    print("3b. Non-current quadratic (G=0, V=diag(1,0)) n=2 Bogdanov-Takens A_BT (b=1):")
    print("    Q_2(Y, k) = Y^2 - 4(1-k)Y + 16(1-k): benign k=-3 (exp 0, 1/2), BT k_*=1 (exp 1/4, 3/4)")
    print("    Exact Q(sqrt(3)) check on 4x4 real so(2,3) spinor T_k: det(rI-T_k) verified on 5x5 grid, T_1^3 != 0, T_1^4 = 0")
    print(f"    Contrast: b=0 -> static k_*=0.75 (eta=+3, beta=1/2); b=1 -> BT k_*=1 (eta=0, beta=1/4); b=sqrt(3) -> osc k_*={k_osc_bt:.4f} < k_stat=1.5 (beta=1/2)")

    # 3c. Unified Hermitian pencil integral formula cross-check
    def theta_integral_check(A, V, G, k):
        def det2(mat):
            return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]

        n_pts = 800
        du = math.pi / n_pts
        acc = 0.0
        for idx in range(n_pts):
            u = -0.5 * math.pi + (idx + 0.5) * du
            w = math.tan(u)
            sec2 = 1.0 + w * w
            AtA_f = [[sum(A[m][i] * A[m][j] for m in range(2)) for j in range(2)] for i in range(2)]
            S0 = [[A[j][i] - A[i][j] for j in range(2)] for i in range(2)]
            Sg = [[2.0 * (G[i][j] - G[j][i]) for j in range(2)] for i in range(2)]
            Mk = [[AtA_f[i][j] - 4 * k * V[i][j] + (w * w if i == j else 0.0) + 1j * w * (S0[i][j] + k * Sg[i][j]) for j in range(2)] for i in range(2)]
            M0 = [[AtA_f[i][j] + (w * w if i == j else 0.0) + 1j * w * S0[i][j] for j in range(2)] for i in range(2)]
            acc += math.log((det2(Mk) / det2(M0)).real) * sec2 * du
        return -acc / (4.0 * math.pi)

    def theta_alg(A, V, G, k):
        AtA_f = [[sum(A[m][i] * A[m][j] for m in range(2)) for j in range(2)] for i in range(2)]
        S0 = [[A[j][i] - A[i][j] for j in range(2)] for i in range(2)]
        Sg = [[2.0 * (G[i][j] - G[j][i]) for j in range(2)] for i in range(2)]
        s1 = S0[0][1] + k * Sg[0][1]
        M_f = [[AtA_f[i][j] - 4 * k * V[i][j] for j in range(2)] for i in range(2)]
        delta = M_f[0][0] * M_f[1][1] - M_f[0][1] * M_f[1][0]
        eta = M_f[0][0] + M_f[1][1] - s1 * s1
        s = math.sqrt(eta + 2.0 * math.sqrt(delta))
        return 0.5 * (A[0][0] + A[1][1] - s)

    A_bt = [[math.sqrt(3.0), -1.0], [1.0, math.sqrt(3.0)]]
    V1 = [[1.0, 0.0], [0.0, 0.0]]
    G0 = [[0.0, 0.0], [0.0, 0.0]]
    Gm = [[0.0, 1.0], [0.0, 0.0]]
    err_bt = abs(theta_integral_check(A_bt, V1, G0, 0.5) - theta_alg(A_bt, V1, G0, 0.5))
    err_mx = abs(theta_integral_check(A_bt, V1, Gm, 0.2) - theta_alg(A_bt, V1, Gm, 0.2))
    assert err_bt < 1e-10 and err_mx < 1e-10
    print(f"3c. Unified Hermitian pencil integral: |err(A_BT, k=0.5)| = {err_bt:.2e}, |err(mixed V,G, k=0.2)| = {err_mx:.2e}")

    # 3d. Boundary-basin preemption A_ind (G = 0, V = diag(1, -1))
    A_ind = [[Fraction(3, 5), Fraction(27, 50)], [Fraction(-21, 20), Fraction(7, 20)]]
    V_ind = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(-1)]]
    assert A_ind[0][0] + A_ind[1][1] > 0 and A_ind[0][0] * A_ind[1][1] - A_ind[0][1] * A_ind[1][0] > 0
    Af = [[float(x) for x in r] for r in A_ind]
    Vf = [[float(x) for x in r] for r in V_ind]
    At = [[Af[j][i] for j in range(2)] for i in range(2)]

    def mm2(X, Y):
        return [[sum(X[i][m] * Y[m][j] for m in range(2)) for j in range(2)] for i in range(2)]

    def det2(X):
        return X[0][0] * X[1][1] - X[0][1] * X[1][0]

    def inv2(X):
        d = det2(X)
        return [[X[1][1] / d, -X[0][1] / d], [-X[1][0] / d, X[0][0] / d]]

    def solve_Xm_Xp(kf):
        AtA_f = mm2(At, Af)
        w12 = Af[0][1] - Af[1][0]
        M_f = [[AtA_f[i][j] - 4 * kf * Vf[i][j] for j in range(2)] for i in range(2)]
        delta = det2(M_f)
        eta = M_f[0][0] + M_f[1][1] - w12 * w12
        if delta <= 0 or (eta <= 0 and eta * eta - 4 * delta >= 0):
            return None
        d = cmath.sqrt(eta * eta - 4 * delta)
        rs = [cmath.sqrt((eta + d) / 2), cmath.sqrt((eta - d) / 2)]
        H = [
            [-Af[0][0], -Af[0][1], -2.0, 0.0],
            [-Af[1][0], -Af[1][1], 0.0, -2.0],
            [2 * kf * Vf[0][0], 0.0, Af[0][0], Af[1][0]],
            [0.0, 2 * kf * Vf[1][1], Af[0][1], Af[1][1]],
        ]

        def graph_for(signs):
            vecs = []
            for sgn, r in zip(signs, rs):
                lam = sgn * r
                Mr = [[H[i][j] - (lam if i == j else 0.0) for j in range(4)] for i in range(4)]
                row = 0
                pivs = []
                for col in range(4):
                    piv = max(range(row, 4), key=lambda rr: abs(Mr[rr][col]))
                    if abs(Mr[piv][col]) < 1e-12:
                        continue
                    Mr[row], Mr[piv] = Mr[piv], Mr[row]
                    iv = 1.0 / Mr[row][col]
                    for cc in range(col, 4):
                        Mr[row][cc] *= iv
                    for rr in range(4):
                        if rr != row:
                            fac = Mr[rr][col]
                            for cc in range(col, 4):
                                Mr[rr][cc] -= fac * Mr[row][cc]
                    pivs.append(col)
                    row += 1
                free = [cc for cc in range(4) if cc not in pivs][0]
                vv = [0j] * 4
                vv[free] = 1.0
                for rr, cc in enumerate(pivs):
                    vv[cc] = -Mr[rr][free]
                vecs.append(vv)
            U = [[vecs[0][0], vecs[1][0]], [vecs[0][1], vecs[1][1]]]
            W = [[vecs[0][2], vecs[1][2]], [vecs[0][3], vecs[1][3]]]
            Ui = inv2(U)
            return [[(W[i][0] * Ui[0][j] + W[i][1] * Ui[1][j]).real for j in range(2)] for i in range(2)]

        Xm = graph_for((1, 1))
        Xp = graph_for((-1, -1))
        for X in (Xm, Xp):
            X2 = mm2(X, X)
            XA = mm2(X, Af)
            AtX = mm2(At, X)
            R = [[2 * X2[i][j] + XA[i][j] + AtX[i][j] + 2 * kf * Vf[i][j] for j in range(2)] for i in range(2)]
            assert max(abs(R[i][j]) for i in range(2) for j in range(2)) < 1e-12
        return Xm, Xp, det2(Xm), eta, delta

    res0 = solve_Xm_Xp(0.0)
    assert res0 is not None and res0[2] > 0 and res0[0][0][0] < 0
    k_test = 0.34
    Xm, Xp, detXm, eta_t, delta_t = solve_Xm_Xp(k_test)
    assert detXm < 0

    lo, hi = 0.30, 0.34
    for _ in range(50):
        mid = (lo + hi) / 2
        if solve_Xm_Xp(mid)[2] > 0:
            lo = mid
        else:
            hi = mid
    k_basin = (lo + hi) / 2
    lo, hi = 0.34, 0.40
    for _ in range(50):
        mid = (lo + hi) / 2
        if solve_Xm_Xp(mid) is not None:
            lo = mid
        else:
            hi = mid
    k_osc = (lo + hi) / 2
    assert k_basin < k_test < k_osc

    # Lyapunov identity linking modified covariance C_k to -X_-: M_k C_k + C_k M_k^T = 2I
    C_cov = inv2([[Xp[i][j] - Xm[i][j] for j in range(2)] for i in range(2)])
    M_eff = [[Af[i][j] + 2 * Xp[i][j] for j in range(2)] for i in range(2)]
    M_eff_T = [[M_eff[j][i] for j in range(2)] for i in range(2)]
    lyap = [[mm2(M_eff, C_cov)[i][j] + mm2(C_cov, M_eff_T)[i][j] for j in range(2)] for i in range(2)]
    lyap_err = max(abs(lyap[i][j] - (2.0 if i == j else 0.0)) for i in range(2) for j in range(2))
    assert lyap_err < 1e-12

    # Refined RK4 (dt = 0.0002) for inverse difference Z(t) = (X(t) - X_-)^{-1}
    K = [[-Af[i][j] - 2 * Xm[i][j] for j in range(2)] for i in range(2)]
    Kt = [[K[j][i] for j in range(2)] for i in range(2)]
    Z = inv2([[-Xm[i][j] for j in range(2)] for i in range(2)])
    dt = 0.0002
    t_star = None
    t_star_interp = None
    prev_det = det2(Z)
    for step in range(40000):
        def fZ(mat):
            Km = mm2(K, mat)
            mK = mm2(mat, Kt)
            return [[(2.0 if i == j else 0.0) - Km[i][j] - mK[i][j] for j in range(2)] for i in range(2)]

        k1 = fZ(Z)
        k2 = fZ([[Z[i][j] + 0.5 * dt * k1[i][j] for j in range(2)] for i in range(2)])
        k3 = fZ([[Z[i][j] + 0.5 * dt * k2[i][j] for j in range(2)] for i in range(2)])
        k4 = fZ([[Z[i][j] + dt * k3[i][j] for j in range(2)] for i in range(2)])
        Zn = [[Z[i][j] + dt * (k1[i][j] + 2 * k2[i][j] + 2 * k3[i][j] + k4[i][j]) / 6 for j in range(2)] for i in range(2)]
        cur_det = det2(Zn)
        if cur_det >= 0:
            t_star = (step + 1) * dt
            frac = (-prev_det) / (cur_det - prev_det)
            t_star_interp = (step + frac) * dt
            Z = Zn
            break
        prev_det = cur_det
        Z = Zn
    assert t_star is not None and t_star_interp is not None
    lam_min = 0.5 * ((Z[0][0] + Z[1][1]) - math.sqrt((Z[0][0] - Z[1][1]) ** 2 + 4 * Z[0][1] ** 2))
    assert abs(lam_min) < 1e-3

    # Direct Riccati flow dichotomy just below vs just above k_basin
    flow_msgs = []
    for label, kk in (("kb - 1e-4", k_basin - 1e-4), ("kb + 1e-4", k_basin + 1e-4)):
        _, Xpk, _, _, _ = solve_Xm_Xp(kk)
        X = [[0.0, 0.0], [0.0, 0.0]]
        dt_x = 0.005
        blew = False
        for step in range(20000):
            def fX(mat):
                m2 = mm2(mat, mat)
                mA = mm2(mat, Af)
                Atm = mm2(At, mat)
                return [[-2 * m2[i][j] - mA[i][j] - Atm[i][j] - 2 * kk * Vf[i][j] for j in range(2)] for i in range(2)]

            k1 = fX(X)
            k2 = fX([[X[i][j] + 0.5 * dt_x * k1[i][j] for j in range(2)] for i in range(2)])
            k3 = fX([[X[i][j] + 0.5 * dt_x * k2[i][j] for j in range(2)] for i in range(2)])
            k4 = fX([[X[i][j] + dt_x * k3[i][j] for j in range(2)] for i in range(2)])
            X = [[X[i][j] + dt_x * (k1[i][j] + 2 * k2[i][j] + 2 * k3[i][j] + k4[i][j]) / 6 for j in range(2)] for i in range(2)]
            if not math.isfinite(X[0][0]) or abs(X[0][0]) > 1e6:
                flow_msgs.append(f"{label} ({kk:.6f}): blew up at t ~ {(step + 1) * dt_x:.4f}")
                blew = True
                break
        if not blew:
            dist_Xp = max(abs(X[i][j] - Xpk[i][j]) for i in range(2) for j in range(2))
            assert dist_Xp < 1e-10
            flow_msgs.append(f"{label} ({kk:.6f}): converged to X_+ (max|X-X_+| = {dist_Xp:.2e})")

    t_star_1d = 0.5 * math.log(2.0)
    assert abs(1.0 - 2.0 * math.exp(-2.0 * t_star_1d)) < 1e-15
    print("3d. Boundary-basin preemption X_-(kappa) not< 0 strictly inside spectral interval:")
    print("    G=0, indefinite V=diag(1,-1), A_ind=[[3/5,27/50],[-21/20,7/20]]:")
    print(f"      k_basin = {k_basin:.6f} < k = {k_test:.2f} (det X_- = {detXm:.5f}, eta = {eta_t:.4f}, delta = {delta_t:.4f}) < k_osc = {k_osc:.6f}")
    print(f"      Lyapunov identity max|M_k C_k + C_k M_k^T - 2I| = {lyap_err:.2e}; C_k^-1 + 2 B_k^* = -X_-")
    print(f"      RK4 (dt={dt}) Z(t)=(X(t)-X_-)^{-1} hits det=0 at t_* ~ {t_star_interp:.6f} (discrete step {t_star:.4f}; u^T Z'(t_*) u = 2 > 0)")
    for msg in flow_msgs:
        print(f"      Riccati flow {msg}")
    print(f"    V=0, G=2, A=1 (n=1): P(r,k)=1-r^2 constant, k_basin=0.5, k_+=+inf; at k=1, Z(t)=1-2e^{{-2t}}=0 at t_*={t_star_1d:.6f}")


def run_all():
    section1_a3_and_taxonomy()
    section2_fuchs_and_nonforcing()
    section3_transitions()
    print("\nALL VERIFICATION CHECKS PASSED.")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "verify_scgf_singularities.txt")
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        buf = io.StringIO()
        old = sys.stdout
        sys.stdout = buf
        try:
            run_all()
        finally:
            sys.stdout = old
        got = buf.getvalue()
        with open(out_path, "r", encoding="utf-8") as fh:
            exp = fh.read()
        if got != exp:
            sys.stderr.write("MISMATCH against verify_scgf_singularities.txt!\n")
            sys.exit(1)
        print("CHECK OK: regenerated output matches verify_scgf_singularities.txt byte-for-byte.")
        return
    run_all()


if __name__ == "__main__":
    main()
