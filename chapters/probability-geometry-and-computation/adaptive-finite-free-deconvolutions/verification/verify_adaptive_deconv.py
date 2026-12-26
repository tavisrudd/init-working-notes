#!/usr/bin/env python3
"""Exact symbolic, high-precision quadrature, and fixed-seed Monte Carlo
verification for the chapter "Adaptive Finite Free Deconvolutions,
Selection-Bias Rigidity, and Coupled Stream-Function Policies".

Pure Python 3 standard library, single-threaded, deterministic.
Seed: 20261226.

Usage:
  python3 -B verify_adaptive_deconv.py > verify_adaptive_deconv.txt
  python3 -B verify_adaptive_deconv.py --check
"""

from contextlib import redirect_stdout
from decimal import Decimal, getcontext
from fractions import Fraction
import io
import math
import os
import random
import sys

getcontext().prec = 50


# =====================================================================
# Multivariate polynomial arithmetic over Fraction (sparse dict)
# =====================================================================

def mp_clean(poly):
    return {mon: coef for mon, coef in poly.items() if coef != 0}


def mp_add(lhs, rhs):
    out = dict(lhs)
    for mon, coef in rhs.items():
        out[mon] = out.get(mon, Fraction(0)) + coef
    return mp_clean(out)


def mp_sub(lhs, rhs):
    out = dict(lhs)
    for mon, coef in rhs.items():
        out[mon] = out.get(mon, Fraction(0)) - coef
    return mp_clean(out)


def mp_mul(lhs, rhs):
    out = {}
    for m_a, coef_a in lhs.items():
        for m_b, coef_b in rhs.items():
            mon = tuple(x + y for x, y in zip(m_a, m_b))
            out[mon] = out.get(mon, Fraction(0)) + coef_a * coef_b
    return mp_clean(out)


def mp_const(val, nvars):
    val = Fraction(val)
    if val == 0:
        return {}
    return {(0,) * nvars: val}


def mp_var(idx, nvars):
    mon = [0] * nvars
    mon[idx] = 1
    return {tuple(mon): Fraction(1)}


def mp_diff(poly, idx):
    out = {}
    for mon, coef in poly.items():
        if mon[idx] > 0:
            nmon = list(mon)
            nmon[idx] -= 1
            out[tuple(nmon)] = coef * mon[idx]
    return mp_clean(out)


def mp_det(mat):
    n = len(mat)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mp_sub(mp_mul(mat[0][0], mat[1][1]), mp_mul(mat[0][1], mat[1][0]))
    res = {}
    for col in range(n):
        if not mat[0][col]:
            continue
        sub = [[mat[row][j] for j in range(n) if j != col] for row in range(1, n)]
        term = mp_mul(mat[0][col], mp_det(sub))
        res = mp_add(res, term) if col % 2 == 0 else mp_sub(res, term)
    return res


# =====================================================================
# Rectangular finite free convolution helpers
# =====================================================================

def falling(z, k):
    res = Fraction(1)
    for j in range(k):
        res *= (z - j)
    return res


def rect_coef(i, j, p, qp):
    """Exact rectangular convolution coefficient; qp=None means infinity."""
    num = falling(Fraction(p), i + j)
    den = falling(Fraction(p), i) * falling(Fraction(p), j)
    if qp is not None:
        qp = Fraction(qp)
        num *= falling(qp, i + j)
        den *= falling(qp, i) * falling(qp, j)
    return num / den


_RECT_COEF_FLOAT_CACHE = {}


def rect_coef_float(i, j, p, qp):
    key = (i, j, p, qp)
    val = _RECT_COEF_FLOAT_CACHE.get(key)
    if val is None:
        val = float(rect_coef(i, j, p, qp))
        _RECT_COEF_FLOAT_CACHE[key] = val
    return val


def rect_conv_float(u, s, p, qp):
    uu = [1.0] + list(u)
    ss = [1.0] + list(s)
    out = []
    for k in range(1, p + 1):
        val = 0.0
        for j in range(k + 1):
            val += rect_coef_float(k - j, j, p, qp) * uu[k - j] * ss[j]
        out.append(val)
    return out


def rect_deconv_float(e, s, p, qp):
    """Inverse of rect_conv_float: recover u from e = u boxplus s."""
    u = [0.0] * p
    for k in range(1, p + 1):
        acc = e[k - 1] - s[k - 1]
        for j in range(1, k):
            acc -= rect_coef_float(k - j, j, p, qp) * s[j - 1] * u[k - j - 1]
        u[k - 1] = acc
    return u


def roots_to_e_float(roots):
    e = [1.0]
    for r in roots:
        ne = [0.0] * (len(e) + 1)
        for i, coef in enumerate(e):
            ne[i] += coef
            ne[i + 1] += coef * r
        e = ne
    return e[1:]


def disc_cubic(a, b, d):
    """Discriminant of x^3 + a x^2 + b x + d."""
    return a * a * b * b - 4 * b * b * b - 4 * a * a * a * d - 27 * d * d + 18 * a * b * d


def has_pos_simple_roots_cubic(u_one, u_two, u_three):
    """Exact check for x^3 - u_1 x^2 + u_2 x - u_3 in H_3((0, inf))."""
    return u_one > 0 and u_two > 0 and u_three > 0 and disc_cubic(-u_one, u_two, -u_three) > 0


# =====================================================================
# Gauss-Legendre quadrature and smooth C^inf cutoff (pure stdlib)
# =====================================================================

def gauss_legendre(n):
    nodes = []
    weights = []
    m = (n + 1) // 2
    for i in range(m):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(40):
            p_prev, p_curr = 1.0, x
            for k in range(2, n + 1):
                p_prev, p_curr = p_curr, ((2 * k - 1) * x * p_curr - (k - 1) * p_prev) / k
            dp = n * (x * p_curr - p_prev) / (x * x - 1.0)
            dx = p_curr / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        p_prev, p_curr = 1.0, x
        for k in range(2, n + 1):
            p_prev, p_curr = p_curr, ((2 * k - 1) * x * p_curr - (k - 1) * p_prev) / k
        dp = n * (x * p_curr - p_prev) / (x * x - 1.0)
        wt = 2.0 / ((1.0 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(wt)
        if i != n - 1 - i:
            nodes.append(x)
            weights.append(wt)
    pairs = sorted(zip(nodes, weights))
    return [pair[0] for pair in pairs], [pair[1] for pair in pairs]


def composite_gl_1d(fn, breaks, gn, gw):
    acc = 0.0
    for i in range(len(breaks) - 1):
        left, right = breaks[i], breaks[i + 1]
        if right <= left:
            continue
        mid, half = 0.5 * (left + right), 0.5 * (right - left)
        for x, w in zip(gn, gw):
            acc += half * w * fn(mid + half * x)
    return acc


def integrate_u_dim2(fn, u_one_breaks, u_two_subbreaks_fn, gn, gw, norm=4.0):
    """Integrate fn(u_1, u_2) * norm^{-1} e^{-u_1/2} du_2 du_1 over H_2((0, inf))."""
    def outer(u_one):
        lim = 0.25 * u_one * u_one
        br = u_two_subbreaks_fn(u_one, lim)
        val = composite_gl_1d(lambda u_two: fn(u_one, u_two), br, gn, gw)
        return math.exp(-0.5 * u_one) / norm * val
    return composite_gl_1d(outer, u_one_breaks, gn, gw)


def smooth_step(t):
    """C^inf transition function: 0 for t <= 0, 1 for t >= 1."""
    if t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    ea = math.exp(-1.0 / t)
    eb = math.exp(-1.0 / (1.0 - t))
    return ea / (ea + eb)


def make_smooth_ramp(hi_end, gn_r, gw_r):
    """C^inf ramp rho: rho(y)=y on [0, hi_end], 0 <= rho' <= 1,
    rho(R) subseteq [-0.5, hi_end + 0.5]."""
    def d_rho(t):
        if t <= -1.0 or t >= hi_end + 1.0:
            return 0.0
        if t < 0.0:
            return 1.0 - smooth_step(-t)
        if t <= hi_end:
            return 1.0
        return 1.0 - smooth_step(t - hi_end)

    def rho(y):
        if 0.0 <= y <= hi_end:
            return y
        if y > hi_end:
            top = min(y, hi_end + 1.0)
            return hi_end + composite_gl_1d(d_rho, [hi_end, top], gn_r, gw_r)
        bot = max(y, -1.0)
        return -composite_gl_1d(d_rho, [bot, 0.0], gn_r, gw_r)

    return rho, d_rho


def sample_wishart_e(rng, p, q):
    """Exact Bartlett decomposition for S ~ Wishart_p(q, I_p), returning e."""
    L = [[0.0] * p for _ in range(p)]
    for i in range(p):
        df = q - i
        L[i][i] = math.sqrt(2.0 * rng.gammavariate(0.5 * df, 1.0))
        for j in range(i):
            L[i][j] = rng.gauss(0.0, 1.0)
    S = [[sum(L[i][k] * L[j][k] for k in range(p)) for j in range(p)] for i in range(p)]
    if p == 2:
        return (S[0][0] + S[1][1], S[0][0] * S[1][1] - S[0][1] * S[1][0])
    if p == 3:
        e_one = S[0][0] + S[1][1] + S[2][2]
        e_two = (S[0][0] * S[1][1] - S[0][1] ** 2
                 + S[0][0] * S[2][2] - S[0][2] ** 2
                 + S[1][1] * S[2][2] - S[1][2] ** 2)
        e_three = (S[0][0] * (S[1][1] * S[2][2] - S[1][2] ** 2)
                   - S[0][1] * (S[0][1] * S[2][2] - S[1][2] * S[0][2])
                   + S[0][2] * (S[0][1] * S[1][2] - S[1][1] * S[0][2]))
        return (e_one, e_two, e_three)
    raise ValueError("Only p=2, 3 implemented")


def sample_goe_e_cubic(rng):
    """Exact GOE_3 (w(x) = e^{-x^2/4}) characteristic polynomial coefficients."""
    W = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        W[i][i] = rng.gauss(0.0, math.sqrt(2.0))
        for j in range(i + 1, 3):
            g = rng.gauss(0.0, 1.0)
            W[i][j] = g
            W[j][i] = g
    e_one = W[0][0] + W[1][1] + W[2][2]
    e_two = (W[0][0] * W[1][1] - W[0][1] ** 2
             + W[0][0] * W[2][2] - W[0][2] ** 2
             + W[1][1] * W[2][2] - W[1][2] ** 2)
    e_three = (W[0][0] * (W[1][1] * W[2][2] - W[1][2] ** 2)
               - W[0][1] * (W[0][1] * W[2][2] - W[1][2] * W[0][2])
               + W[0][2] * (W[0][1] * W[1][2] - W[1][1] * W[0][2]))
    return (e_one, e_two, e_three)


# =====================================================================
# Section 1: Exact symbolic Jacobian & structural identities (p=2,3,4)
# =====================================================================

def run_section_one():
    print("=== SECTION 1: Exact Symbolic Jacobian & Structural Identities (p=2,3,4) ===")

    # 1a. Triangular polynomial adaptive rules: det D_v Phi(v) == 1 identically
    for p in (2, 3, 4):
        for qp_tag, qp in (("p+1/2", Fraction(p) + Fraction(1, 2)), ("inf", None)):
            vs = [mp_var(i, p) for i in range(p)]
            u = [mp_add(vs[0], mp_const(2, p))]
            s = [mp_const(2, p)]
            for j in range(2, p + 1):
                sj = mp_const(Fraction(1, j), p)
                for i in range(j - 1):
                    coef = mp_const(Fraction(i + 1, 2 * j + 1), p)
                    sj = mp_add(sj, mp_mul(coef, u[i]))
                sj = mp_add(sj, mp_mul(mp_const(Fraction(1, 7), p), mp_mul(u[j - 2], u[j - 2])))
                s.append(sj)
                uk = vs[j - 1]
                for m in range(1, j):
                    cf = mp_const(rect_coef(j - m, m, p, qp), p)
                    uk = mp_add(uk, mp_mul(cf, mp_mul(s[m - 1], vs[j - m - 1])))
                uk = mp_add(uk, sj)
                u.append(uk)
            jac = [[mp_diff(u[r], col) for col in range(p)] for r in range(p)]
            det_j = mp_det(jac)
            assert det_j == mp_const(1, p)
            assert mp_sub(u[0], vs[0]) == mp_const(2, p)
            print(f"1a. p={p}, qp={qp_tag:5s}: det D_v Phi(v) == 1 EXACT, Phi_1 - v_1 == 2 EXACT")

    # 1b. Exact p=2 coupled Jacobian identity (symbolic in v_1, v_2, c)
    v_one, v_two, cvar = mp_var(0, 3), mp_var(1, 3), mp_var(2, 3)
    s_one_poly = mp_add(mp_const(2, 3), mp_add(mp_mul(mp_const(Fraction(1, 3), 3), v_one),
                        mp_add(mp_mul(mp_const(Fraction(1, 5), 3), v_two),
                               mp_mul(mp_const(Fraction(1, 7), 3), mp_mul(v_one, v_two)))))
    s_two_poly = mp_add(mp_const(Fraction(1, 2), 3), mp_add(mp_mul(mp_const(Fraction(2, 5), 3), v_one),
                        mp_add(mp_mul(mp_const(Fraction(3, 11), 3), v_two),
                               mp_mul(mp_const(Fraction(1, 13), 3), mp_mul(v_two, v_two)))))
    u_one_p = mp_add(v_one, s_one_poly)
    u_two_p = mp_add(v_two, mp_add(mp_mul(cvar, mp_mul(s_one_poly, v_one)), s_two_poly))
    det_direct = mp_det([[mp_diff(u_one_p, 0), mp_diff(u_one_p, 1)],
                         [mp_diff(u_two_p, 0), mp_diff(u_two_p, 1)]])
    one = mp_const(1, 3)
    det_formula = mp_add(
        mp_sub(mp_mul(mp_add(one, mp_diff(s_one_poly, 0)), mp_add(one, mp_diff(s_two_poly, 1))),
               mp_mul(mp_diff(s_one_poly, 1), mp_diff(s_two_poly, 0))),
        mp_mul(cvar, mp_mul(mp_sub(v_one, s_one_poly), mp_diff(s_one_poly, 1)))
    )
    assert det_direct == det_formula
    print("1b. p=2 coupled Jacobian identity (symbolic in v1, v2, c): EXACT match")

    # 1c. Exact determinant-only rule r = r(u_p) identity for p=2,3,4 at finite qp and qp=inf
    for p in (2, 3, 4):
        for qp_tag, qp in (("p+1/2", Fraction(p) + Fraction(1, 2)), ("inf", None)):
            us = [mp_var(i, p) for i in range(p)]
            up = us[p - 1]
            s_u = [mp_add(mp_const(Fraction(j + 1, 3), p),
                          mp_add(mp_mul(mp_const(Fraction(1, j + 2), p), up),
                                 mp_mul(mp_const(Fraction(1, 5 + j), p), mp_mul(up, up))))
                   for j in range(1, p + 1)]
            ds_u = [mp_diff(sj, p - 1) for sj in s_u]
            v = []
            for k in range(1, p + 1):
                vk = mp_sub(us[k - 1], s_u[k - 1])
                for j in range(1, k):
                    cf = mp_const(rect_coef(k - j, j, p, qp), p)
                    vk = mp_sub(vk, mp_mul(cf, mp_mul(s_u[j - 1], v[k - j - 1])))
                v.append(vk)
            jac_psi = [[mp_diff(v[r], col) for col in range(p)] for r in range(p)]
            det_psi = mp_det(jac_psi)
            rhs = mp_const(1, p)
            for j in range(1, p + 1):
                cf = mp_const(rect_coef(p - j, j, p, qp), p)
                vpj = mp_const(1, p) if j == p else v[p - j - 1]
                rhs = mp_sub(rhs, mp_mul(cf, mp_mul(ds_u[j - 1], vpj)))
            assert det_psi == rhs
            print(f"1c. p={p}, qp={qp_tag:5s} determinant-only r(u_p) Jacobian formula: EXACT match")

    # 1d. Exact adaptive diagonal multiplier Jacobian for p=3,4
    for p in (3, 4):
        vs = [mp_var(i, p) for i in range(p)]
        u = [vs[0]]
        mult_list = [mp_const(1, p)]
        for k in range(2, p + 1):
            mk = mp_const(Fraction(1, k), p)
            for i in range(k - 1):
                mk = mp_add(mk, mp_mul(mp_const(Fraction(i + 1, k + 3), p), u[i]))
            mult_list.append(mk)
            u.append(mp_mul(mk, vs[k - 1]))
        det_m = mp_det([[mp_diff(u[r], col) for col in range(p)] for r in range(p)])
        prod_m = mp_const(1, p)
        for mk in mult_list[1:]:
            prod_m = mp_mul(prod_m, mk)
        assert det_m == prod_m
        print(f"1d. p={p} adaptive diagonal multiplier det D_v Phi == prod_{{k=2}}^{p} c_k: EXACT match")

    # 1e. Exact trace-preserving rescaled heat flow A_hat_t on p=3 (Lemma 1b)
    u_one, u_two, u_three = Fraction(7), Fraction(11), Fraction(5)
    shift = Fraction(1, 5)
    t_val = Fraction(1, 100)
    q_one = u_one + 3 * shift
    q_two = u_two + 2 * shift * u_one + 3 * shift * shift
    q_three = u_three + shift * u_two + shift * shift * u_one + shift ** 3
    a_one = q_one
    a_two = q_two - 6 * t_val
    a_three = q_three - 2 * t_val * q_one
    gam = u_one / a_one
    ah_one = gam * a_one
    ah_two = gam ** 2 * a_two
    ah_three = gam ** 3 * a_three
    assert ah_one == u_one
    assert ah_two == gam ** 2 * (u_two + 2 * shift * u_one + 3 * shift * shift - 6 * t_val)
    assert ah_three == gam ** 3 * (u_three + shift * u_two + shift * shift * u_one + shift ** 3 - 2 * t_val * (u_one + 3 * shift))
    print(f"1e. p=3 rescaled fiber heat flow A_hat_t: e_1={ah_one}=={u_one}, diag=(gam^2, gam^3) with gam={gam}: EXACT")

    print()


# =====================================================================
# Section 2: Triangular adaptive deconvolution (p=2 quad, p=3 Bartlett MC)
# =====================================================================

def run_section_two():
    print("=== SECTION 2: Triangular Adaptive Deconvolution (p=2, p=3) ===")
    gn, gw = gauss_legendre(48)

    # 2a. p=2, q=3, finite qp=5 AND qp=infinity, discontinuous s_2(u_1) = 1_{u_1 < 5}
    for qp_tag, qp in (("5", 5.0), ("inf", None)):
        s_one_fix = 2.0
        u_one_br = [0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 14.0, 25.0, 45.0, 80.0]
        coeff_one_one = float(rect_coef(1, 1, 2, qp))

        def get_u_two_br(u_one, lim):
            if u_one <= s_one_fix:
                return [0.0, lim]
            v_one = u_one - s_one_fix
            s_two = 1.0 if u_one < 5.0 else 0.0
            lo = coeff_one_one * s_one_fix * v_one + s_two
            hi = lo + 0.25 * v_one * v_one
            return sorted({0.0, lim} | {x for x in (lo, hi) if 0.0 < x < lim})

        def eval_all(moment_fn):
            def inner(u_one, u_two):
                s_two = 1.0 if u_one < 5.0 else 0.0
                v_one, v_two = rect_deconv_float((u_one, u_two), (s_one_fix, s_two), 2, qp)
                if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                    return moment_fn(v_one, v_two)
                return 0.0
            return integrate_u_dim2(inner, u_one_br, get_u_two_br, gn, gw)

        prob = eval_all(lambda v_one, v_two: 1.0)
        ev_one = eval_all(lambda v_one, v_two: v_one) / prob
        ev_two = eval_all(lambda v_one, v_two: v_two) / prob
        ev_one_sq = eval_all(lambda v_one, v_two: v_one * v_one) / prob
        print(f"2a. p=2, q=3, qp={qp_tag:3s} (direct u-space quad, s1=2, s2=1_{{u1<5}}):")
        print(f"    P={prob:.12f} (e^-1={math.exp(-1):.12f}), E[v1|s]={ev_one:.10f} (6), "
              f"E[v2|s]={ev_two:.10f} (6), E[v1^2|s]={ev_one_sq:.10f} (48)")
        assert abs(prob - math.exp(-1.0)) < 1e-11
        assert abs(ev_one - 6.0) < 1e-10
        assert abs(ev_two - 6.0) < 1e-10
        assert abs(ev_one_sq - 48.0) < 1e-9

    # 2b. p=3, q=4, qp=5, triangular adaptive s_1=3, s_2(u_1), s_3(u_1, u_2)
    for triple in ((3.0, 2.75, 0.75), (3.0, 2.75, 0.72), (3.0, 2.125, 0.375), (3.0, 2.125, 0.30)):
        assert has_pos_simple_roots_cubic(*triple)

    rng = random.Random(20261226)
    n_mc = 60000
    hits = 0
    sv = [0.0, 0.0, 0.0]
    for _ in range(n_mc):
        u = sample_wishart_e(rng, 3, 4.0)
        s_two = 2.75 if u[0] < 12.0 else 2.125
        if u[0] < 12.0:
            s_three = 0.75 if u[1] < 35.0 else 0.72
        else:
            s_three = 0.375 if u[1] < 35.0 else 0.30
        v = rect_deconv_float(u, (3.0, s_two, s_three), 3, 5.0)
        if has_pos_simple_roots_cubic(v[0], v[1], v[2]):
            hits += 1
            for k in range(3):
                sv[k] += v[k]
    p_hat = hits / n_mc
    se_p = math.sqrt(p_hat * (1.0 - p_hat) / n_mc)
    e_hat = [x / hits for x in sv]
    p_exp = math.exp(-1.5)
    print(f"2b. p=3, q=4, qp=5 Bartlett MC (n={n_mc}, s1=3, adaptive s2(u1), s3(u1,u2)):")
    print(f"    P={p_hat:.5f} +/- {se_p:.5f} (e^-1.5={p_exp:.5f})")
    print(f"    E[v|s]=({e_hat[0]:.3f}, {e_hat[1]:.3f}, {e_hat[2]:.3f}) (exact: (12, 36, 24))")
    assert abs(p_hat - p_exp) < 4.0 * se_p
    assert abs(e_hat[0] - 12.0) < 0.3 and abs(e_hat[1] - 36.0) < 1.5 and abs(e_hat[2] - 24.0) < 2.0

    print()


# =====================================================================
# Section 3: Converse, regularity sharpness, coupled variable-s_1 rules,
#            non-triangular rearrangement, and selection-bias checks
# =====================================================================

def run_section_three():
    print("=== SECTION 3: Converse, Sharpness, Coupled Variable-s1 & Counterexamples ===")
    gn, gw = gauss_legendre(48)
    gn_r, gw_r = gauss_legendre(24)
    qp = 5.0
    coeff_one_one = float(rect_coef(1, 1, 2, qp))  # 2/5 = 0.4

    # 3a. Proposition 3(2) sharpness: globally Lipschitz C^0 non-injective folding s_1(u_1)
    m_tot = 2.0 * (math.exp(-1.0) - math.exp(-1.5))
    u_a = -2.0 * math.log(math.exp(-1.0) - m_tot / 6.0)
    u_b = -2.0 * math.log(math.exp(-1.0) - m_tot / 3.0)
    assert 2.0 < u_a < u_b < 3.0

    def map_lip(u_one):
        if u_one <= 2.0 or u_one >= 3.0:
            return u_one - 2.0
        if u_one <= u_a:
            mass = 2.0 * (math.exp(-1.0) - math.exp(-0.5 * u_one))
            return -2.0 * math.log(1.0 - 1.5 * math.e * mass)
        if u_one <= u_b:
            mass = 2.0 * (math.exp(-0.5 * u_a) - math.exp(-0.5 * u_one))
            return -2.0 * math.log(math.exp(-0.5) + 1.5 * math.e * mass)
        mass = 2.0 * (math.exp(-0.5 * u_b) - math.exp(-0.5 * u_one))
        return -2.0 * math.log(1.0 - 1.5 * math.e * mass)

    # Verify continuity at breakpoints, s_1 >= 0, and Lipschitz bound |T_1'| <= 3 sqrt(e)
    for pt in (2.0, u_a, u_b, 3.0):
        assert abs(map_lip(pt - 1e-12) - map_lip(pt + 1e-12)) < 1e-9
    max_abs_dt = 0.0
    max_abs_ds = 0.0
    min_s_lip = 1e9
    for k in range(1, 3000):
        u_one = 2.0 + k / 3000.0
        if any(abs(u_one - bp) < 1e-4 for bp in (u_a, u_b)):
            continue
        hh = 1e-7
        dt = (map_lip(u_one + hh) - map_lip(u_one - hh)) / (2.0 * hh)
        max_abs_dt = max(max_abs_dt, abs(dt))
        max_abs_ds = max(max_abs_ds, abs(1.0 - dt))
        min_s_lip = min(min_s_lip, u_one - map_lip(u_one))
    assert max_abs_dt <= 3.0 * math.sqrt(math.e)
    assert min_s_lip >= 1.0
    for k in range(1, 500):
        u_one = 0.01 * k
        assert u_one - map_lip(u_one) >= 0.0

    u_one_br_lip = [0.0, 2.0, u_a, u_b, 3.0, 6.0, 12.0, 22.0, 40.0, 80.0]

    def u_two_br_lip(u_one, lim):
        v_one = map_lip(u_one)
        if v_one <= 0.0:
            return [0.0, lim]
        s_one = u_one - v_one
        lo = coeff_one_one * s_one * v_one
        hi = lo + 0.25 * v_one * v_one
        return sorted({0.0, lim} | {x for x in (lo, hi) if 0.0 < x < lim})

    def eval_lip(fn):
        def inner(u_one, u_two):
            v_one = map_lip(u_one)
            s_one = u_one - v_one
            v_two = u_two - coeff_one_one * s_one * v_one
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0
        return integrate_u_dim2(inner, u_one_br_lip, u_two_br_lip, gn, gw)

    prob_lip = eval_lip(lambda v_one, v_two: 1.0)
    ev_one_lip = eval_lip(lambda v_one, v_two: v_one) / prob_lip
    ev_two_lip = eval_lip(lambda v_one, v_two: v_two) / prob_lip
    ees_lip = integrate_u_dim2(lambda u_one, u_two: math.exp(-0.5 * (u_one - map_lip(u_one))),
                               u_one_br_lip, lambda u_one, lim: [0.0, lim], gn, gw)
    print(f"3a. Globally Lipschitz C^0 non-injective s1(u1) (s2=0, u_a={u_a:.4f}, u_b={u_b:.4f}):")
    print(f"    max |T1'|={max_abs_dt:.4f} <= 3e^(1/2)={3.0 * math.sqrt(math.e):.4f}, "
          f"max |s1'|={max_abs_ds:.4f}, min s1 on (2,3)={min_s_lip:.4f}")
    print(f"    P={prob_lip:.12f} (e^-1={math.exp(-1):.12f}), E[v1|s]={ev_one_lip:.10f} (6), E[v2|s]={ev_two_lip:.10f} (6)")
    print(f"    E[exp(-s1/2)]={ees_lip:.10f} (diff={ees_lip - math.exp(-1):+.6f})")
    assert abs(prob_lip - math.exp(-1.0)) < 1e-11 and abs(ev_one_lip - 6.0) < 1e-10 and abs(ev_two_lip - 6.0) < 1e-10

    # Also verify piecewise-C^inf injective folding with kappa = 1/(e + sqrt(e))
    kap_pw = 1.0 / (math.e + math.sqrt(math.e))

    def map_pw(u_one):
        n = int(u_one // 2)
        rem = u_one - 2 * n
        if n >= 1 and rem < 1.0:
            m = n - 1
            x = u_one - (2 * m + 2)
            val = 1.0 - (math.exp(-1.0) - math.exp(-1.0 - 0.5 * x)) / kap_pw
            return 2 * m - 2.0 * math.log(max(val, 1e-15))
        return -1.0

    pw_br = [0.0, 2.0] + [float(k) for k in range(3, 65)] + [80.0]

    def eval_pw(fn):
        def inner(u_one, u_two):
            v_one = map_pw(u_one)
            if v_one <= 0.0:
                return 0.0
            s_one = u_one - v_one
            v_two = u_two - coeff_one_one * s_one * v_one
            if v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0

        def br_fn(u_one, lim):
            v_one = map_pw(u_one)
            if v_one <= 0.0:
                return [0.0, lim]
            s_one = u_one - v_one
            lo = coeff_one_one * s_one * v_one
            hi = lo + 0.25 * v_one * v_one
            return sorted({0.0, lim} | {x for x in (lo, hi) if 0.0 < x < lim})
        return integrate_u_dim2(inner, pw_br, br_fn, gn, gw)

    prob_pw = eval_pw(lambda v_one, v_two: 1.0)
    ev_one_pw = eval_pw(lambda v_one, v_two: v_one) / prob_pw
    ev_two_pw = eval_pw(lambda v_one, v_two: v_two) / prob_pw
    print(f"    Piecewise-C^inf s1(u1) (s2=0): P={prob_pw:.10f} (kap={kap_pw:.10f}), "
          f"E[v1|s]={ev_one_pw:.8f} (6), E[v2|s]={ev_two_pw:.8f} (6)")
    assert abs(prob_pw - kap_pw) < 1e-9 and abs(ev_one_pw - 6.0) < 1e-8 and abs(ev_two_pw - 6.0) < 1e-8

    # 3b. Construction 1: coupled variable s_1(u_1), s_2(u_1, u_2) with fixed beta = s_2^0 = 0.5
    #     and smooth C^inf ramp rho (matching the chapter statement literally)
    eps = 0.05
    s_two_base = 0.5
    rho_one, d_rho_one = make_smooth_ramp(2.0, gn_r, gw_r)
    assert abs(rho_one(3.0) - 2.5) < 1e-3 and abs(rho_one(-1.0) + 0.5) < 1e-3
    assert abs((rho_one(2.5) - 2.0) + rho_one(-0.5)) < 1e-12
    assert 0.0 <= d_rho_one(2.4) <= 1.0 and 0.0 <= d_rho_one(-0.4) <= 1.0

    def bump(t):
        if t <= 1.0 or t >= 2.0:
            return 0.0, 0.0
        return 16.0 * (t - 1.0) ** 2 * (2.0 - t) ** 2, 32.0 * (t - 1.0) * (2.0 - t) * (3.0 - 2.0 * t)

    def sig_one_fn(v_one):
        b, bp = bump(v_one)
        return 2.0 + eps * b, eps * bp

    def g_fwd(v_one):
        s, sp = sig_one_fn(v_one)
        return v_one + s, 1.0 + sp

    def g_inv(u_one):
        if u_one <= 3.0 or u_one >= 4.0:
            return u_one - 2.0
        lo, hi = 1.0, 2.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if g_fwd(mid)[0] < u_one:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def rule_first_coupled(u_one, u_two):
        if u_one <= 2.0:
            return (2.0, s_two_base)
        v_one = g_inv(u_one)
        s_one, sp_one = sig_one_fn(v_one)
        alpha = math.exp(0.5 * (s_one - 2.0)) / (1.0 + sp_one)
        tv_two = (u_two - coeff_one_one * s_one * v_one - s_two_base) / alpha
        s_two = (alpha - 1.0) * rho_one(tv_two) + s_two_base
        assert 0.0 < s_two < 0.25 * s_one * s_one, f"Inadmissible r=({s_one},{s_two}) at ({u_one},{u_two})"
        return (s_one, s_two)

    u_one_br_first = [0.0, 2.0, 3.0, 3.5, 4.0, 7.0, 13.0, 24.0, 45.0, 80.0]

    def u_two_br_first(u_one, lim):
        if u_one <= 2.0:
            return [0.0, lim]
        v_one = g_inv(u_one)
        s_one, sp_one = sig_one_fn(v_one)
        alpha = math.exp(0.5 * (s_one - 2.0)) / (1.0 + sp_one)
        lo = coeff_one_one * s_one * v_one + s_two_base
        hi = lo + alpha * 0.25 * v_one * v_one
        return sorted({0.0, lim} | {x for x in (lo, hi) if 0.0 < x < lim})

    def eval_first(fn):
        def inner(u_one, u_two):
            s_one, s_two = rule_first_coupled(u_one, u_two)
            v_one, v_two = rect_deconv_float((u_one, u_two), (s_one, s_two), 2, qp)
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0
        return integrate_u_dim2(inner, u_one_br_first, u_two_br_first, gn, gw)

    prob_first = eval_first(lambda v_one, v_two: 1.0)
    ev_one_first = eval_first(lambda v_one, v_two: v_one) / prob_first
    ev_two_first = eval_first(lambda v_one, v_two: v_two) / prob_first
    ev_one_sq_first = eval_first(lambda v_one, v_two: v_one * v_one) / prob_first
    ees_first = integrate_u_dim2(lambda u_one, u_two: math.exp(-0.5 * rule_first_coupled(u_one, u_two)[0]),
                                 u_one_br_first, lambda u_one, lim: [0.0, lim], gn, gw)
    print("3b. Coupled variable s1(u1), s2(u1,u2) (p=2, q=3, qp=5, eps=0.05, beta=0.5, smooth rho):")
    print(f"    P={prob_first:.12f} (e^-1={math.exp(-1):.12f}), E[v1|s]={ev_one_first:.10f} (6), "
          f"E[v2|s]={ev_two_first:.10f} (6), E[v1^2|s]={ev_one_sq_first:.10f} (48)")
    print(f"    E[exp(-s1/2)]={ees_first:.10f} < e^-1 (diff={ees_first - math.exp(-1):+.6f})")
    assert abs(prob_first - math.exp(-1.0)) < 1e-11 and abs(ev_one_first - 6.0) < 1e-10
    assert abs(ev_two_first - 6.0) < 1e-10 and abs(ev_one_sq_first - 48.0) < 1e-9
    assert ees_first < math.exp(-1.0) - 1e-4

    # 3c. Construction 2: coupled variable s_1(u_2) ONLY, s_2(u_1, u_2)
    #     p=2 exact (v_1, u_2) AND (u_1, u_2) with exact breakpoints 2 sqrt(10), 2 sqrt(10.5), 2 sqrt(11),
    #     plus smooth rho, exact 1D marginal for E[exp(-s_1/2)], and p=3 Bartlett MC check!
    eps_two = 1.0
    v_max_two = 12.0 / (1.9 * coeff_one_one)  # 12 / 0.76 = 15.78947... < 16
    rho_two, _ = make_smooth_ramp(v_max_two, gn_r, gw_r)

    def h_and_antideriv(u_two):
        if u_two <= 10.0 or u_two >= 11.0:
            return 0.0, 0.0
        y = u_two - 10.0
        return y * y * (1.0 - y) ** 2 * (0.5 - y), (y ** 3) * (1.0 - y) ** 3 / 6.0

    def rule_input_u_two(u_one, u_two):
        hv, antih = h_and_antideriv(u_two)
        if hv == 0.0 and antih == 0.0:
            return (2.0, 0.5)
        s_one = 2.0 - 2.0 * math.log(1.0 + eps_two * hv)
        v_one = u_one - s_one
        s_two = 0.5 - eps_two * antih - coeff_one_one * rho_two(v_one) * (s_one - 2.0)
        assert 0.0 < s_two < 0.25 * s_one * s_one, f"Inadmissible r=({s_one},{s_two}) at ({u_one},{u_two})"
        return (s_one, s_two)

    u_one_br_second = sorted([
        0.0, 2.0, 2.0 * math.sqrt(10.0), 2.0 * math.sqrt(10.5), 2.0 * math.sqrt(11.0),
        2.0 + (-4.0 * coeff_one_one + math.sqrt(16.0 * coeff_one_one * coeff_one_one + 4.0 * 9.5)),
        2.0 + (-4.0 * coeff_one_one + math.sqrt(16.0 * coeff_one_one * coeff_one_one + 4.0 * 10.5)),
        2.0 + 9.5 / (2.0 * coeff_one_one),
        2.0 + 10.5 / (2.0 * coeff_one_one),
        10.0, 18.0, 30.0, 45.0, 80.0
    ])

    def u_two_br_second(u_one, lim):
        pts = {0.0, lim}
        for x in (10.0, 10.5, 11.0):
            if 0.0 < x < lim:
                pts.add(x)
        if u_one > 2.0:
            v_one = u_one - 2.0
            for x in (2.0 * coeff_one_one * v_one + 0.5, 2.0 * coeff_one_one * v_one + 0.5 + 0.25 * v_one * v_one):
                if 0.0 < x < lim:
                    pts.add(x)
        left, right = max(0.0, 10.0), min(lim, 11.0)
        if right > left:
            for sgn_bound in (0, 1):
                def boundary_fn(u_two):
                    s_one, s_two = rule_input_u_two(u_one, u_two)
                    v_one = u_one - s_one
                    v_two = u_two - coeff_one_one * s_one * v_one - s_two
                    return v_two if sgn_bound == 0 else v_two - 0.25 * v_one * v_one
                prev_u = left
                prev_g = boundary_fn(left)
                for k in range(1, 25):
                    cu = left + (right - left) * k / 24.0
                    cg = boundary_fn(cu)
                    if prev_g * cg <= 0.0:
                        lo, hi, gl = prev_u, cu, prev_g
                        for _ in range(45):
                            mid = 0.5 * (lo + hi)
                            gm = boundary_fn(mid)
                            if gl * gm <= 0.0:
                                hi = mid
                            else:
                                lo, gl = mid, gm
                        root = 0.5 * (lo + hi)
                        if 0.0 < root < lim:
                            pts.add(root)
                    prev_u, prev_g = cu, cg
        return sorted(pts)

    def eval_second(fn):
        def inner(u_one, u_two):
            s_one, s_two = rule_input_u_two(u_one, u_two)
            v_one, v_two = rect_deconv_float((u_one, u_two), (s_one, s_two), 2, qp)
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0
        return integrate_u_dim2(inner, u_one_br_second, u_two_br_second, gn, gw)

    prob_second = eval_second(lambda v_one, v_two: 1.0)
    ev_one_second = eval_second(lambda v_one, v_two: v_one) / prob_second
    ev_two_second = eval_second(lambda v_one, v_two: v_two) / prob_second
    # Exact 1D marginal of u_2: g_{U_2}(u_2) = (1/2) e^{-sqrt(u_2)}
    ees_second_exact = composite_gl_1d(
        lambda u_two: math.exp(-0.5 * (2.0 - 2.0 * math.log(1.0 + eps_two * h_and_antideriv(u_two)[0])))
        * 0.5 * math.exp(-math.sqrt(u_two)),
        [0.0, 1.0, 4.0, 10.0, 10.5, 11.0, 25.0, 60.0, 150.0, 400.0, 1000.0],
        gn, gw
    )
    gn_hi, gw_hi = gauss_legendre(64)

    def eval_second_v_one_u_two(fn):
        u_two_br = [0.0, 0.5, 2.0, 5.0, 10.0, 10.5, 11.0, 16.0, 30.0, 60.0, 120.0, 250.0, 500.0, 1000.0, 1800.0]

        def outer(u_two):
            hv, antih = h_and_antideriv(u_two)
            s_one = 2.0 - 2.0 * math.log(1.0 + eps_two * hv)
            v_two_base = u_two - 0.5 + eps_two * antih
            if v_two_base <= 0.0:
                return 0.0
            v_one_hi = v_two_base / (2.0 * coeff_one_one)
            v_one_lo = -4.0 * coeff_one_one + math.sqrt(16.0 * coeff_one_one * coeff_one_one + 4.0 * v_two_base)
            if v_one_hi <= v_one_lo:
                return 0.0
            val = composite_gl_1d(
                lambda v_one: math.exp(-0.5 * (v_one + s_one)) * fn(v_one, v_two_base - 2.0 * coeff_one_one * v_one),
                [v_one_lo, v_one_hi], gn_hi, gw_hi
            )
            return val / 4.0
        return composite_gl_1d(outer, u_two_br, gn_hi, gw_hi)

    prob_second_ex = eval_second_v_one_u_two(lambda v_one, v_two: 1.0)
    ev_one_second_ex = eval_second_v_one_u_two(lambda v_one, v_two: v_one) / prob_second_ex
    ev_two_second_ex = eval_second_v_one_u_two(lambda v_one, v_two: v_two) / prob_second_ex
    print("3c. Coupled s1(u2) ONLY, s2(u1,u2) (p=2, q=3, qp=5, eps=1.0, smooth rho, [10,11]):")
    print(f"    (v1,u2) exact: P={prob_second_ex:.12f} (e^-1={math.exp(-1):.12f}), "
          f"E[v1|s]={ev_one_second_ex:.10f} (6), E[v2|s]={ev_two_second_ex:.10f} (6)")
    print(f"    (u1,u2) quad:  P={prob_second:.12f}, E[v1|s]={ev_one_second:.10f}, E[v2|s]={ev_two_second:.10f}")
    print(f"    E[exp(-s1/2)]={ees_second_exact:.10f} > e^-1 (diff={ees_second_exact - math.exp(-1):+.6e})")
    assert abs(prob_second_ex - math.exp(-1.0)) < 1e-11
    assert abs(ev_one_second_ex - 6.0) < 1e-10 and abs(ev_two_second_ex - 6.0) < 1e-10
    assert abs(prob_second - math.exp(-1.0)) < 1e-10
    assert ees_second_exact > math.exp(-1.0) + 1e-7

    # Also verify general-p upgrade of Construction 2 at p=3, qp=5 (r_0 roots 1/3, 2/3, 1 -> s=(2, 11/9, 2/9))
    coef_p_three = float(rect_coef(1, 1, 3, 5.0))
    v_max_p_three = 12.0 / (1.9 * coef_p_three)
    rho_p_three, _ = make_smooth_ramp(v_max_p_three, gn_r, gw_r)
    s_two_p_three = 11.0 / 9.0
    s_three_p_three = 2.0 / 9.0
    eps_p_three = 0.1
    # Strict admissibility across [10, 11] and rho in [-0.5, v_max_p_three + 0.5]
    for i in range(101):
        u_two = 10.0 + i * 0.01
        hv, antih = h_and_antideriv(u_two)
        s_one = 2.0 - 2.0 * math.log(1.0 + eps_p_three * hv)
        assert s_one > 1.9
        for rv in (-0.5, 0.0, v_max_p_three, v_max_p_three + 0.5):
            s_two = s_two_p_three - eps_p_three * antih - coef_p_three * rv * (s_one - 2.0)
            assert has_pos_simple_roots_cubic(s_one, s_two, s_three_p_three)
    # Check Jacobian ratio == 1 on p=3 grid and test E[exp(-s1/2)] via Bartlett MC
    rng_p_three = random.Random(20261226)
    max_jac_p_three = 0.0
    for _ in range(200):
        u_one = rng_p_three.uniform(2.5, 14.0)
        u_two = rng_p_three.uniform(10.05, 10.95)
        u_three = rng_p_three.uniform(0.1, 3.0)
        hd = 1e-6

        def psi_p_three(a_one, a_two, a_three):
            hv, antih = h_and_antideriv(a_two)
            s_one = 2.0 - 2.0 * math.log(1.0 + eps_p_three * hv)
            v_one = a_one - s_one
            s_two = s_two_p_three - eps_p_three * antih - coef_p_three * v_one * (s_one - 2.0)
            return rect_deconv_float((a_one, a_two, a_three), (s_one, s_two, s_three_p_three), 3, 5.0)

        p0 = psi_p_three(u_one, u_two, u_three)
        cols = []
        for idx in range(3):
            args_p = [u_one, u_two, u_three]
            args_m = [u_one, u_two, u_three]
            args_p[idx] += hd
            args_m[idx] -= hd
            pp = psi_p_three(*args_p)
            pm = psi_p_three(*args_m)
            cols.append([(pp[r] - pm[r]) / (2.0 * hd) for r in range(3)])
        det_psi = (cols[0][0] * (cols[1][1] * cols[2][2] - cols[1][2] * cols[2][1])
                   - cols[1][0] * (cols[0][1] * cols[2][2] - cols[0][2] * cols[2][1])
                   + cols[2][0] * (cols[0][1] * cols[1][2] - cols[0][2] * cols[1][1]))
        hv = h_and_antideriv(u_two)[0]
        s_one = 2.0 - 2.0 * math.log(1.0 + eps_p_three * hv)
        ratio = (math.exp(-0.5 * u_one) / det_psi) / (math.exp(-1.0) * math.exp(-0.5 * p0[0]))
        max_jac_p_three = max(max_jac_p_three, abs(ratio - 1.0))
    assert max_jac_p_three < 1e-8
    hits_p_three = 0
    n_mc_p_three = 40000
    sv_p_three = [0.0, 0.0, 0.0]
    for _ in range(n_mc_p_three):
        u = sample_wishart_e(rng_p_three, 3, 4.0)
        hv, antih = h_and_antideriv(u[1])
        s_one = 2.0 - 2.0 * math.log(1.0 + eps_p_three * hv)
        v_one = u[0] - s_one
        s_two = s_two_p_three - eps_p_three * antih - coef_p_three * rho_p_three(v_one) * (s_one - 2.0)
        v = rect_deconv_float(u, (s_one, s_two, s_three_p_three), 3, 5.0)
        if has_pos_simple_roots_cubic(*v):
            hits_p_three += 1
            for k in range(3):
                sv_p_three[k] += v[k]
    p_p_three = hits_p_three / n_mc_p_three
    se_p_three = math.sqrt(p_p_three * (1.0 - p_p_three) / n_mc_p_three)
    assert abs(p_p_three - math.exp(-1.0)) < 4.0 * se_p_three
    print(f"    General-p check (p=3, q=4, qp=5): strict H_3 admissibility OK, "
          f"max |Jac ratio - 1|={max_jac_p_three:.3e}")
    print(f"    p=3 Bartlett MC (n={n_mc_p_three}): P={p_p_three:.5f} +/- {se_p_three:.5f} "
          f"(e^-1={math.exp(-1):.5f}), E[v|s]=({sv_p_three[0]/hits_p_three:.2f}, "
          f"{sv_p_three[1]/hits_p_three:.2f}, {sv_p_three[2]/hits_p_three:.2f}) [(12,36,24)]")

    # 3d. Construction 3: Stream-function potential F = F_0 + eps * G(u_1, v_2)
    eps_three = 0.002

    def g_one_fn(u_one):
        if u_one <= 4.0 or u_one >= 5.0:
            return 0.0, 0.0
        x = u_one - 4.0
        return 16.0 * x * x * (1.0 - x) ** 2, 32.0 * x * (1.0 - x) * (1.0 - 2.0 * x)

    def g_two_fn(v_two):
        if v_two <= 0.5 or v_two >= 0.9:
            return 0.0, 0.0
        y = (v_two - 0.5) / 0.4
        return 16.0 * y * y * (1.0 - y) ** 2, (32.0 / 0.4) * y * (1.0 - y) * (1.0 - 2.0 * y)

    def stream_from_u_one_v_two(u_one, v_two):
        g_one, g_one_p = g_one_fn(u_one)
        g_two, g_two_p = g_two_fn(v_two)
        dg_du_one = g_one_p * g_two
        dg_dv_two = g_one * g_two_p
        s_one = 2.0 + 2.0 * math.log(1.0 - 0.5 * eps_three * math.exp(0.5 * u_one) * dg_dv_two)
        v_one = u_one - s_one
        u_two = v_two + 2.0 * coeff_one_one * (u_one - 2.0) + 0.5 + eps_three * math.exp(0.5 * u_one) * dg_du_one
        s_two = 0.5 + eps_three * math.exp(0.5 * u_one) * dg_du_one + coeff_one_one * (2.0 * (u_one - 2.0) - s_one * v_one)
        return v_one, u_two, s_one, s_two

    max_jac_err = 0.0
    for i in range(1, 20):
        u_one = 4.0 + i * 0.05
        for j in range(1, 20):
            v_two = 0.5 + j * 0.02
            v_one, u_two, s_one, s_two = stream_from_u_one_v_two(u_one, v_two)
            assert s_one > 0.0 and 0.0 < s_two < 0.25 * s_one * s_one
            assert v_one > 0.0 and 0.0 < v_two < 0.25 * v_one * v_one
            hd = 1e-6
            vp_one, _, _, _ = stream_from_u_one_v_two(u_one + hd, v_two)
            vm_one, _, _, _ = stream_from_u_one_v_two(u_one - hd, v_two)
            dv_one_du_one = (vp_one - vm_one) / (2.0 * hd)
            _, up_two, _, _ = stream_from_u_one_v_two(u_one, v_two + hd)
            _, um_two, _, _ = stream_from_u_one_v_two(u_one, v_two - hd)
            du_two_dv_two = (up_two - um_two) / (2.0 * hd)
            assert dv_one_du_one > 0.0 and du_two_dv_two > 0.0
            ratio = (math.exp(-0.5 * u_one) * du_two_dv_two) / (math.exp(-1.0) * math.exp(-0.5 * v_one) * dv_one_du_one)
            max_jac_err = max(max_jac_err, abs(ratio - 1.0))

    s_one_at_45_06 = stream_from_u_one_v_two(4.5, 0.6)[2]
    s_one_at_45_08 = stream_from_u_one_v_two(4.5, 0.8)[2]
    s_one_at_42_06 = stream_from_u_one_v_two(4.2, 0.6)[2]
    assert abs(s_one_at_45_06 - s_one_at_45_08) > 1e-3 and abs(s_one_at_45_06 - s_one_at_42_06) > 1e-3

    def stream_rule(u_one, u_two):
        if u_one <= 4.0 or u_one >= 5.0:
            return (2.0, 0.5)
        u_two_lo = 0.5 + 2.0 * coeff_one_one * (u_one - 2.0) + 0.5
        u_two_hi = 0.9 + 2.0 * coeff_one_one * (u_one - 2.0) + 0.5
        if u_two <= u_two_lo or u_two >= u_two_hi:
            return (2.0, 0.5)
        lo, hi = 0.5, 0.9
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if stream_from_u_one_v_two(u_one, mid)[1] < u_two:
                lo = mid
            else:
                hi = mid
        _, _, s_one, s_two = stream_from_u_one_v_two(u_one, 0.5 * (lo + hi))
        return (s_one, s_two)

    u_one_br_st = [0.0, 2.0, 4.0, 4.5, 5.0, 9.0, 16.0, 28.0, 45.0, 80.0]

    def u_two_br_st(u_one, lim):
        pts = {0.0, lim}
        if u_one > 2.0:
            base = 2.0 * coeff_one_one * (u_one - 2.0) + 0.5
            for x in (base, base + 0.5, base + 0.7, base + 0.9, base + 0.25 * (u_one - 2.0) ** 2):
                if 0.0 < x < lim:
                    pts.add(x)
        return sorted(pts)

    def eval_st(fn):
        def inner(u_one, u_two):
            s_one, s_two = stream_rule(u_one, u_two)
            v_one, v_two = rect_deconv_float((u_one, u_two), (s_one, s_two), 2, qp)
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0
        return integrate_u_dim2(inner, u_one_br_st, u_two_br_st, gn, gw)

    prob_st = eval_st(lambda v_one, v_two: 1.0)
    ev_one_st = eval_st(lambda v_one, v_two: v_one) / prob_st
    ev_two_st = eval_st(lambda v_one, v_two: v_two) / prob_st
    ees_st = integrate_u_dim2(lambda u_one, u_two: math.exp(-0.5 * stream_rule(u_one, u_two)[0]),
                              u_one_br_st, u_two_br_st, gn, gw)
    print("3d. Stream-function policy F = F0 + 0.002*g1(u1)*g2(v2) (both u1, u2 affect s1):")
    print(f"    s1|_(u1,v2)=(4.5,0.6)={s_one_at_45_06:.6f}, s1|_(u1,v2)=(4.5,0.8)={s_one_at_45_08:.6f}, "
          f"s1|_(u1,v2)=(4.2,0.6)={s_one_at_42_06:.6f}")
    print(f"    max |Jacobian ratio - 1| = {max_jac_err:.3e}")
    print(f"    P={prob_st:.12f} (e^-1={math.exp(-1):.12f}), E[v1|s]={ev_one_st:.10f} (6), E[v2|s]={ev_two_st:.10f} (6)")
    print(f"    E[exp(-s1/2)]={ees_st:.10f} (diff={ees_st - math.exp(-1):+.6e})")
    assert max_jac_err < 1e-8
    assert abs(prob_st - math.exp(-1.0)) < 1e-10 and abs(ev_one_st - 6.0) < 1e-9 and abs(ev_two_st - 6.0) < 1e-9

    # 3e. Construction 4: Non-triangular fixed-s_1=2 slice rearrangement at qp=5 AND qp=inf
    def check_rearr_slice(v_one):
        length = 0.25 * v_one * v_one
        tot_len = 0.0
        tot_v_two = 0.0
        kmax = int(math.ceil(2.0 * (length + 1.0))) + 2
        for k in range(kmax):
            left, right = 0.5 * k, 0.5 * (k + 1)
            if k % 2 == 0:
                la, lb = max(left, 0.0), min(right, length)
            else:
                if k == 1:
                    continue
                la, lb = max(left - 1.0, 0.0), min(right - 1.0, length)
            if lb > la:
                tot_len += (lb - la)
                tot_v_two += 0.5 * (lb * lb - la * la)
        assert abs(tot_len - length) < 1e-12
        assert abs(tot_v_two - 0.5 * length * length) < 1e-12

    for test_v_one in (0.3, 1.0, 1.7, 2.5, 4.3, 7.8):
        check_rearr_slice(test_v_one)

    for qp_tag, qp_val in (("5", 5.0), ("inf", None)):
        coeff_r = float(rect_coef(1, 1, 2, qp_val))
        rng_r = random.Random(20261226)
        n_mc_r = 40000
        hits_r = 0
        sv_one_r = sv_two_r = 0.0
        for _ in range(n_mc_r):
            u_one, u_two = sample_wishart_e(rng_r, 2, 3.0)
            v_one = u_one - 2.0
            w = u_two - 2.0 * coeff_r * v_one
            s_two = 1.0 if (w >= 0.0 and int(math.floor(2.0 * w)) % 2 == 1) else 0.0
            v_two = w - s_two
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                hits_r += 1
                sv_one_r += v_one
                sv_two_r += v_two
        pr_hat = hits_r / n_mc_r
        se_r = math.sqrt(pr_hat * (1.0 - pr_hat) / n_mc_r)
        print(f"3e. Non-triangular fixed-s1=2 slice rearrangement (qp={qp_tag:3s}, s2 in {{0,1}}):")
        print(f"    exact slice measure & first moment OK (err < 1e-12); "
              f"MC (n={n_mc_r}): P={pr_hat:.5f} +/- {se_r:.5f} (e^-1={math.exp(-1):.5f}), "
              f"E[v1|s]={sv_one_r/hits_r:.3f} (6), E[v2|s]={sv_two_r/hits_r:.3f} (6)")
        assert abs(pr_hat - math.exp(-1.0)) < 4.0 * se_r

    # 3f. Selection-bias counterexamples (p=2, q=3, qp=5)
    #     (i) s_1(u_1) = 2 * 1_{u_1 > 4}, s_2 = 0 — exact analytical + direct 2D GL cross-check
    prob_b_one_ex = 1.0 - 2.5 * math.exp(-2.0)
    ees_b_one = 1.0 - 5.0 * math.exp(-2.0) + 5.0 * math.exp(-3.0)
    ev_one_b_one_ex = (6.0 - 22.0 * math.exp(-2.0)) / prob_b_one_ex

    def eval_b_one(fn):
        def inner(u_one, u_two):
            s_one = 2.0 if u_one > 4.0 else 0.0
            v_one, v_two = rect_deconv_float((u_one, u_two), (s_one, 0.0), 2, qp)
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0

        def br_fn(u_one, lim):
            if u_one <= 4.0:
                return [0.0, lim]
            v_one = u_one - 2.0
            lo = 2.0 * coeff_one_one * v_one
            hi = lo + 0.25 * v_one * v_one
            return sorted({0.0, lim} | {x for x in (lo, hi) if 0.0 < x < lim})
        return integrate_u_dim2(inner, [0.0, 2.0, 4.0, 8.0, 16.0, 32.0, 60.0, 100.0], br_fn, gn, gw)

    prob_b_one_q = eval_b_one(lambda v_one, v_two: 1.0)
    ev_one_b_one_q = eval_b_one(lambda v_one, v_two: v_one) / prob_b_one_q
    assert abs(prob_b_one_q - prob_b_one_ex) < 1e-11
    assert abs(ev_one_b_one_q - ev_one_b_one_ex) < 1e-11
    print("3f. Selection-bias counterexample (i) s1(u1)=2*1_{u1>4}, s2=0 (exact + 2D GL):")
    print(f"    P={prob_b_one_ex:.8f} (quad err={abs(prob_b_one_q - prob_b_one_ex):.2e}) != "
          f"E[e^-s1/2]={ees_b_one:.8f} (diff={prob_b_one_ex - ees_b_one:+.6f})")
    print(f"    E[v1|s]={ev_one_b_one_ex:.8f} (quad err={abs(ev_one_b_one_q - ev_one_b_one_ex):.2e}) != 6")
    assert abs(prob_b_one_ex - ees_b_one) > 0.05 and abs(ev_one_b_one_ex - 6.0) > 0.5

    #     (ii) s_1(u_2) = 2 * 1_{u_2 > 1}, s_2 = 0 — include exact outer kinks
    kink_a = 2.0 + (-4.0 * coeff_one_one + math.sqrt(16.0 * coeff_one_one * coeff_one_one + 4.0))
    kink_b = 2.0 + 1.0 / (2.0 * coeff_one_one)  # 3.25

    def u_two_br_b_two(u_one, lim):
        pts = {0.0, lim}
        if 1.0 < lim:
            pts.add(1.0)
        if u_one > 2.0:
            v_one = u_one - 2.0
            lo = 2.0 * coeff_one_one * v_one
            hi = lo + 0.25 * v_one * v_one
            for x in (lo, hi):
                if 0.0 < x < lim:
                    pts.add(x)
        return sorted(pts)

    def eval_b_two(fn):
        def inner(u_one, u_two):
            s_one = 2.0 if u_two > 1.0 else 0.0
            v_one, v_two = rect_deconv_float((u_one, u_two), (s_one, 0.0), 2, qp)
            if v_one > 0.0 and v_two > 0.0 and v_one * v_one > 4.0 * v_two:
                return fn(v_one, v_two)
            return 0.0
        u_one_br = [0.0, 2.0, kink_a, kink_b, 4.0, 8.0, 16.0, 30.0, 45.0, 80.0, 120.0]
        return integrate_u_dim2(inner, u_one_br, u_two_br_b_two, gn_hi, gw_hi)

    def eval_b_two_v_one_u_two(fn):
        # Substitute u_2 = t^2 (du_2 = 2t dt) to remove the sqrt(u_2) singularity at 0.
        def outer_lo(t):
            u_two = t * t
            v_one_lo = 2.0 * t
            return 2.0 * t * composite_gl_1d(
                lambda v_one: math.exp(-0.5 * v_one) / 4.0 * fn(v_one, u_two),
                [v_one_lo, v_one_lo + 4.0, v_one_lo + 12.0, v_one_lo + 28.0, v_one_lo + 60.0, v_one_lo + 100.0],
                gn_hi, gw_hi
            )

        def outer_hi(t):
            u_two = t * t
            v_one_lo = max(
                0.0,
                2.0 * t - 2.0,
                -4.0 * coeff_one_one + math.sqrt(16.0 * coeff_one_one * coeff_one_one + 4.0 * u_two)
            )
            v_one_hi = u_two / (2.0 * coeff_one_one)
            if v_one_hi <= v_one_lo:
                return 0.0
            return 2.0 * t * composite_gl_1d(
                lambda v_one: math.exp(-0.5 * (v_one + 2.0)) / 4.0 * fn(v_one, u_two - 2.0 * coeff_one_one * v_one),
                [v_one_lo, v_one_hi], gn_hi, gw_hi
            )
        p_lo = composite_gl_1d(outer_lo, [0.0, 1.0], gn_hi, gw_hi)
        p_hi = composite_gl_1d(outer_hi, [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 50.0], gn_hi, gw_hi)
        return p_lo + p_hi

    prob_b_two = eval_b_two(lambda v_one, v_two: 1.0)
    ev_one_b_two = eval_b_two(lambda v_one, v_two: v_one) / prob_b_two
    ev_two_b_two = eval_b_two(lambda v_one, v_two: v_two) / prob_b_two
    prob_b_two_ref = eval_b_two_v_one_u_two(lambda v_one, v_two: 1.0)
    ev_one_b_two_ref = eval_b_two_v_one_u_two(lambda v_one, v_two: v_one) / prob_b_two_ref
    ev_two_b_two_ref = eval_b_two_v_one_u_two(lambda v_one, v_two: v_two) / prob_b_two_ref
    ees_b_two = (1.0 - 2.0 * math.exp(-1.0)) + 2.0 * math.exp(-2.0)
    assert abs(prob_b_two - prob_b_two_ref) < 1e-11
    assert abs(ev_one_b_two - ev_one_b_two_ref) < 1e-10
    assert abs(ev_two_b_two - ev_two_b_two_ref) < 1e-10
    print(f"    Selection-bias counterexample (ii) s1(u2)=2*1_{{u2>1}}, s2=0 "
          f"(kinks {kink_a:.6f}, {kink_b:.2f}):")
    print(f"    P={prob_b_two:.9f} (ref diff={abs(prob_b_two - prob_b_two_ref):.2e}) != "
          f"E[e^-s1/2]={ees_b_two:.8f} (diff={prob_b_two - ees_b_two:+.6f})")
    print(f"    E[v1|s]={ev_one_b_two:.7f} != 6, E[v2|s]={ev_two_b_two:.7f} != 6")
    assert abs(prob_b_two - ees_b_two) > 0.05 and abs(ev_one_b_two - 6.0) > 0.5 and abs(ev_two_b_two - 6.0) > 0.5

    print()


# =====================================================================
# Section 4: Multi-step predictable sequences, martingale & stopping
# =====================================================================

def run_section_four():
    print("=== SECTION 4: Multi-Step Predictable Sequences & Martingale ===")
    rng = random.Random(20261226)
    n_mc = 60000
    qp = 5.0
    sum_m = [0.0, 0.0, 0.0]
    hits = [0, 0, 0]
    sv_one = [0.0, 0.0, 0.0]
    sv_two = [0.0, 0.0, 0.0]
    for _ in range(n_mc):
        u = sample_wishart_e(rng, 2, 3.0)
        alive = True
        s_cum = 0.0
        for t in range(3):
            coin = rng.randrange(2)
            s_one = 1.0 if coin == 0 else 2.0
            s_cum += s_one
            if alive:
                if coin == 0:
                    s_two = 0.25 if u[0] < 6.0 else 0.0
                else:
                    s_two = 1.0 if u[0] < 5.0 else 0.25
                u = rect_deconv_float(u, (s_one, s_two), 2, qp)
                if not (u[0] > 0.0 and u[1] > 0.0 and u[0] * u[0] > 4.0 * u[1]):
                    alive = False
            if alive:
                sum_m[t] += math.exp(0.5 * s_cum)
                hits[t] += 1
                sv_one[t] += u[0]
                sv_two[t] += u[1]
    for t in range(3):
        em = sum_m[t] / n_mc
        ev_one = sv_one[t] / hits[t]
        ev_two = sv_two[t] / hits[t]
        print(f"4a. Step t={t + 1}: E[M_t]={em:.4f} (exact 1.0), alive={hits[t]}, "
              f"E[v1|A_t]={ev_one:.3f} (6), E[v2|A_t]={ev_two:.3f} (6)")
        assert abs(em - 1.0) < 0.03 and abs(ev_one - 6.0) < 0.2 and abs(ev_two - 6.0) < 0.3

    # 4b. Contrast: state-dependent stopping time sigma = inf{t in {1,2,3} : chi_{t,1} > 8}
    stop_v_one = []
    for _ in range(n_mc):
        u = sample_wishart_e(rng, 2, 3.0)
        for t in range(3):
            s_two = 0.25 if u[0] < 6.0 else 0.0
            u = rect_deconv_float(u, (1.0, s_two), 2, qp)
            if not (u[0] > 0.0 and u[1] > 0.0 and u[0] * u[0] > 4.0 * u[1]):
                break
            if u[0] > 8.0 or t == 2:
                stop_v_one.append(u[0])
                break
    mean_stop = sum(stop_v_one) / len(stop_v_one)
    print(f"4b. State-dependent stopping (stop if v1>8 or t=3): E[v1|surv]={mean_stop:.3f} != 6 (biased)")
    assert abs(mean_stop - 6.0) > 0.5
    print()


# =====================================================================
# Section 5: Adaptive diagonal multipliers (all q > p-1), GOE_3,
#            and two-parameter quadratic-potential W_{lam,sig} (p=3)
# =====================================================================

def run_section_five():
    print("=== SECTION 5: Adaptive Multipliers (All q > p-1) & Theorem 1(3) Extensions ===")

    # 5a. Adaptive triangular multiplicative deconvolution at p=3, q=5, kappa = 1/4 = 0.25
    #     Condition: mult_third^{3/2} * mult_second = 1/4.
    kap = Decimal("0.25")
    q = 5.0
    mult_second_a = Decimal("0.75")
    mult_third_a = (kap / mult_second_a) ** (Decimal(2) / Decimal(3))
    mult_second_b = Decimal("0.85")
    mult_third_b = (kap / mult_second_b) ** (Decimal(2) / Decimal(3))

    def check_mult_p_three(m_two, m_three):
        d = disc_cubic(Decimal(-3), Decimal(3) * m_two, -m_three)
        return m_two > 0 and m_three > 0 and d > 0, float(d)

    ok_a, d_a = check_mult_p_three(mult_second_a, mult_third_a)
    ok_b, d_b = check_mult_p_three(mult_second_b, mult_third_b)
    assert ok_a and ok_b
    fm_two_a, fm_three_a = float(mult_second_a), float(mult_third_a)
    fm_two_b, fm_three_b = float(mult_second_b), float(mult_third_b)
    rng = random.Random(20261226)
    n_mc = 80000
    hits = 0
    sv = [0.0, 0.0, 0.0]
    for _ in range(n_mc):
        u = sample_wishart_e(rng, 3, q)
        if u[0] < 15.0:
            m_two, m_three = fm_two_a, fm_three_a
        else:
            m_two, m_three = fm_two_b, fm_three_b
        v = (u[0], u[1] / m_two, u[2] / m_three)
        if has_pos_simple_roots_cubic(v[0], v[1], v[2]):
            hits += 1
            for k in range(3):
                sv[k] += v[k]
    pm = hits / n_mc
    sem = math.sqrt(pm * (1.0 - pm) / n_mc)
    em = [x / hits for x in sv]
    print("5a. Adaptive multiplier (p=3, q=5 != p+1=4, kappa=1/4):")
    print(f"    Branch A: (c2, c3)=({fm_two_a:.4f}, {fm_three_a:.6f}), disc={d_a:.4f} > 0")
    print(f"    Branch B: (c2, c3)=({fm_two_b:.4f}, {fm_three_b:.6f}), disc={d_b:.4f} > 0")
    print(f"    Bartlett MC (n={n_mc}): P={pm:.5f} +/- {sem:.5f} (exact 0.25000)")
    print(f"    E[v|s]=({em[0]:.2f}, {em[1]:.2f}, {em[2]:.2f}) (exact: (15, 60, 60))")
    assert abs(pm - 0.25) < 4.0 * sem
    assert abs(em[0] - 15.0) < 0.4 and abs(em[1] - 60.0) < 2.5 and abs(em[2] - 60.0) < 4.0

    # 5b. GOE_3 adaptive triangular boxplus_3 (s_1=0, s_2=-1, s_3=+/-0.25)
    rng = random.Random(20261226)
    n_mc = 60000
    hits_g = 0
    s_e_one = s_e_two = 0.0
    for _ in range(n_mc):
        u = sample_goe_e_cubic(rng)
        s_three = 0.25 if (u[0] + u[1] > 0.0) else -0.25
        v = rect_deconv_float(u, (0.0, -1.0, s_three), 3, None)
        if disc_cubic(-v[0], v[1], -v[2]) > 0.0:
            hits_g += 1
            s_e_one += v[0]
            s_e_two += v[1]
    pg = hits_g / n_mc
    seg = math.sqrt(pg * (1.0 - pg) / n_mc)
    print(f"5b. GOE_3 adaptive triangular boxplus_3 (s1=0, s2=-1, s3=+/-0.25, n={n_mc}):")
    print(f"    P={pg:.5f} +/- {seg:.5f} (e^-0.5={math.exp(-0.5):.5f}), "
          f"E[v1|s]={s_e_one/hits_g:.3f} (0), E[v2|s]={s_e_two/hits_g:.3f} (-3)")
    assert abs(pg - math.exp(-0.5)) < 4.0 * seg
    assert abs(s_e_one / hits_g) < 0.08 and abs(s_e_two / hits_g + 3.0) < 0.15

    # 5c. Two-parameter quadratic-potential W_{lam,sig} (p=3, q'=inf, sig=1/4, lam=1/2,
    #     fixed s_1=2, s_2=1, adaptive s_3 in {0.05, 0.12}): 500 random points
    def weight_quad_p_three(u):
        return math.exp(-0.25 * (2.0 * u[0] ** 2 - 6.0 * u[1]) - 0.5 * u[0])

    assert has_pos_simple_roots_cubic(2.0, 1.0, 0.05) and has_pos_simple_roots_cubic(2.0, 1.0, 0.12)
    max_w_err = 0.0
    for _ in range(500):
        rs = sorted(rng.uniform(0.1, 4.0) for _ in range(3))
        v = roots_to_e_float(rs)
        u_one_p = v[0] + 2.0
        u_two_p = v[1] + (2.0 / 3.0) * 2.0 * v[0] + 1.0
        s_three = 0.05 if (u_one_p + u_two_p < 12.0) else 0.12
        u = rect_conv_float(v, (2.0, 1.0, s_three), 3, None)
        assert has_pos_simple_roots_cubic(*u)
        v_rec = rect_deconv_float(u, (2.0, 1.0, s_three), 3, None)
        assert max(abs(v_rec[i] - v[i]) for i in range(3)) < 1e-12
        rat = weight_quad_p_three(u) / weight_quad_p_three(v)
        max_w_err = max(max_w_err, abs(rat - math.exp(-1.5)))
    print("5c. Quadratic-potential W_{lam,sig} (p=3, qp=inf, sig=1/4, lam=1/2, s1=2, s2=1, s3 in {0.05,0.12}):")
    print(f"    500/500 positive-root preservation + invertibility, max |W(Phi(v))/W(v) - e^-1.5| = {max_w_err:.3e}")
    assert max_w_err < 1e-12

    print()


def main():
    run_section_one()
    run_section_two()
    run_section_three()
    run_section_four()
    run_section_five()
    print("ALL ADAPTIVE DECONVOLUTION VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    if "--check" in sys.argv[1:]:
        buf = io.StringIO()
        with redirect_stdout(buf):
            main()
        got = buf.getvalue()
        out_path = os.path.join(os.path.dirname(__file__), "verify_adaptive_deconv.txt")
        with open(out_path, "r", encoding="utf-8") as fh:
            want = fh.read()
        if got != want:
            print("MISMATCH against verify_adaptive_deconv.txt!", file=sys.stderr)
            sys.exit(1)
        print("CHECK OK")
    else:
        main()
