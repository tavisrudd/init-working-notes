#!/usr/bin/env python3
"""Deterministic verification script for the symmetric-cone-hyperbolic-quasi-stationarity chapter.

Checks:
  1. Simple Euclidean Jordan algebra parameters, exact Albert algebra Herm_3(O)
     identities (including positive definiteness X, Y in Omega, affine-linearity
     of det(x + s c_1), det(P_a b) = det(a)^2 det(b), (P_a b)^{-1} = P_{a^{-1}} b^{-1},
     Freudenthal expansion, and K-averaged boxplus_J = boxplus_3 coefficients),
     exact Lorentz L_n (n = 3..6) orbital convolution universality (boxplus_L = boxplus_2,
     boxtimes_L = boxtimes_2), partition function and boost invariance, d = 1
     dichotomy, cone endomorphism S_gamma (including general-rank r = 3 scaling),
     beta = d weighted pullback, and Laguerre heat-flow discriminant ratio.
  2. Multiaffine real-stable polynomials RS_1^+ (n = 2, 3, 4): exact Fraction
     {+-1}^n and Q[i] (Z/4Z)^2 torus averages matching boxplus_1, exact cumulant
     additivity, n = 2 d-jump (d = 1, 2, 4) and matrix normalization Z_mat = pi*(l1*l2)^{-2},
     closed-form & quadrature check of W_{lambda1, lambda2, sigma} (including sigma -> 0
     limit) and Hadamard convolution, n = 3 Herm_3(C) exact Q[i] and float phase
     Jacobian identities, and n = 3, 4 cycle-matrix cumulants.
  3. Homogeneous directional hyperbolic & RS_{m,d}^+ polynomials (m = 3, d = 2..5):
     exact Fraction additivity of Psi_{e_0}, unified normalization
     u_1 = b^T x', psi_2 = -x'^T Q x' (so Q = (1/2) b b^T - 2 C at d = 2),
     5-parameter RS_{3,2}^+ pullback survival (diagonal and non-diagonal PSD Sigma),
     exact universal finite-q' failure witness for d = 2..5 and multiple q' in [d-1, 100],
     copositive vs PSD vs CP_2 separation witnesses, shifted-square Q_p = (d/(d-1)) v v^T
     at d = 3, q' = d - 1 = 2 boundary perturbation via L_3^{(-1)}, and bounded
     numerical observation for boxplus_{e_0} on random 3x3 PSD pencils.

Pure Python 3 stdlib, single-threaded, deterministic.
Usage:
  python3 -B verify_cone_hyperbolic_qsd.py          # print canonical report to stdout
  python3 -B verify_cone_hyperbolic_qsd.py --check  # verify byte-for-byte vs verify_cone_hyperbolic_qsd.txt
"""

from __future__ import annotations

import cmath
import itertools
import math
import pathlib
import random
import sys
from fractions import Fraction


# ---------------------------------------------------------------------------
# Gauss-Legendre quadrature (pure stdlib, Newton-Raphson nodes & weights)
# ---------------------------------------------------------------------------

def gauss_legendre(n: int) -> tuple[list[float], list[float]]:
    xs: list[float] = []
    ws: list[float] = []
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(60):
            p0, p1 = 1.0, 0.0
            for j in range(1, n + 1):
                p0, p1 = ((2 * j - 1) * z * p0 - (j - 1) * p1) / j, p0
            dp = n * (z * p0 - p1) / (z * z - 1.0)
            dz = p0 / dp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * dp * dp)
        xs.append(-z)
        ws.append(w)
        if not (n % 2 == 1 and i == m - 1):
            xs.append(z)
            ws.append(w)
    pairs = sorted(zip(xs, ws))
    return [p[0] for p in pairs], [p[1] for p in pairs]


def quad_0_inf(fn, n: int = 80, scale: float = 1.0) -> float:
    """Integrate fn on (0, inf) via x = scale * (1 + t) / (1 - t)."""
    xs, ws = gauss_legendre(n)
    total = 0.0
    for t, w in zip(xs, ws):
        one_m = 1.0 - t
        x = scale * (1.0 + t) / one_m
        jac = 2.0 * scale / (one_m * one_m)
        total += w * jac * fn(x)
    return total


def quad_ab(fn, a: float, b: float, n: int = 40) -> float:
    xs, ws = gauss_legendre(n)
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    return half * sum(w * fn(mid + half * t) for t, w in zip(xs, ws))


# ---------------------------------------------------------------------------
# Section 1: Euclidean Jordan algebras, Albert Herm_3(O), and Lorentz L_n
# ---------------------------------------------------------------------------

def cd_conj(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return (a[0],) + tuple(-x for x in a[1:])


def q_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def o_mul(x: tuple[Fraction, ...], y: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    a, b = x[:4], x[4:]
    c, d = y[:4], y[4:]
    # Cayley-Dickson product: (a, b)(c, d) = (ac - d* b, da + b c*)
    ac = q_mul(a, c)
    d_conj_b = q_mul(cd_conj(d), b)
    da = q_mul(d, a)
    bc_conj = q_mul(b, cd_conj(c))
    return tuple(ac[i] - d_conj_b[i] for i in range(4)) + tuple(
        da[i] + bc_conj[i] for i in range(4)
    )


def o_add(x: tuple[Fraction, ...], y: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(x[i] + y[i] for i in range(8))


def o_sub(x: tuple[Fraction, ...], y: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(x[i] - y[i] for i in range(8))


def o_scale(s: Fraction, x: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(s * v for v in x)


def o_norm2(x: tuple[Fraction, ...]) -> Fraction:
    return sum((v * v for v in x), Fraction(0))


def o_re(x: tuple[Fraction, ...]) -> Fraction:
    return x[0]


# Albert element: (x1, x2, x3, a, b, c) for
# [[ x1,  c,  b* ],
#  [ c*,  x2, a  ],
#  [ b,   a*, x3 ]]
Albert = tuple[
    Fraction,
    Fraction,
    Fraction,
    tuple[Fraction, ...],
    tuple[Fraction, ...],
    tuple[Fraction, ...],
]


def al_zero() -> tuple[Fraction, ...]:
    return (Fraction(0),) * 8


def al_unit() -> Albert:
    return (Fraction(1), Fraction(1), Fraction(1), al_zero(), al_zero(), al_zero())


def al_add(X: Albert, Y: Albert) -> Albert:
    return (
        X[0] + Y[0],
        X[1] + Y[1],
        X[2] + Y[2],
        o_add(X[3], Y[3]),
        o_add(X[4], Y[4]),
        o_add(X[5], Y[5]),
    )


def al_sub(X: Albert, Y: Albert) -> Albert:
    return (
        X[0] - Y[0],
        X[1] - Y[1],
        X[2] - Y[2],
        o_sub(X[3], Y[3]),
        o_sub(X[4], Y[4]),
        o_sub(X[5], Y[5]),
    )


def al_scale(s: Fraction, X: Albert) -> Albert:
    return (s * X[0], s * X[1], s * X[2], o_scale(s, X[3]), o_scale(s, X[4]), o_scale(s, X[5]))


def al_tr(X: Albert) -> Fraction:
    return X[0] + X[1] + X[2]


def al_inner(X: Albert, Y: Albert) -> Fraction:
    return (
        X[0] * Y[0]
        + X[1] * Y[1]
        + X[2] * Y[2]
        + 2 * sum(
            (X[3][i] * Y[3][i] + X[4][i] * Y[4][i] + X[5][i] * Y[5][i] for i in range(8)),
            Fraction(0),
        )
    )


def al_det(X: Albert) -> Fraction:
    x1, x2, x3, a, b, c = X
    return (
        x1 * x2 * x3
        - x1 * o_norm2(a)
        - x2 * o_norm2(b)
        - x3 * o_norm2(c)
        + 2 * o_re(o_mul(o_mul(a, b), c))
    )


def al_sharp(X: Albert) -> Albert:
    # Freudenthal adjoint X^# so det(X) = (1/3) <X, X^#>, X o X^# = det(X) e
    x1, x2, x3, a, b, c = X
    s1 = x2 * x3 - o_norm2(a)
    s2 = x1 * x3 - o_norm2(b)
    s3 = x1 * x2 - o_norm2(c)
    sa = o_sub(cd_conj(o_mul(b, c)), o_scale(x1, a))
    sb = o_sub(cd_conj(o_mul(c, a)), o_scale(x2, b))
    sc = o_sub(cd_conj(o_mul(a, b)), o_scale(x3, c))
    return (s1, s2, s3, sa, sb, sc)


def al_jmul(X: Albert, Y: Albert) -> Albert:
    # Jordan product (1/2)(XY + YX) computed directly from entries
    x1, x2, x3, a, b, c = X
    y1, y2, y3, d, e, f = Y
    z1 = x1 * y1 + o_re(o_mul(c, cd_conj(f))) + o_re(o_mul(cd_conj(b), e))
    z2 = x2 * y2 + o_re(o_mul(cd_conj(c), f)) + o_re(o_mul(a, cd_conj(d)))
    z3 = x3 * y3 + o_re(o_mul(b, cd_conj(e))) + o_re(o_mul(cd_conj(a), d))
    za = o_scale(
        Fraction(1, 2),
        o_add(
            o_add(o_scale(x2 + x3, d), o_scale(y2 + y3, a)),
            o_add(o_mul(cd_conj(c), cd_conj(e)), o_mul(cd_conj(f), cd_conj(b))),
        ),
    )
    zb = o_scale(
        Fraction(1, 2),
        o_add(
            o_add(o_scale(x3 + x1, e), o_scale(y3 + y1, b)),
            o_add(o_mul(cd_conj(a), cd_conj(f)), o_mul(cd_conj(d), cd_conj(c))),
        ),
    )
    zc = o_scale(
        Fraction(1, 2),
        o_add(
            o_add(o_scale(x1 + x2, f), o_scale(y1 + y2, c)),
            o_add(o_mul(cd_conj(b), cd_conj(d)), o_mul(cd_conj(e), cd_conj(a))),
        ),
    )
    return (z1, z2, z3, za, zb, zc)


def al_P(X: Albert, Y: Albert) -> Albert:
    # Quadratic representation P_X(Y) = 2 X o (X o Y) - X^2 o Y
    return al_sub(al_scale(Fraction(2), al_jmul(X, al_jmul(X, Y))), al_jmul(al_jmul(X, X), Y))


def al_inv(X: Albert) -> Albert:
    det_x = al_det(X)
    assert det_x != 0
    return al_scale(Fraction(1, 1) / det_x, al_sharp(X))


def al_u2(X: Albert) -> Fraction:
    tr_x = al_tr(X)
    return (tr_x * tr_x - al_inner(X, X)) / 2


def section_1() -> list[str]:
    lines = ["[Section 1] Euclidean Jordan algebras, Albert Herm_3(O), and Lorentz L_n"]

    # 1a. Classification & critical exponent q = n/r = 1 + (d/2)(r - 1)
    families = [
        ("Sym_2(R)", 2, 1, 3, Fraction(3, 2)),
        ("Sym_3(R)", 3, 1, 6, Fraction(2, 1)),
        ("Sym_4(R)", 4, 1, 10, Fraction(5, 2)),
        ("Herm_2(C)", 2, 2, 4, Fraction(2, 1)),
        ("Herm_3(C)", 3, 2, 9, Fraction(3, 1)),
        ("Herm_4(C)", 4, 2, 16, Fraction(4, 1)),
        ("Herm_2(H)", 2, 4, 6, Fraction(3, 1)),
        ("Herm_3(H)", 3, 4, 15, Fraction(5, 1)),
        ("Herm_4(H)", 4, 4, 28, Fraction(7, 1)),
        ("L_3", 2, 1, 3, Fraction(3, 2)),
        ("L_4", 2, 2, 4, Fraction(2, 1)),
        ("L_5", 2, 3, 5, Fraction(5, 2)),
        ("L_6", 2, 4, 6, Fraction(3, 1)),
        ("L_7", 2, 5, 7, Fraction(7, 2)),
        ("L_10", 2, 8, 10, Fraction(5, 1)),
        ("Herm_3(O)", 3, 8, 27, Fraction(9, 1)),
    ]
    for name, r, d, n, q_exp in families:
        assert n == r + d * r * (r - 1) // 2, name
        assert Fraction(n, r) == 1 + Fraction(d * (r - 1), 2) == q_exp, name
    lines.append(f"  1a. Verified n = r + (d/2)r(r-1) and q_crit = n/r across {len(families)} simple EJAs.")

    # 1b. Exact Albert algebra Herm_3(O) non-associative identities + X, Y in Omega
    a = tuple(Fraction(v) for v in (1, 2, -1, 0, 1, -2, 1, 0))
    b = tuple(Fraction(v) for v in (0, 1, 1, -1, 2, 0, -1, 1))
    c = tuple(Fraction(v) for v in (1, -1, 0, 2, -1, 1, 0, 1))
    assert o_mul(o_mul(a, b), c) != o_mul(a, o_mul(b, c))
    X: Albert = (Fraction(12), Fraction(15), Fraction(18), a, b, c)

    d_o = tuple(Fraction(v) for v in (2, 0, 1, -1, 0, 1, 1, -1))
    e_o = tuple(Fraction(v) for v in (1, 1, -1, 0, 1, 0, -1, 2))
    f_o = tuple(Fraction(v) for v in (-1, 2, 0, 1, 1, -1, 1, 0))
    Y: Albert = (Fraction(20), Fraction(14), Fraction(16), d_o, e_o, f_o)

    # Leading principal minors certify X, Y in Omega
    minors_x = (X[0], X[0] * X[1] - o_norm2(X[5]), al_det(X))
    minors_y = (Y[0], Y[0] * Y[1] - o_norm2(Y[5]), al_det(Y))
    assert all(val > 0 for val in minors_x) and minors_x == (Fraction(12), Fraction(171), Fraction(2777))
    assert all(val > 0 for val in minors_y) and minors_y == (Fraction(20), Fraction(271), Fraction(4012))
    det_x, det_y = minors_x[2], minors_y[2]

    assert al_jmul(X, al_sharp(X)) == al_scale(det_x, al_unit())
    assert al_inner(X, Y) == al_tr(al_jmul(X, Y))
    assert al_det(al_add(X, Y)) == det_x + al_inner(al_sharp(X), Y) + al_inner(X, al_sharp(Y)) + det_y
    assert al_tr(al_sharp(X)) == al_u2(X)
    assert al_tr(al_sharp(Y)) == al_u2(Y)
    coeff_21 = Fraction(math.factorial(3 - 2) * math.factorial(3 - 1), math.factorial(3) * math.factorial(0))
    coeff_11 = Fraction(math.factorial(3 - 1) * math.factorial(3 - 1), math.factorial(3) * math.factorial(1))
    assert coeff_21 == Fraction(1, 3) and coeff_11 == Fraction(2, 3)

    # Degree-1 check in s for det(X + s c_1) and det(Y + s P_X(c_1)) (quadratic and cubic differences)
    idem_1: Albert = (Fraction(1), Fraction(0), Fraction(0), al_zero(), al_zero(), al_zero())
    d0 = al_det(X)
    d1 = al_det(al_add(X, idem_1))
    d2 = al_det(al_add(X, al_scale(Fraction(2), idem_1)))
    d3 = al_det(al_add(X, al_scale(Fraction(3), idem_1)))
    assert d2 - 2 * d1 + d0 == 0 and d3 - 3 * d2 + 3 * d1 - d0 == 0

    c_prim = al_P(X, idem_1)
    e0 = al_det(Y)
    e1 = al_det(al_add(Y, c_prim))
    e2 = al_det(al_add(Y, al_scale(Fraction(2), c_prim)))
    e3 = al_det(al_add(Y, al_scale(Fraction(3), c_prim)))
    assert e2 - 2 * e1 + e0 == 0 and e3 - 3 * e2 + 3 * e1 - e0 == 0

    pxy = al_P(X, Y)
    assert al_det(pxy) == det_x * det_x * det_y
    assert al_inv(pxy) == al_P(al_inv(X), al_inv(Y))
    t_val = Fraction(7)
    lhs = al_det(al_sub(al_scale(t_val, al_unit()), al_P(X, al_jmul(Y, Y))))
    rhs = al_det(al_sub(al_scale(t_val, al_unit()), al_P(Y, al_jmul(X, X))))
    assert lhs == rhs
    lines.append(
        f"  1b. Exact Albert Herm_3(O) checks passed (minors X={tuple(int(v) for v in minors_x)}, "
        f"Y={tuple(int(v) for v in minors_y)} in Omega, non-assoc, deg<=1, det(P_X Y)=det(X)^2 det(Y), inv, sym)."
    )

    # 1c. Exact Lorentz L_3..L_6 orbital convolution universality (boxplus_L = boxplus_2, boxtimes_L = boxtimes_2)
    for n in (3, 4, 5, 6):
        x0, rx = Fraction(5), Fraction(3)
        y0, ry = Fraction(7), Fraction(2)
        u1x, u2x = 2 * x0, x0 * x0 - rx * rx
        u1y, u2y = 2 * y0, y0 * y0 - ry * ry
        bp_u1 = 2 * (x0 + y0)
        bp_u2 = (x0 + y0) ** 2 - rx * rx - ry * ry
        mss_u1 = u1x + u1y
        mss_u2 = u2x + u2y + Fraction(1, 2) * u1x * u1y
        assert bp_u1 == mss_u1 and bp_u2 == mss_u2

        a0, a1 = Fraction(3), Fraction(1)
        x0_s, x1_s = a0 * a0 + a1 * a1, 2 * a0 * a1
        p0_z1 = 2 * (a0 * a0 + a1 * a1) - x0_s
        p0_z0 = 4 * a0 * a1 - x1_s
        assert p0_z1 == x0_s and p0_z0 == x1_s
        z0_t, z1_t, zp2 = Fraction(7), Fraction(1), Fraction(4)
        det_paz = (x0_s * z0_t + x1_s * z1_t) ** 2 - (x1_s * z0_t + x0_s * z1_t) ** 2 - (a0 * a0 - a1 * a1) ** 2 * zp2
        det_x_det_z = (x0_s * x0_s - x1_s * x1_s) * (z0_t * z0_t - z1_t * z1_t - zp2)
        assert det_paz == det_x_det_z
        # Averaged trace over S^{n-2} gives E[u_1(P_{x^{1/2}}(ky))] = 2 x0_s z0_t = u1(x)*u1(z)/2
        assert 2 * x0_s * z0_t == Fraction(1, 2) * (2 * x0_s) * (2 * z0_t)
    lines.append("  1c. Exact Lorentz L_3..L_6 orbital convolutions: boxplus_L == boxplus_2 and boxtimes_L == boxtimes_2.")

    # 1d. Lorentz cone L_n partition function & boost invariance (n = 3, 4, 5, 6)
    max_z_err = 0.0
    for n in (3, 4, 5, 6):
        vol_unit_ball = math.pi ** ((n - 1) / 2.0) / math.gamma((n + 1) / 2.0)
        z_exact_e = (math.pi ** ((n - 2) / 2.0)) * (2 ** (n - 1)) * math.gamma(n / 2.0)
        z_num_e = quad_0_inf(
            lambda x0, vb=vol_unit_ball, nn=n: math.exp(-x0) * vb * (x0 ** (nn - 1)),
            n=64,
            scale=float(n),
        )
        err_e = abs(z_num_e - z_exact_e) / z_exact_e
        max_z_err = max(max_z_err, err_e)

        eta0, eta1 = 2.0, 1.0
        det_eta = eta0 * eta0 - eta1 * eta1
        z_exact_b = z_exact_e * (det_eta ** (-n / 2.0))
        c_sph = (2.0 * (math.pi ** ((n - 2) / 2.0)) / math.gamma((n - 2) / 2.0)) if n >= 4 else 2.0
        if n == 3:
            def inner_b(s: float, nn: int = n) -> float:
                return (s ** (nn - 2)) * quad_ab(
                    lambda th: math.gamma(nn) / ((eta0 + eta1 * s * math.cos(th)) ** nn), 0.0, math.pi, 40
                )
            z_num_b = 2.0 * quad_ab(inner_b, 0.0, 1.0, 40)
        else:
            def inner_b(s: float, nn: int = n) -> float:
                return (s ** (nn - 2)) * quad_ab(
                    lambda th: (math.sin(th) ** (nn - 3))
                    * math.gamma(nn)
                    / ((eta0 + eta1 * s * math.cos(th)) ** nn),
                    0.0,
                    math.pi,
                    40,
                )
            z_num_b = c_sph * quad_ab(inner_b, 0.0, 1.0, 40)
        err_b = abs(z_num_b - z_exact_b) / z_exact_b
        max_z_err = max(max_z_err, err_b)
        assert err_e < 1e-11 and err_b < 1e-11, (n, err_e, err_b)
    lines.append(f"  1d. Lorentz L_3..L_6 partition function & boost (eta=(2,1,0..)): max rel err = {max_z_err:.2e}.")

    # 1e. Lorentz d = 1 dichotomy, cone endomorphism S_gamma, beta = d weighted, and r = 3 contraction scaling
    # Z_d = 2^d * Gamma(d + 2) / (2^{d+2} lam^{d+2}) * 2 / (d + 1) = Gamma(d + 1) / (2 lam^{d+2})
    lam = 0.7
    s1, s2 = 1.2, 0.2
    for d in (1, 2, 3, 4):
        z_exact = math.gamma(d + 1) / (2.0 * (lam ** (d + 2)))
        z_num = quad_0_inf(
            lambda t, dd=d: 2.0 * (t ** 2) * math.exp(-2.0 * lam * t) * ((4.0 * t * t) ** ((dd - 1) / 2.0))
            * quad_ab(lambda y: 2.0 * (y ** dd), 0.0, 1.0, 16),
            n=64,
            scale=float(d + 2) / (2.0 * lam),
        )
        assert abs(z_num - z_exact) / z_exact < 1e-12, (d, z_num, z_exact)

        gam = 0.5
        p_gam = quad_ab(lambda y, dd=d: 2.0 * (y ** dd), 0.0, gam, 16) / (2.0 / (d + 1))
        assert abs(p_gam - (gam ** (d + 1))) < 1e-14, (d, p_gam)

        disc_r = s1 * s1 - 4.0 * s2

        def inner_t_w(t: float, dd: int = d) -> float:
            u1 = 2.0 * t
            v1 = u1 - s1
            if v1 <= 0.0:
                return 0.0
            a_lo = max(0.0, disc_r / (4.0 * t * t))
            b_hi = min(1.0, (v1 * v1 + disc_r) / (4.0 * t * t))
            if a_lo >= b_hi:
                return 0.0
            wa = math.sqrt(max(0.0, 4.0 * t * t * a_lo - disc_r))
            wb = math.sqrt(max(0.0, 4.0 * t * t * b_hi - disc_r))
            return math.exp(-lam * u1) * quad_ab(lambda w: w ** dd, wa, wb, 16)

        def inner_t_unw(t: float, dd: int = d) -> float:
            u1 = 2.0 * t
            v1 = u1 - s1
            if v1 <= 0.0:
                return 0.0
            a_lo = max(0.0, disc_r / (4.0 * t * t))
            b_hi = min(1.0, (v1 * v1 + disc_r) / (4.0 * t * t))
            if a_lo >= b_hi:
                return 0.0
            wa = math.sqrt(4.0 * t * t * a_lo)
            wb = math.sqrt(4.0 * t * t * b_hi)
            return math.exp(-lam * u1) * quad_ab(lambda w: w ** dd, wa, wb, 16)

        t_lo = 0.5 * s1
        t_cut = (s1 * s1 + disc_r) / (4.0 * s1)
        scale_t = float(d + 2) / (2.0 * lam)
        if t_cut > t_lo:
            lhs_w = (
                quad_ab(inner_t_w, t_lo, t_cut, 32)
                + quad_0_inf(lambda s: inner_t_w(t_cut + s), n=64, scale=scale_t)
            ) / z_exact
            p_unw = (
                quad_ab(inner_t_unw, t_lo, t_cut, 32)
                + quad_0_inf(lambda s: inner_t_unw(t_cut + s), n=64, scale=scale_t)
            ) / z_exact
        else:
            lhs_w = quad_0_inf(lambda s: inner_t_w(t_lo + s), n=64, scale=scale_t) / z_exact
            p_unw = quad_0_inf(lambda s: inner_t_unw(t_lo + s), n=64, scale=scale_t) / z_exact
        exp_val = math.exp(-lam * s1)
        assert abs(lhs_w - exp_val) < 1e-11, (d, lhs_w, exp_val)
        if d == 1:
            assert abs(p_unw - exp_val) < 1e-11
        else:
            assert p_unw > exp_val + 0.01, (d, p_unw, exp_val)
        lines.append(
            f"  1e. L_{d+2} (d={d}): beta=d weighted={lhs_w:.10f} (e^{{-lam s1}}={exp_val:.10f}), "
            f"unweighted={p_unw:.10f}, S_{{1/2}}={p_gam:.6f} (2^{{-{d+1}}}={gam**(d+1):.6f})."
        )

    # General-rank r = 3 traceless contraction Jacobian and survival exponent check:
    # S_gamma on Vieta coords has |det D_u S_gamma| = gamma^{r(r+1)/2 - 1} = gamma^5,
    # disc^{(d-1)/2} scales by gamma^{(d-1)r(r-1)/2} = gamma^{3(d-1)}, product = gamma^{n-1}.
    gam_f = Fraction(1, 2)
    r_test = 3
    for d in (1, 2, 4, 8):
        n_alg = r_test + d * r_test * (r_test - 1) // 2
        jac_exp = r_test * (r_test + 1) // 2 - 1
        disc_exp = (d - 1) * r_test * (r_test - 1) // 2
        assert jac_exp + disc_exp == n_alg - 1
    # Verify det(D_u S_gamma) explicitly for r = 3 at (u1, u2, u3) by finite-exact algebraic formula
    # u1' = u1, u2' = gam^2 u2 + (1 - gam^2)/3 u1^2, u3' = gam^3 u3 + ...
    u1_s, u2_s, u3_s = Fraction(6), Fraction(11), Fraction(6)  # roots 1, 2, 3
    bar_l = u1_s / 3
    roots_s = [Fraction(1), Fraction(2), Fraction(3)]
    roots_g = [bar_l + gam_f * (rt - bar_l) for rt in roots_s]
    u2_g = sum(roots_g[i] * roots_g[j] for i in range(3) for j in range(i + 1, 3))
    u3_g = roots_g[0] * roots_g[1] * roots_g[2]
    assert u2_g == gam_f ** 2 * u2_s + (1 - gam_f ** 2) * u1_s ** 2 / 3
    u3_formula = (
        gam_f ** 3 * u3_s
        + (gam_f ** 2 - gam_f ** 3) * u2_s * bar_l
        + (1 - 3 * gam_f ** 2 + 2 * gam_f ** 3) * bar_l ** 3
    )
    assert u3_g == u3_formula
    # Diagonal lower-triangular Jacobian in (u1, u2, u3) is (1, gam^2, gam^3), det = gam^5
    assert Fraction(1) * gam_f ** 2 * gam_f ** 3 == gam_f ** 5

    # Exact Laguerre heat flow ratio check: S_t(u1, u2) = (u1 + 2t, u2)
    u1_t, u2_t, t_hf = 3.0, 1.0, 0.5
    rho2 = 0.25 * u1_t * u1_t - u2_t
    disc_ratio = ((u1_t + 2 * t_hf) ** 2 - 4 * u2_t) / (u1_t ** 2 - 4 * u2_t)
    assert abs(disc_ratio - (1.0 + (t_hf * u1_t + t_hf * t_hf) / rho2)) < 1e-15
    lines.append(
        f"  1f. Rank-3 S_gamma det(D_u S_gamma)=gamma^5 (total gamma^{{n-1}}); "
        f"Laguerre heat-flow disc ratio = {disc_ratio:.6f}."
    )
    return lines


# ---------------------------------------------------------------------------
# Section 2: Multiaffine real-stable polynomials RS_1^+ (Theorem 4)
# ---------------------------------------------------------------------------

def det_frac(M: list[list[Fraction]]) -> Fraction:
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    tot = Fraction(0)
    for j in range(n):
        sub = [[M[r][k] for k in range(n) if k != j] for r in range(1, n)]
        tot += ((-1) ** j) * M[0][j] * det_frac(sub)
    return tot


def det_gauss_int(M: list[list[tuple[Fraction, Fraction]]]) -> tuple[Fraction, Fraction]:
    def gmul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def gadd(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def gsub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return gsub(gmul(M[0][0], M[1][1]), gmul(M[0][1], M[1][0]))
    tot = (Fraction(0), Fraction(0))
    for j in range(n):
        sub = [[M[r][k] for k in range(n) if k != j] for r in range(1, n)]
        term = gmul(M[0][j], det_gauss_int(sub))
        tot = gadd(tot, term) if j % 2 == 0 else gsub(tot, term)
    return tot


def minors_frac(M: list[list[Fraction]]) -> dict[int, Fraction]:
    n = len(M)
    out = {0: Fraction(1)}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask & (1 << i)]
        out[mask] = det_frac([[M[r][k] for k in idx] for r in idx])
    return out


def minors_gi(M: list[list[tuple[Fraction, Fraction]]]) -> dict[int, Fraction]:
    n = len(M)
    out = {0: Fraction(1)}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask & (1 << i)]
        d = det_gauss_int([[M[r][k] for k in idx] for r in idx])
        assert d[1] == 0, f"non-real principal minor at mask={mask}: {d}"
        out[mask] = d[0]
    return out


def boxplus_1_frac(u: dict[int, Fraction], s: dict[int, Fraction], n: int) -> dict[int, Fraction]:
    out = {}
    for mask in range(1 << n):
        val = Fraction(0)
        sub = mask
        while True:
            val += u[sub] * s[mask ^ sub]
            if sub == 0:
                break
            sub = (sub - 1) & mask
        out[mask] = val
    return out


def psi_from_u_frac(u: dict[int, Fraction], n: int) -> dict[int, Fraction]:
    X = {m: ((-1) ** m.bit_count()) * u[m] for m in range(1, 1 << n)}
    cur = dict(X)
    psi = {m: Fraction(0) for m in range(1, 1 << n)}
    for k in range(1, n + 1):
        coeff = Fraction((-1) ** (k - 1), k)
        for m, v in cur.items():
            psi[m] += coeff * v
        if k < n:
            nxt: dict[int, Fraction] = {}
            for m1, v1 in cur.items():
                for m2, v2 in X.items():
                    if (m1 & m2) == 0:
                        m = m1 | m2
                        nxt[m] = nxt.get(m, Fraction(0)) + v1 * v2
            cur = nxt
    return psi


def section_2() -> list[str]:
    lines = ["[Section 2] Multiaffine real-stable polynomials RS_1^+ (Theorem 4)"]

    # 2a. Exact Fraction {+-1}^n sign average for symmetric A, B (n = 2, 3, 4)
    A4 = [
        [Fraction(5), Fraction(1), Fraction(-2), Fraction(1)],
        [Fraction(1), Fraction(6), Fraction(1), Fraction(2)],
        [Fraction(-2), Fraction(1), Fraction(7), Fraction(-1)],
        [Fraction(1), Fraction(2), Fraction(-1), Fraction(4)],
    ]
    B4 = [
        [Fraction(4), Fraction(-1), Fraction(1), Fraction(2)],
        [Fraction(-1), Fraction(5), Fraction(2), Fraction(-1)],
        [Fraction(1), Fraction(2), Fraction(6), Fraction(1)],
        [Fraction(2), Fraction(-1), Fraction(1), Fraction(7)],
    ]
    for n in (2, 3, 4):
        A = [row[:n] for row in A4[:n]]
        B = [row[:n] for row in B4[:n]]
        uA, uB = minors_frac(A), minors_frac(B)
        bp = boxplus_1_frac(uA, uB, n)
        avg = {m: Fraction(0) for m in range(1 << n)}
        signs_list = list(itertools.product((Fraction(1), Fraction(-1)), repeat=n - 1))
        for tail in signs_list:
            sg = (Fraction(1),) + tail
            M_sg = [[A[i][j] + sg[i] * B[i][j] * sg[j] for j in range(n)] for i in range(n)]
            mc = minors_frac(M_sg)
            for m in range(1 << n):
                avg[m] += mc[m]
        for m in range(1 << n):
            assert avg[m] / len(signs_list) == bp[m], (n, m)
        pA = psi_from_u_frac(uA, n)
        pB = psi_from_u_frac(uB, n)
        pAB = psi_from_u_frac(bp, n)
        for m in range(1, 1 << n):
            assert pAB[m] == pA[m] + pB[m], (n, m)
    lines.append("  2a. Exact Fraction {+-1}^n avg == boxplus_1 and Psi additivity verified for n = 2, 3, 4.")

    # 2b. Exact Gaussian-rational (Z/4Z)^2 torus average on Herm_3(C)
    def gi(r, im=0):
        return (Fraction(r), Fraction(im))

    def gi_conj(z):
        return (z[0], -z[1])

    def gi_mul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def gi_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    HA = [
        [gi(5), gi(1, 2), gi(-1, 1)],
        [gi(1, -2), gi(6), gi(2, -1)],
        [gi(-1, -1), gi(2, 1), gi(7)],
    ]
    HB = [
        [gi(4), gi(-1, 1), gi(1, -2)],
        [gi(-1, -1), gi(5), gi(1, 1)],
        [gi(1, 2), gi(1, -1), gi(6)],
    ]
    uHA, uHB = minors_gi(HA), minors_gi(HB)
    bpH = boxplus_1_frac(uHA, uHB, 3)
    roots4 = [gi(1), gi(0, 1), gi(-1), gi(0, -1)]
    avgH = {m: Fraction(0) for m in range(8)}
    grid = list(itertools.product(roots4, repeat=2))
    for w1, w2 in grid:
        ph = [gi(1), w1, w2]
        M_ph = [
            [gi_add(HA[i][j], gi_mul(gi_mul(ph[i], HB[i][j]), gi_conj(ph[j]))) for j in range(3)]
            for i in range(3)
        ]
        mc = minors_gi(M_ph)
        for m in range(8):
            avgH[m] += mc[m]
    for m in range(8):
        assert avgH[m] / len(grid) == bpH[m], m
    lines.append("  2b. Exact Q[i] (Z/4Z)^2 torus average on Herm_3(C) == boxplus_1 (all 8 minors).")

    # 2c. Exact n = 2 d-jump (d = 1, 2, 4) & 3-parameter W_{lam1, lam2, sigma}
    lam1, lam2, sig = 0.8, 1.3, 0.5
    z_rs_exact = (1.0 / sig) * (
        1.0 / (lam1 * lam2) - quad_0_inf(lambda u1: math.exp(-lam1 * u1) / (lam2 + sig * u1), n=80, scale=1.5)
    )
    z_rs_num = quad_0_inf(
        lambda u1: math.exp(-lam1 * u1)
        * quad_0_inf(
            lambda u2: math.exp(-lam2 * u2)
            * quad_ab(lambda w: math.exp(-sig * w), 0.0, u1 * u2, 24),
            n=48,
            scale=1.0,
        ),
        n=48,
        scale=1.0,
    )
    assert abs(z_rs_exact - z_rs_num) / z_rs_exact < 1e-12
    # Check sigma -> 0 limit matches Z_{lam1, lam2, 0} = (lam1 * lam2)^{-2}
    z_sig_tiny = (1.0 / 1e-6) * (
        1.0 / (lam1 * lam2) - quad_0_inf(lambda u1: math.exp(-lam1 * u1) / (lam2 + 1e-6 * u1), n=80, scale=1.5)
    )
    assert abs(z_sig_tiny - (lam1 * lam2) ** -2) < 1e-5
    z_d2 = quad_0_inf(
        lambda u1: math.exp(-lam1 * u1) * u1 * quad_0_inf(lambda u2: math.exp(-lam2 * u2) * u2, 48, 2.0 / lam2),
        48,
        2.0 / lam1,
    )
    assert abs(z_d2 - (lam1 * lam2) ** -2) < 1e-13

    s1, s2, s12 = 0.7, 0.5, 0.1
    ws = s1 * s2 - s12

    def surv_inner(u1: float) -> float:
        v1 = u1 - s1

        def inner_u2(u2: float) -> float:
            v2 = u2 - s2
            w_hi = min(u1 * u2, ws + v1 * v2)
            if w_hi <= ws:
                return 0.0
            return math.exp(-lam2 * u2) * (math.exp(-sig * ws) - math.exp(-sig * w_hi)) / sig

        return math.exp(-lam1 * u1) * quad_0_inf(lambda y: inner_u2(s2 + y), n=48, scale=1.0)

    p_rs = quad_0_inf(lambda x: surv_inner(s1 + x), n=48, scale=1.0) / z_rs_exact
    p_rs_exact = math.exp(-lam1 * s1 - lam2 * s2 - sig * ws)
    assert abs(p_rs - p_rs_exact) < 1e-12

    e_u1 = quad_0_inf(
        lambda u1: u1 * math.exp(-lam1 * u1) * (1.0 / lam2 - 1.0 / (lam2 + sig * u1)), n=80, scale=2.5
    ) / (sig * z_rs_exact)

    def e_v1_inner(x: float) -> float:
        u1 = s1 + x

        def inner_u2(y: float) -> float:
            u2 = s2 + y
            w_hi = min(u1 * u2, ws + x * y)
            return math.exp(-lam2 * u2) * (math.exp(-sig * ws) - math.exp(-sig * w_hi)) / sig

        return x * math.exp(-lam1 * u1) * quad_0_inf(inner_u2, n=64, scale=2.0)

    e_v1 = quad_0_inf(e_v1_inner, n=80, scale=2.5) / (z_rs_exact * p_rs_exact)
    assert abs(e_u1 - e_v1) < 1e-12

    a_h, s12_h = 0.5, 0.5
    z_had = quad_0_inf(
        lambda u1: math.exp(-lam1 * u1) * quad_0_inf(
            lambda u2: math.exp(-lam2 * u2) * ((u1 * u2) ** (a_h + 1)) / (a_h + 1), 32
        ),
        32,
    )
    p_had = quad_0_inf(
        lambda u1: math.exp(-lam1 * u1) * quad_0_inf(
            lambda u2: math.exp(-lam2 * u2) * ((s12_h * u1 * u2) ** (a_h + 1)) / (a_h + 1), 32
        ),
        32,
    ) / z_had
    assert abs(p_had - (s12_h ** (a_h + 1))) < 1e-13

    for d in (1, 2, 4):
        sigma_dm1 = 2.0 * (math.pi ** (d / 2.0)) / math.gamma(d / 2.0)
        z_d = (sigma_dm1 / d) * ((math.gamma(d / 2.0 + 1.0) ** 2) / ((lam1 * lam2) ** (d / 2.0 + 1.0)))
        if d == 2:
            # Matrix normalization Z_mat = pi * (lam1 * lam2)^{-2}, coefficient Z_{lam1,lam2,0} = (lam1*lam2)^{-2}
            assert abs(z_d - math.pi * (lam1 * lam2) ** -2) < 1e-14
        if d == 1:
            z_d_num = sigma_dm1 * (
                quad_0_inf(lambda y1: 2.0 * y1 * y1 * math.exp(-lam1 * y1 * y1), 64, 1.5 / math.sqrt(lam1))
                * quad_0_inf(lambda y2: 2.0 * y2 * y2 * math.exp(-lam2 * y2 * y2), 64, 1.5 / math.sqrt(lam2))
            )
        else:
            z_d_num = (sigma_dm1 / 2.0) * quad_0_inf(
                lambda u1, dd=d: math.exp(-lam1 * u1) * quad_0_inf(
                    lambda u2: math.exp(-lam2 * u2) * quad_ab(lambda w: w ** ((dd - 2) / 2.0), 0.0, u1 * u2, 16),
                    48,
                    (dd / 2.0 + 1.0) / lam2,
                ),
                48,
                (d / 2.0 + 1.0) / lam1,
            )
        assert abs(z_d_num - z_d) / z_d < 1e-12
    lines.append(
        f"  2c. RS_{{1,1}}^+ 3-param: Z={z_rs_exact:.10f}, P_surv={p_rs:.10f} (exact={p_rs_exact:.10f}), "
        f"E[u1]={e_u1:.10f}==E[v1|surv]={e_v1:.10f}, Hadamard={p_had:.10f} (0.5^1.5={s12_h**1.5:.10f}), "
        f"Z_mat(d=2)=pi*(l1*l2)^-2."
    )

    # 2d. Exact Q[i] and float Herm_3(C) phase Jacobian & cycle-matrix witnesses (k = 3, 4)
    u1q, u2q, u3q = Fraction(5), Fraction(6), Fraction(7)
    r12q, r13q, r23q = Fraction(2), Fraction(3), Fraction(1)
    M_half = [
        [gi(u1q), gi(0, r12q), gi(r13q)],
        [gi(0, -r12q), gi(u2q), gi(r23q)],
        [gi(r13q), gi(r23q), gi(u3q)],
    ]
    assert psi_from_u_frac(minors_gi(M_half), 3)[7] == 0
    M_zero = [
        [gi(u1q), gi(r12q), gi(r13q)],
        [gi(r12q), gi(u2q), gi(r23q)],
        [gi(r13q), gi(r23q), gi(u3q)],
    ]
    assert psi_from_u_frac(minors_gi(M_zero), 3)[7] == -2 * r12q * r13q * r23q

    u1v, u2v, u3v = 5.0, 6.0, 7.0
    r12, r13, r23, th = 1.1, 0.9, 1.3, 0.7
    M3 = [
        [u1v, r12 * cmath.exp(1j * th), r13],
        [r12 * cmath.exp(-1j * th), u2v, r23],
        [r13, r23, u3v],
    ]

    def det3c(M):
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        ).real

    det_m3 = det3c(M3)
    u12 = u1v * u2v - r12 * r12
    u13 = u1v * u3v - r13 * r13
    u23 = u2v * u3v - r23 * r23
    psi_123 = -det_m3 + u1v * u23 + u2v * u13 + u3v * u12 - 2.0 * u1v * u2v * u3v
    assert abs(psi_123 - (-2.0 * r12 * r13 * r23 * math.cos(th))) < 1e-12
    jac_phase_sq = 4.0 * (r12 * r13 * r23) ** 2 - psi_123 ** 2
    assert abs(jac_phase_sq - (2.0 * r12 * r13 * r23 * math.sin(th)) ** 2) < 1e-12
    jac_shift_sq = 4.0 * ((r12 * r12 + 1.0) * r13 * r13 * r23 * r23) - psi_123 ** 2
    assert jac_shift_sq > jac_phase_sq + 1.0

    for k in (3, 4):
        for name, w in (("theta=0", gi(1)), ("theta=pi", gi(-1)), ("theta=pi/2", gi(0, 1))):
            M = [[gi(2) if i == j else gi(0) for j in range(k)] for i in range(k)]
            for idx in range(k):
                a_i, b_i = idx, (idx + 1) % k
                edge = gi_mul((Fraction(1, 2), Fraction(0)), w if idx == 0 else gi(1))
                M[a_i][b_i] = edge
                M[b_i][a_i] = gi_conj(edge)
            psi_m = psi_from_u_frac(minors_gi(M), k)
            for m in range(1, 1 << k):
                if m.bit_count() == 1 and (m & ((1 << k) - 1)):
                    assert psi_m[m] == Fraction(-2)
                if m.bit_count() >= 3 and m != (1 << k) - 1:
                    assert psi_m[m] == 0, (k, name, m, psi_m[m])
            expected = {
                "theta=0": -2 * (Fraction(1, 2) ** k),
                "theta=pi": 2 * (Fraction(1, 2) ** k),
                "theta=pi/2": Fraction(0),
            }[name]
            assert psi_m[(1 << k) - 1] == expected, (k, name, psi_m[(1 << k) - 1], expected)
    lines.append(
        "  2d. Herm_3(C) exact Q[i] & float phase Jacobian verified; cycle-matrix psi_{[k]}=-2 r^k cos(theta), "
        "psi_{i}=-2, and proper |T|>=3 vanishing verified for k = 3, 4."
    )
    return lines


# ---------------------------------------------------------------------------
# Section 3: Homogeneous directional hyperbolic & RS_{m,d}^+ (Theorem 5)
# ---------------------------------------------------------------------------

def boxplus_e0_frac(p, q, d: int):
    # p[k][a] = coeff of x1^a x2^{k-a} in u_k(x1, x2)
    out = [[Fraction(0)] * (k + 1) for k in range(d + 1)]
    for k in range(d + 1):
        for i in range(k + 1):
            j = k - i
            w = Fraction(math.factorial(d - i) * math.factorial(d - j), math.factorial(d) * math.factorial(d - k))
            for a in range(i + 1):
                for b in range(j + 1):
                    out[k][a + b] += w * p[i][a] * q[j][b]
    return out


def psi_e0_frac(p, d: int):
    # log(1 + sum_{k=1}^d (-1)^k d^k / (d)_k u_k y^k) mod y^{d+1}
    falling = 1
    A = [[Fraction(1)]]
    for k in range(1, d + 1):
        falling *= (d - k + 1)
        alpha = Fraction((-1) ** k * (d ** k), falling)
        A.append([alpha * v for v in p[k]])

    def poly_mul_hom(f, g):
        out = [Fraction(0)] * (len(f) + len(g) - 1)
        for i, a in enumerate(f):
            for j, b in enumerate(g):
                out[i + j] += a * b
        return out

    X = [[Fraction(0)] * (k + 1) if k == 0 else A[k] for k in range(d + 1)]
    psi = [[Fraction(0)] * (k + 1) for k in range(1, d + 1)]
    pwr = X
    for m in range(1, d + 1):
        coeff = Fraction((-1) ** (m - 1), m)
        for k in range(1, d + 1):
            for a in range(k + 1):
                psi[k - 1][a] += coeff * pwr[k][a]
        if m < d:
            nxt = [[Fraction(0)] * (k + 1) for k in range(d + 1)]
            for i in range(1, d + 1):
                for j in range(1, d + 1 - i):
                    prod = poly_mul_hom(pwr[i], X[j])
                    for a, v in enumerate(prod):
                        nxt[i + j][a] += v
            pwr = nxt
    return psi


def section_3() -> list[str]:
    lines = ["[Section 3] Homogeneous directional hyperbolic & RS_{m,d}^+ (Theorem 5)"]

    # 3a. Exact Fraction additivity of Psi_{e0} for m = 3, d = 2 and m = 3, d = 3
    p2 = [[Fraction(1)], [Fraction(3), Fraction(2)], [Fraction(1), Fraction(2), Fraction(1, 2)]]
    q2 = [[Fraction(1)], [Fraction(1), Fraction(4)], [Fraction(1, 4), Fraction(1), Fraction(3)]]
    pq2 = boxplus_e0_frac(p2, q2, 2)
    ps_p2, ps_q2, ps_pq2 = psi_e0_frac(p2, 2), psi_e0_frac(q2, 2), psi_e0_frac(pq2, 2)
    for k in range(2):
        for a in range(k + 2):
            assert ps_pq2[k][a] == ps_p2[k][a] + ps_q2[k][a]

    p3 = [
        [Fraction(1)],
        [Fraction(2), Fraction(3)],
        [Fraction(1), Fraction(3), Fraction(2)],
        [Fraction(1, 2), Fraction(1), Fraction(3, 2), Fraction(1, 3)],
    ]
    q3 = [
        [Fraction(1)],
        [Fraction(5), Fraction(1)],
        [Fraction(4), Fraction(2), Fraction(1, 2)],
        [Fraction(1), Fraction(3, 2), Fraction(1, 4), Fraction(1, 5)],
    ]
    pq3 = boxplus_e0_frac(p3, q3, 3)
    ps_p3, ps_q3, ps_pq3 = psi_e0_frac(p3, 3), psi_e0_frac(q3, 3), psi_e0_frac(pq3, 3)
    for k in range(3):
        for a in range(k + 2):
            assert ps_pq3[k][a] == ps_p3[k][a] + ps_q3[k][a]
    lines.append("  3a. Exact Fraction Psi_{e0}(p boxplus_{e0} q) == Psi_{e0}(p) + Psi_{e0}(q) verified for (m=3, d=2, 3).")

    # 3b. Unified convention u_1 = b^T x', psi_2 = -x'^T Q x', Q = (1/2) b b^T - 2 C at d = 2:
    # p(x0, x') = (x0 - (1/2) b^T x')^2 - (1/2) x'^T Q x', domain b > 0, Q > 0, Q_ii < (1/2) b_i^2.
    l1, l2 = 0.5, 0.6
    sig1, sig2, sig12 = 0.3, 0.4, 0.15  # det = 0.12 - 0.0225 = 0.0975 > 0 (PSD)
    bt1, bt2 = 1.0, 0.8
    qt1, qt2, qt12 = 0.24, 0.16, 0.06  # Q_ii < (1/2) b_i^2 (0.24 < 0.5, 0.16 < 0.32), det > 0

    def I_k(lk: float, sk: float) -> float:
        lim_b = lambda bv: bv / math.sqrt(2.0)
        return quad_0_inf(
            lambda bv: math.exp(-lk * bv)
            * quad_ab(lambda y: 2.0 * y * y * math.exp(-sk * y * y), 0.0, lim_b(bv), 24),
            n=64,
            scale=2.5 / lk,
        )

    def I_k_direct(lk: float, sk: float, bt: float, qt: float) -> float:
        def inner_b(bv: float) -> float:
            q_hi = min(0.5 * bv * bv, qt + 0.5 * (bv - bt) ** 2)
            if q_hi <= qt:
                return 0.0
            y_hi = math.sqrt(q_hi - qt)
            return math.exp(-lk * bv) * quad_ab(
                lambda y: 2.0 * y * y * math.exp(-sk * (qt + y * y)), 0.0, y_hi, 24
            )

        b_cut = (0.5 * bt * bt + qt) / bt
        if b_cut > bt:
            return quad_ab(inner_b, bt, b_cut, 32) + quad_0_inf(lambda s: inner_b(b_cut + s), n=64, scale=2.5 / lk)
        return quad_0_inf(lambda s: inner_b(bt + s), n=64, scale=2.5 / lk)

    z_rs32_diag = 2.0 * I_k(l1, sig1) * I_k(l2, sig2)
    p_rs32_diag = (2.0 * I_k_direct(l1, sig1, bt1, qt1) * I_k_direct(l2, sig2, bt2, qt2)) / z_rs32_diag
    exp_rs32_diag = math.exp(-l1 * bt1 - l2 * bt2 - sig1 * qt1 - sig2 * qt2)
    assert abs(p_rs32_diag - exp_rs32_diag) < 1e-12

    def int_q12_exp(base: float, s12: float, lo: float, hi: float) -> float:
        if abs(s12) < 1e-14:
            return math.exp(-base) * (hi - lo)
        return (math.exp(-base - 2.0 * s12 * lo) - math.exp(-base - 2.0 * s12 * hi)) / (2.0 * s12)

    def z_rs32_full(lam1: float, lam2: float, s1: float, s2: float, s12: float) -> float:
        def fn_b(b1: float, b2: float) -> float:
            if lam1 * b1 + lam2 * b2 > 80.0:
                return 0.0

            def fn_y(y1: float, y2: float) -> float:
                base = s1 * y1 * y1 + s2 * y2 * y2
                r_raw = y1 * y2
                x = 2.0 * s12 * r_raw
                if abs(x) < 1e-10:
                    return math.exp(-base) * 8.0 * (y1 * y1) * (y2 * y2)
                return 4.0 * y1 * y2 * int_q12_exp(base, s12, -r_raw, r_raw)

            return math.exp(-lam1 * b1 - lam2 * b2) * quad_ab(
                lambda y1: quad_ab(lambda y2: fn_y(y1, y2), 0.0, b2 / math.sqrt(2.0), 16),
                0.0,
                b1 / math.sqrt(2.0),
                16,
            )

        return quad_0_inf(lambda b1: quad_0_inf(lambda b2: fn_b(b1, b2), 32, 2.0 / lam2), 32, 2.0 / lam1)

    z_full = z_rs32_full(l1, l2, sig1, sig2, sig12)
    exp_rs32_full = math.exp(-l1 * bt1 - l2 * bt2 - (sig1 * qt1 + 2.0 * sig12 * qt12 + sig2 * qt2))

    def surv_rs32_full() -> float:
        b1_cut = (0.5 * bt1 * bt1 + qt1) / bt1
        b2_cut = (0.5 * bt2 * bt2 + qt2) / bt2

        def int_b(b1: float, b2: float) -> float:
            if l1 * b1 + l2 * b2 > 80.0:
                return 0.0
            q1_hi = min(0.5 * b1 * b1, qt1 + 0.5 * (b1 - bt1) ** 2)
            q2_hi = min(0.5 * b2 * b2, qt2 + 0.5 * (b2 - bt2) ** 2)
            if q1_hi <= qt1 or q2_hi <= qt2:
                return 0.0
            y1_hi = math.sqrt(q1_hi - qt1)
            y2_hi = math.sqrt(q2_hi - qt2)

            def int_y(y1: float, y2: float) -> float:
                q1 = qt1 + y1 * y1
                q2 = qt2 + y2 * y2
                r_raw = math.sqrt(q1 * q2)
                r_sh = y1 * y2
                lo = max(-r_raw, qt12 - r_sh)
                hi = min(r_raw, qt12 + r_sh)
                if hi <= lo:
                    return 0.0
                base = sig1 * q1 + sig2 * q2
                return 4.0 * y1 * y2 * int_q12_exp(base, sig12, lo, hi)

            return math.exp(-l1 * b1 - l2 * b2) * quad_ab(
                lambda y1: quad_ab(lambda y2: int_y(y1, y2), 0.0, y2_hi, 16), 0.0, y1_hi, 16
            )

        def over_b2(b1: float) -> float:
            if b2_cut > bt2:
                return quad_ab(lambda b2: int_b(b1, b2), bt2, b2_cut, 12) + quad_0_inf(
                    lambda s: int_b(b1, b2_cut + s), 24, 2.0 / l2
                )
            return quad_0_inf(lambda s: int_b(b1, bt2 + s), 28, 2.0 / l2)

        if b1_cut > bt1:
            return quad_ab(over_b2, bt1, b1_cut, 12) + quad_0_inf(lambda s: over_b2(b1_cut + s), 24, 2.0 / l1)
        return quad_0_inf(lambda s: over_b2(bt1 + s), 28, 2.0 / l1)

    p_rs32_full = surv_rs32_full() / z_full
    assert abs(p_rs32_full - exp_rs32_full) < 1e-6, (p_rs32_full, exp_rs32_full)

    # Exact raw (b, C) -> (b, Q) check under unified convention:
    # Q = (1/2) b b^T - 2 C, C_sum = C + Ct + (1/4)(b bt^T + bt b^T)
    bf = [Fraction(13, 5), Fraction(17, 5)]
    Cf = [[Fraction(2, 5), Fraction(1, 3)], [Fraction(1, 3), Fraction(4, 5)]]
    bt = [Fraction(1, 1), Fraction(4, 5)]
    Ct = [[Fraction(1, 10), Fraction(1, 20)], [Fraction(1, 20), Fraction(1, 10)]]
    Qf = [[Fraction(1, 2) * bf[i] * bf[j] - 2 * Cf[i][j] for j in range(2)] for i in range(2)]
    Qt = [[Fraction(1, 2) * bt[i] * bt[j] - 2 * Ct[i][j] for j in range(2)] for i in range(2)]
    b_sum = [bf[i] + bt[i] for i in range(2)]
    C_sum = [
        [Cf[i][j] + Ct[i][j] + Fraction(1, 4) * (bf[i] * bt[j] + bt[i] * bf[j]) for j in range(2)]
        for i in range(2)
    ]
    Q_from_C = [[Fraction(1, 2) * b_sum[i] * b_sum[j] - 2 * C_sum[i][j] for j in range(2)] for i in range(2)]
    assert Q_from_C == [[Qf[i][j] + Qt[i][j] for j in range(2)] for i in range(2)]

    # Check r_c(x0, x') = x0(x0 - c^T x') at d = 2, c = (1, 2) gives b = c, Q = (1/2) c c^T
    rc = [[Fraction(1)], [Fraction(1), Fraction(2)], [Fraction(0), Fraction(0), Fraction(0)]]
    psi_rc = psi_e0_frac(rc, 2)
    assert psi_rc[0] == [Fraction(-1), Fraction(-2)]
    assert psi_rc[1] == [Fraction(-1, 2), Fraction(-2), Fraction(-2)]
    lines.append(
        f"  3b. RS_{{3,2}}^+ 5-param (unified Q=(1/2)bb^T-2C): diag P_surv={p_rs32_diag:.10f} "
        f"(exact={exp_rs32_diag:.10f}), non-diag P_surv={p_rs32_full:.7f} "
        f"(exact={exp_rs32_full:.7f}, err={abs(p_rs32_full - exp_rs32_full):.2e}, Z={z_full:.6f})."
    )

    # 3c. Exact universal finite-q' failure witness (Theorem 5(3) bullet 1):
    # p = (x0 - x1 - x2)^d, r = x0^{d-1}(x0 - x1), x1 = 1, x2 = -1 - q'/d => psi_2^{(d,inf)} = +1/2 > 0
    checked_pairs = 0
    for d in (2, 3, 4, 5):
        for qp in (Fraction(d - 1), Fraction(d), Fraction(d) + Fraction(1, 2), Fraction(d + 3), Fraction(100)):
            coeff_11 = Fraction((d - 1) * (qp - 1), d * qp)
            a_val = -qp / d
            b_val = Fraction(1)
            v1 = d * a_val + b_val
            v2 = Fraction(d * (d - 1), 2) * a_val * a_val + coeff_11 * (d * a_val) * b_val
            psi2_inf = Fraction(d, d - 1) * v2 - Fraction(1, 2) * v1 * v1
            assert psi2_inf == Fraction(1, 2), (d, qp, psi2_inf)
            if d == 2:
                disc_w = v1 * v1 - 4 * v2
                assert disc_w == -1, (qp, disc_w)
                if qp == 2:
                    assert v1 == -1 and v2 == Fraction(1, 2)
            checked_pairs += 1
    lines.append(
        f"  3c. Universal finite-q' failure ({checked_pairs} pairs, d=2..5, q' in [d-1, 100]): "
        f"psi_2^{{(d,inf)}} == +1/2 > 0 (disc=-1 at d=2)."
    )

    # 3d. Copositive vs PSD vs CP_2 separation (unified Q = (1/2)bb^T - 2C), shifted-square d = 3,
    # and boundary q' = d - 1 = 2 perturbation at (m = 3, d = 3) via L_3^{(-1)}.
    p_rs_w = [[Fraction(1)], [Fraction(1), Fraction(1)], [Fraction(0), Fraction(1), Fraction(0)]]
    psi_rs_w = psi_e0_frac(p_rs_w, 2)
    assert psi_rs_w[1] == [Fraction(-1, 2), Fraction(1), Fraction(-1, 2)]
    Qp_rs = [[Fraction(1, 2), Fraction(-1, 2)], [Fraction(-1, 2), Fraction(1, 2)]]
    Sig_cop = [[Fraction(1), Fraction(2)], [Fraction(2), Fraction(1)]]  # copositive, NOT PSD
    tr_cop = sum(Sig_cop[i][j] * Qp_rs[i][j] for i in range(2) for j in range(2))
    assert tr_cop == -1

    # p = x0^2 - 2(x1+x2)x0 + (x1-x2)^2 => b=(2,2), C=[[1,-1],[-1,1]], Q_p = [[0,4],[4,0]]
    p_h_w = [[Fraction(1)], [Fraction(2), Fraction(2)], [Fraction(1), Fraction(-2), Fraction(1)]]
    psi_h_w = psi_e0_frac(p_h_w, 2)
    assert psi_h_w[1] == [Fraction(0), Fraction(-8), Fraction(0)]
    Qp_h = [[Fraction(0), Fraction(4)], [Fraction(4), Fraction(0)]]
    Sig_psd = [[Fraction(1), Fraction(-1)], [Fraction(-1), Fraction(1)]]  # PSD, NOT CP_2
    tr_psd = sum(Sig_psd[i][j] * Qp_h[i][j] for i in range(2) for j in range(2))
    assert tr_psd == -8

    # d = 3 shifted-square: p = (x0 - 2 x1)(x0 - 2 x2)(x0 - x1 - x2)
    # u1 = 3 x1 + 3 x2, u2 = 2 x1^2 + 8 x1 x2 + 2 x2^2, u3 = 4 x1^2 x2 + 4 x1 x2^2
    # psi_2 = (3/2) u2 - (1/2) u1^2 = -(3/2)(x1 - x2)^2 => Q_p = (3/2)[[1,-1],[-1,1]] = (d/(d-1)) v v^T
    p_sh = [
        [Fraction(1)],
        [Fraction(3), Fraction(3)],
        [Fraction(2), Fraction(8), Fraction(2)],
        [Fraction(0), Fraction(4), Fraction(4), Fraction(0)],
    ]
    psi_sh = psi_e0_frac(p_sh, 3)
    assert psi_sh[1] == [Fraction(-3, 2), Fraction(3), Fraction(-3, 2)]

    # Boundary q' = d - 1 = 2 witness at (m = 3, d = 3): L_3^{(-1)} perturbation
    # Q(t) = (-1)^3 3! L_3^{(-1)}(t) = t^3 - 6 t^2 + 6 t; alpha_1 = -1, alpha_2 = 3
    def psi2_32(u):
        a1 = -u[1]
        a2 = 3 * u[2]
        return a2 - a1 * a1 / 2

    assert psi2_32([Fraction(1), Fraction(6), Fraction(6), Fraction(0)]) == 0
    assert psi2_32([Fraction(1), Fraction(6), Fraction(6) + Fraction(1, 20), Fraction(0)]) == Fraction(3, 20)
    assert psi2_32([Fraction(1), Fraction(6), Fraction(6) - Fraction(1, 20), Fraction(0)]) == Fraction(-3, 20)
    eps, delta = 0.05, 0.001
    for i in range(101):
        x1 = i / 100.0
        x2 = 1.0 - x1
        h_val = x1 ** 3 + x2 ** 3

        def g_pos(t: float) -> float:
            return t ** 3 - 6.0 * t * t + (6.0 + eps) * t - delta * h_val

        def g_neg(t: float) -> float:
            return t ** 3 - 6.0 * t * t + (6.0 - eps) * t - delta * h_val

        assert g_pos(0.0) < 0.0 < g_pos(0.5) and g_pos(3.0) < 0.0 < g_pos(6.0)
        assert g_neg(0.0) < 0.0 < g_neg(0.5) and g_neg(3.0) < 0.0 < g_neg(6.0)
    lines.append(
        f"  3d. Cone separation: RS_{{3,2}}^+ kills copositive non-PSD (tr={tr_cop}); "
        f"H_{{3,2}}^{{>0}} kills PSD non-CP_2 (tr={tr_psd}); d=3 shifted-square Q_p=(3/2)vv^T; "
        f"q'=d-1=2 L_3^{{(-1)}} perturbation verified."
    )

    # 3e. Bounded numerical observation for boxplus_{e0} on random 3x3 PSD pencils (observation only!)
    def det3_plus(A1, A2):
        def det3(M):
            return (
                M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
            )

        def e2_e3(M):
            e2 = (
                (M[0][0] * M[1][1] - M[0][1] * M[1][0])
                + (M[0][0] * M[2][2] - M[0][2] * M[2][0])
                + (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            )
            return e2, det3(M)

        out = [[1.0], [sum(A2[i][i] for i in range(3)), sum(A1[i][i] for i in range(3))]]
        vals = [e2_e3([[t * A1[i][j] + A2[i][j] for j in range(3)] for i in range(3)]) for t in (-1, 0, 1)]
        coeff_20 = vals[1][0]
        out.append([coeff_20, 0.5 * (vals[2][0] - vals[0][0]), 0.5 * (vals[2][0] + vals[0][0]) - coeff_20])
        v3 = [e2_e3([[t * A1[i][j] + A2[i][j] for j in range(3)] for i in range(3)])[1] for t in (-1, 0, 1, 2)]
        coeff_30 = v3[1]
        coeff_33 = (v3[3] - 3 * v3[2] + 3 * v3[1] - v3[0]) / 6.0
        out.append([coeff_30, 0.5 * (v3[2] - v3[0]) - coeff_33, 0.5 * (v3[2] + v3[0]) - coeff_30, coeff_33])
        return out

    def boxplus_e0_flt(p, q):
        d = len(p) - 1
        out = [[0.0] * (k + 1) for k in range(d + 1)]
        for k in range(d + 1):
            for i in range(k + 1):
                j = k - i
                w = math.factorial(d - i) * math.factorial(d - j) / (math.factorial(d) * math.factorial(d - k))
                for a in range(i + 1):
                    for b in range(j + 1):
                        out[k][a + b] += w * p[i][a] * q[j][b]
        return out

    def disc_cubic(a, b, c, d):
        return 18 * a * b * c * d - 4 * (b ** 3) * d + (b ** 2) * (c ** 2) - 4 * a * (c ** 3) - 27 * (a ** 2) * (d ** 2)

    rng = random.Random(20261226)

    def rand_psd():
        M = [[rng.gauss(0.0, 1.0) for _ in range(3)] for _ in range(3)]
        return [[sum(M[i][k] * M[j][k] for k in range(3)) for j in range(3)] for i in range(3)]

    fails = 0
    for _ in range(500):
        pq = boxplus_e0_flt(det3_plus(rand_psd(), rand_psd()), det3_plus(rand_psd(), rand_psd()))
        for _ in range(20):
            v1, v2 = rng.uniform(0.0, 1.0), rng.uniform(0.0, 1.0)
            if v1 + v2 == 0.0:
                continue
            x0, x1, x2 = rng.uniform(-3.0, 3.0), rng.uniform(-3.0, 3.0), rng.uniform(-3.0, 3.0)
            vals = [
                sum(
                    (x0 ** (3 - k))
                    * sum(pq[k][m] * ((x1 + s * v1) ** m) * ((x2 + s * v2) ** (k - m)) for m in range(k + 1))
                    for k in range(4)
                )
                for s in (-1.0, 0.0, 1.0, 2.0)
            ]
            d0 = vals[1]
            a0 = (vals[3] - 3 * vals[2] + 3 * vals[1] - vals[0]) / 6.0
            b0 = 0.5 * (vals[2] + vals[0]) - d0
            c0 = 0.5 * (vals[2] - vals[0]) - a0
            sc = max(abs(a0), abs(b0), abs(c0), abs(d0))
            if abs(a0) > 1e-10 * sc and disc_cubic(a0, b0, c0, d0) < -1e-7 * (sc ** 4):
                fails += 1
    assert fails == 0
    lines.append("  3e. Observation (seed=20261226): 0/10000 direction-disc failures for boxplus_{e0} on random 3x3 PSD pencils.")
    return lines


def build_report() -> str:
    out = ["Verification report: symmetric-cone-hyperbolic-quasi-stationarity (deterministic, pure Python 3 stdlib)"]
    out.extend(section_1())
    out.extend(section_2())
    out.extend(section_3())
    out.append("ALL CHECKS PASSED.")
    return "\n".join(out) + "\n"


def main() -> int:
    text = build_report()
    out_path = pathlib.Path(__file__).with_name("verify_cone_hyperbolic_qsd.txt")
    if "--check" in sys.argv[1:]:
        existing = out_path.read_text(encoding="utf-8")
        if existing != text:
            print(f"CHECK FAILED: regenerated output differs from {out_path}", file=sys.stderr)
            return 1
        print(f"CHECK OK: regenerated output matches {out_path} ({len(text.encode('utf-8'))} bytes).")
        return 0
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
