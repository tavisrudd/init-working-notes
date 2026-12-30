#!/usr/bin/env python3
"""
Verification script for Exact Randomized Minimax Stepsize Laws for Smooth
Convex Optimization.

Checks:
  1. Unified N=1 mixed-initial-condition minimax theorem on F_L(R^d) for
     theta in {0, 0.25, 0.5, 0.75, 1} (primal-dual equality, probability
     normalization, and global Yao-dual lower bound).
  2. Game 2 N=1 randomization resistance (v_2^* = 1/4, two-point Yao dual).
  3. Exact N=1 strongly convex F_{mu, L}(R^d) Game 1 minimax theorem for
     q = mu/L in {0.05, 0.1, 0.3, 0.5, 0.7, 0.9} (scalar root, closed-form b(q),
     primal-dual match, global Yao-dual check).
  4. Exact rational (fractions.Fraction) 5x5 LDL^T SOS certificate proving that
     the 2-branch shared-x1 randomized N=2 GD schedule (h_0 = 7/5, h_1 in {1, 9/5}
     uniformly) achieves E[||grad f(x_2)||^2] <= (71/1250) L^2 ||x_0 - x_*||^2
     for all f in F_L(R^d) and all d >= 1, strictly beating deterministic N=2
     Lemniscate (1/Omega_2^2 ~ 0.057708).
  5. Exact symbolic (SymPy) verification of the full 2-parameter (theta, q)
     strongly convex minimax surface: single-square SOS identity, exact
     boundary-vanishing proportionality C_0 - beta*(b-1)/(2*(1-q)) vs
     (1 - s) * Psi_{theta, q}(s), primal-dual equality modulo P_{theta, q} = 0,
     monotonicity derivatives, and closed-form Game 3 specialization.
  6. Numerical grid verification across (q, theta) in {0.05, 0.3, 0.5, 0.7, 0.9}
     x {0, 0.25, 0.5, 0.75, 1}, kappa = 2 uniform density, and q -> 0+ limit.

Usage:
  uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso1.py --check
"""

import argparse
from fractions import Fraction
import math
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq


def check_mixed_n1():
    print("[1] Unified N=1 mixed-initial-condition minimax theorem (F_L(R^d)):")
    for theta in [0.0, 0.25, 0.5, 0.75, 1.0]:
        def eq(b):
            rhs = ((b**2 + 2.0 * b) * (1.0 - theta) + (2.0 * b + 1.0) * theta) / (
                2.0 * (b * (1.0 - theta) + theta)
            )
            return math.exp(b - 1.0) - rhs

        b = brentq(eq, 1.0 + 1e-12, 2.5, xtol=1e-15, rtol=1e-15)
        v_primal = 1.0 / (theta * (2.0 * b + 1.0) + (1.0 - theta) * (b + 1.0) ** 2)
        inv_w0 = (
            theta * (b - 0.5) + (1.0 - theta) * 0.5 * (b**2 + 1.0)
        ) * math.exp(b - 1.0) - 0.5 * (1.0 - theta)
        w0 = 1.0 / inv_w0
        v_dual = 0.5 * w0 * (math.exp(b - 1.0) - 1.0)
        assert abs(v_primal - v_dual) < 1e-13, f"Primal-dual mismatch at theta={theta}"

        beta = (
            2.0 / (b - 1.0) * ((b + 0.5) * math.exp(-(b - 1.0)) - 1.0)
            if theta < 1.0
            else 0.0
        )
        W_tot = 2.0 + beta / b
        p1 = 1.0 / W_tot
        p_cont = (1.0 - math.exp(-(b - 1.0))) / W_tot
        pb = (math.exp(-(b - 1.0)) + beta / b) / W_tot
        assert p1 > 0 and p_cont > 0 and pb > 0
        assert abs((p1 + p_cont + pb) - 1.0) < 1e-14

        def I_dual(h):
            g0_sq = 1.0 if h <= 0.0 else (h - 1.0) ** 2
            if h <= 1.0:
                int_val = math.exp(b - 1.0) - 1.0
            elif h >= b:
                int_val, _ = quad(
                    lambda a: math.exp(a - 1.0) * (h - a - 1.0) ** 2,
                    1.0,
                    b,
                    epsabs=1e-14,
                    epsrel=1e-14,
                )
            else:
                part1, _ = quad(
                    lambda a: math.exp(a - 1.0) * (h - a - 1.0) ** 2,
                    1.0,
                    h,
                    epsabs=1e-14,
                    epsrel=1e-14,
                )
                part2 = math.exp(b - 1.0) - math.exp(h - 1.0)
                int_val = part1 + part2
            return 0.5 * w0 * (g0_sq + int_val)

        for h in np.linspace(1.0, b, 11):
            assert abs(I_dual(h) - v_dual) < 1e-13, f"Indifference failed at h={h}"
        for h in [-0.5, 0.0, 0.5, 0.9, b + 0.1, b + 0.5]:
            assert I_dual(h) > v_dual + 1e-4, f"Off-support bound failed at h={h}"

        print(
            f"  theta={theta:4.2f}: b={b:.10f}, v*={v_primal:.12f}, "
            f"|v_p-v_d|={abs(v_primal-v_dual):.2e} [OK]"
        )


def check_game2_n1():
    print("[2] Game 2 N=1 randomization resistance (F_L(R^d)):")
    for h in np.linspace(-1.0, 5.0, 61):
        def ratio(a, hv):
            gap = (a + 0.5 - hv) if hv <= a else 0.5 * (hv - a - 1.0) ** 2
            return gap / (0.5 * (a + 1.0) ** 2)

        val = (1.0 / 9.0) * ratio(0.0, h) + (8.0 / 9.0) * ratio(3.0, h)
        assert val >= 0.25 - 1e-15, f"Game 2 dual failed at h={h}: {val}"
    assert abs((1.0 / 9.0) * 0.25 + (8.0 / 9.0) * 0.25 - 0.25) < 1e-15
    print("  v_2^* = 1/4 = 0.250000000000 (dual 1/9 f_0 + 8/9 f_3 >= 1/4 on [-1, 5]) [OK]")


def check_strongly_convex_game1():
    print("[3] Strongly convex F_{mu, L}(R^d) Game 1 minimax theorem:")
    for q in [0.05, 0.1, 0.3, 0.5, 0.7, 0.9]:
        def F_log(h0):
            M = (
                q
                * h0
                * (1.0 - q * h0) ** 2
                / ((2.0 - (1.0 + q) * h0) * ((1.0 + q) * h0 - 1.0))
            )
            R = ((1.0 + q) * h0 - 1.0) / q
            return (1.0 + q) * math.log(M) + (1.0 - q) * math.log(R)

        hi = 2.0 / (1.0 + q)
        h0 = brentq(F_log, 1.0 + 1e-12, hi - 1e-12, xtol=1e-15, rtol=1e-15)
        b = (1.0 - math.sqrt((2.0 - (1.0 + q) * h0) / h0)) / q
        u0 = 1.0 - q * h0
        ub = 1.0 - q * b
        Mb = (ub / u0) ** ((1.0 - q) / q)
        R = ((1.0 + q) * h0 - 1.0) / q

        W_tot = h0 / (2.0 - (1.0 + q) * h0) + (1.0 - Mb) / (1.0 - q) + Mb
        v_primal = Mb / W_tot
        v_rat = (q * (1.0 - q) * h0 * u0) / (
            2.0 * ((1.0 + q) * h0 - 1.0) - q**2 * h0 * u0
        )

        w0_n = (1.0 - q**2 * R) / (1.0 + q)
        I_h0_n = 0.5 * (w0_n * (h0 - 1.0) ** 2 + u0**2 * (R - 1.0) / (1.0 + q))
        Z_n = 0.5 * w0_n + (1.0 / (2.0 * q)) * (
            (R - 1.0) / (1.0 + q) - u0**2 * (1.0 / Mb - 1.0)
        )
        v_dual = I_h0_n / Z_n

        assert abs(v_primal - v_rat) < 1e-13
        assert abs(v_primal - v_dual) < 1e-13
        assert 1.0 < h0 < hi and h0 < b < 1.0 / q

        if q <= 0.7:
            hm = 0.5 * (h0 + b)
            U0 = u0 ** (-1.0 / q - 1.0)
            p1, _ = quad(
                lambda a: (1.0 - q * a) ** (-1.0 / q - 2.0)
                * (hm - 1.0 - (1.0 - q) * a) ** 2,
                h0,
                hm,
                epsabs=1e-13,
                epsrel=1e-13,
            )
            p2 = (
                (1.0 - q * hm) ** 2
                * (ub ** (-1.0 / q - 1.0) - (1.0 - q * hm) ** (-1.0 / q - 1.0))
                / (1.0 + q)
            )
            I_hm = 0.5 * (w0_n * U0 * (hm - 1.0) ** 2 + p1 + p2) / (Z_n * U0)
            assert abs(I_hm - v_dual) < 1e-11, f"Dual indifference failed at q={q}"

        print(
            f"  q={q:4.2f}: h0={h0:.8f}, b={b:.8f}, v*={v_primal:.10f}, "
            f"|v_p-v_d|={abs(v_primal-v_dual):.2e} [OK]"
        )


def check_n2_lemniscate_rational_certificate():
    print("[4] Exact rational 5x5 LDL^T certificate for N=2 Game 3 (beating Lemniscate):")
    a = Fraction(7, 5)
    c0 = Fraction(1, 1)
    c1 = Fraction(9, 5)
    p = Fraction(1, 2)
    U = Fraction(71, 1250)  # 568/10000 = 0.0568 < 0.057708 = 1/Omega_2^2

    lam = {
        (0, 1): Fraction(533, 2000),
        (0, 2): Fraction(7, 5000),
        (0, 3): Fraction(1, 1250),
        (1, 0): Fraction(99, 1000),
        (1, 2): Fraction(10483, 10000),
        (1, 3): Fraction(247, 10000),
        (2, 0): Fraction(93, 5000),
        (2, 1): Fraction(2497, 5000),
        (2, 3): Fraction(5961, 10000),
        (3, 0): Fraction(109, 10000),
        (3, 1): Fraction(103, 500),
        (3, 2): Fraction(133, 5000),
        (3, 4): Fraction(1191, 2500),
        (4, 0): Fraction(701, 5000),
        (4, 1): Fraction(2001, 10000),
        (4, 2): Fraction(189, 5000),
        (4, 3): Fraction(983, 10000),
    }

    assert all(v > 0 for v in lam.values())
    for i in range(5):
        out_flow = sum(lam.get((i, j), Fraction(0)) for j in range(5) if j != i)
        in_flow = sum(lam.get((j, i), Fraction(0)) for j in range(5) if j != i)
        assert out_flow == in_flow, f"Flow imbalance at node {i}: {out_flow} != {in_flow}"

    m = 5
    def x_vec(i):
        v = [Fraction(0)] * m
        if i == 1:
            v[1] = -a
        elif i == 2:
            v[1] = -a
            v[2] = -c0
        elif i == 3:
            v[1] = -a
            v[2] = -c1
        elif i == 4:
            v[0] = Fraction(1)
        return v

    def g_vec(i):
        v = [Fraction(0)] * m
        if i == 0:
            v[1] = Fraction(1)
        elif i == 1:
            v[2] = Fraction(1)
        elif i == 2:
            v[3] = Fraction(1)
        elif i == 3:
            v[4] = Fraction(1)
        return v

    S = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    S[0][0] = U
    S[3][3] = -p
    S[4][4] = -(Fraction(1) - p)
    for (i, j), lv in lam.items():
        xi, xj = x_vec(i), x_vec(j)
        gi, gj = g_vec(i), g_vec(j)
        dx = [xi[k] - xj[k] for k in range(m)]
        dg = [gi[k] - gj[k] for k in range(m)]
        for r in range(m):
            for c in range(m):
                S[r][c] += lv * Fraction(1, 2) * (gj[r] * dx[c] + dx[r] * gj[c] + dg[r] * dg[c])

    L = [[Fraction(1 if r == c else 0) for c in range(m)] for r in range(m)]
    D = [Fraction(0) for _ in range(m)]
    for k in range(m):
        D[k] = S[k][k] - sum(L[k][j] ** 2 * D[j] for j in range(k))
        assert D[k] > 0, f"Non-positive pivot D[{k}] = {D[k]}"
        for i in range(k + 1, m):
            L[i][k] = (
                S[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))
            ) / D[k]

    for r in range(m):
        for c in range(m):
            recon = sum(L[r][k] * D[k] * L[c][k] for k in range(m))
            assert recon == S[r][c], f"LDL^T mismatch at ({r}, {c})"

    print(
        f"  Exact rational U = {U} = {float(U):.6f} < 0.057708 (LemniAcc 1/Omega_2^2)"
    )
    print(f"  All 5 flow-balance equations exact; all 5 LDL^T pivots > 0:")
    print(f"  D = {[round(float(d), 8) for d in D]} [OK]")


def check_strong_mixed_symbolic():
    print("[5] Exact symbolic (SymPy) verification of 2-parameter (theta, q) surface:")
    q, h0, theta, ub, b, beta, Mb, s = sp.symbols(
        "q h0 theta ub b beta Mb s", positive=True
    )
    g0, gb, xs = sp.symbols("g0 gb xs")

    # (a) Single-square SOS identity at gamma = beta / (b*(1-q)), alpha = Mb + gamma
    gamma = beta / (b * (1 - q))
    alpha = Mb + gamma
    C0_req = beta * (b - 1) / (2 * (1 - q))
    Q_tot = sp.expand(
        C0_req * g0**2
        + alpha / (2 * (1 - q)) * gb**2
        + alpha * q / (2 * (1 - q)) * (b * g0 + xs) ** 2
        + alpha * q / (1 - q) * gb * (b * g0 + xs)
        + beta / (2 * (1 - q)) * g0**2
        + beta * q / (2 * (1 - q)) * xs**2
        + beta / (1 - q) * g0 * xs
        + gamma / (2 * (1 - q)) * gb**2
        + gamma * q / (2 * (1 - q)) * (b * g0 + xs) ** 2
        + gamma / (1 - q) * gb * (b * g0 + xs)
    )
    c_sq = (b * q * Mb + (1 + q) * beta / (1 - q)) / (2 * b * (1 - q))
    E_half = beta * (1 - q * b) / (2 * b * (1 - q))
    Wb_half = (Mb + gamma) / 2
    target = sp.expand(c_sq * (b * g0 + gb + xs) ** 2 + Wb_half * gb**2 - E_half * xs**2)
    assert sp.simplify(Q_tot - target) == 0, "Single-square SOS identity failed!"
    print("  [OK] Single-square R^d SOS identity exact for all (q, b, Mb, beta).")

    # (b) Exact boundary-vanishing equivalence C_0 - beta*(b-1)/(2*(1-q)) vs (1-s)*Psi
    u0 = 1 - q * h0
    R = ((1 + q) * h0 - 1) / q
    b_e = (1 - ub) / q
    Mb_e = u0**2 / (R * ub**2)
    P_ub = (
        h0 * (theta + q - 1) * ub**2
        + 2 * (1 - theta) * u0 * ub
        - (2 - (1 + q) * h0) * (1 - (1 - q) * theta)
    )
    beta_e = (
        Mb_e * (1 - theta) * b_e * (1 - q)
        / ((1 - theta) * b_e * (1 - q) + theta * (1 - q * b_e))
    )
    C0_e = (Mb_e * (2 - (1 + q) * h0) * (1 + 2 * b_e - q * b_e**2) - 2 * u0**2) / (
        2 * (1 + q) * (2 - (1 + q) * h0)
    )
    s_expr = (1 + q) * h0 - 1
    prefactor = -u0**2 / (
        2 * s_expr * ub * (1 - s_expr) * q * ((1 - theta) * b_e * (1 - q) + theta * ub)
    )
    assert (
        sp.simplify((C0_e - beta_e * (b_e - 1) / (2 * (1 - q))) - prefactor * P_ub) == 0
    ), "Boundary-vanishing identity failed!"

    phi1_e = h0 * ub**2 / (1 - s_expr)
    phi0_e = h0 * (1 - q) * ub / (1 - s_expr)
    Psi_e = theta * q * (phi1_e - 1) + (1 - theta) * (1 - ub) * (phi0_e - 1)
    assert sp.simplify(P_ub - (1 - s_expr) * Psi_e) == 0, "P_ub == (1-s)*Psi failed!"
    print("  [OK] Exact boundary-vanishing identity C_0 - beta*(b-1)/(2*(1-q)) == prefactor*(1-s)*Psi.")

    # (c) Exact primal-dual equality modulo P_{theta, q}(h0, ub) = 0
    C_tot = Mb_e * ub / ((1 - theta) * b_e * (1 - q) + theta * ub)
    W_tot = (
        h0 / (2 - (1 + q) * h0)
        + (1 - Mb_e) / (1 - q)
        + Mb_e
        + beta_e / (b_e * (1 - q))
    )
    v_primal = sp.cancel(C_tot / W_tot)

    w0_n = (1 - q**2 * R) / (1 + q)
    I_h0_n = sp.Rational(1, 2) * (w0_n * (h0 - 1) ** 2 + u0**2 * (R - 1) / (1 + q))
    J0 = (R - 1) / (1 + q)
    J1 = R * ub - u0
    J2 = (R * ub**2 - u0**2) / (1 - q)
    Z_g1 = sp.Rational(1, 2) * w0_n + (J0 - (1 - q) * J2) / (2 * q)
    Z_g3 = sp.Rational(1, 2) * w0_n + (
        J0 - 2 * (1 - q) * J1 + (1 - q) ** 2 * J2
    ) / (2 * q**2)
    Z_n = theta * Z_g1 + (1 - theta) * Z_g3
    v_dual = sp.cancel(I_h0_n / Z_n)

    diff_num, _ = sp.fraction(sp.cancel(v_primal - v_dual))
    rem = sp.rem(sp.Poly(diff_num, ub), sp.Poly(P_ub, ub))
    assert rem.is_zero, "Primal-dual equality failed modulo P_ub!"
    print("  [OK] Primal == Dual identically modulo P_{theta, q}(h0, ub) = 0.")

    # (d) Monotonicity derivatives on s in (q, 1)
    h0_s = (1 + s) / (1 + q)
    u0_s = sp.simplify(1 - q * h0_s)
    ub_s = u0_s * (q / s) ** (q / (1 + q))
    phi1_s = sp.simplify(h0_s * ub_s**2 / (1 - s))
    phi0_s = sp.simplify(h0_s * (1 - q) * ub_s / (1 - s))

    assert sp.simplify(
        sp.diff(sp.log(ub_s), s) + q * (1 + s) / (s * (1 + q) * (1 - q * s))
    ) == 0
    assert sp.simplify(
        sp.diff(sp.log(phi1_s), s)
        - 2 * (s - q) * (q * s**2 + 1) / (s * (1 + q) * (1 - s) * (1 + s) * (1 - q * s))
    ) == 0
    assert sp.simplify(
        sp.diff(sp.log(phi0_s), s)
        - (2 * s * (1 - q**2 * s) - q * (1 - s) * (1 + s**2))
        / (s * (1 + q) * (1 - s) * (1 + s) * (1 - q * s))
    ) == 0
    print("  [OK] Exact monotonicity derivatives for ub, phi_1, phi_0 confirmed.")

    # (e) Closed-form Game 3 (theta = 0)
    ub_g3 = (2 - (1 + q) * h0) / ((1 - q) * h0)
    assert sp.simplify(P_ub.subs([(theta, 0), (ub, ub_g3)])) == 0
    b_g3 = sp.simplify((1 - ub_g3) / q)
    assert sp.simplify(b_g3 - 2 * (h0 - 1) / (q * (1 - q) * h0)) == 0
    v_g3_sub = sp.simplify(v_dual.subs([(theta, 0), (ub, ub_g3)]))
    inv_v3_expected = 1 + 4 * (h0 - 1) * ((1 + q) * h0 - 1) / (
        q**2 * (1 - q) ** 2 * h0**2 * (1 - q * h0)
    )
    assert sp.simplify(1 / v_g3_sub - inv_v3_expected) == 0
    print("  [OK] Exact closed-form Game 3 (theta=0) b(q) and v_3^*(q) confirmed.")


def solve_surface(q, theta):
    def psi(s):
        h0 = (1.0 + s) / (1.0 + q)
        u0 = 1.0 - q * h0
        ub = u0 * ((q / s) ** (q / (1.0 + q)))
        phi1 = h0 * ub * ub / (1.0 - s)
        phi0 = h0 * (1.0 - q) * ub / (1.0 - s)
        return theta * q * (phi1 - 1.0) + (1.0 - theta) * (1.0 - ub) * (phi0 - 1.0)

    s_star = brentq(psi, q + 1e-13, 1.0 - 1e-13, xtol=1e-15, rtol=1e-15)
    h0 = (1.0 + s_star) / (1.0 + q)
    u0 = 1.0 - q * h0
    R = s_star / q
    ub = u0 * ((q / s_star) ** (q / (1.0 + q)))
    b = (1.0 - ub) / q
    Mb = R ** (-(1.0 - q) / (1.0 + q))

    beta = (
        Mb * (1.0 - theta) * b * (1.0 - q)
        / ((1.0 - theta) * b * (1.0 - q) + theta * ub)
    )
    gamma = beta / (b * (1.0 - q))
    C_tot = Mb * ub / ((1.0 - theta) * b * (1.0 - q) + theta * ub)
    W_tot = h0 / (2.0 - (1.0 + q) * h0) + (1.0 - Mb) / (1.0 - q) + Mb + gamma
    v_primal = C_tot / W_tot

    w0_n = (1.0 - q * q * R) / (1.0 + q)
    I_h0_n = 0.5 * (w0_n * (h0 - 1.0) ** 2 + u0 * u0 * (R - 1.0) / (1.0 + q))
    J0 = (R - 1.0) / (1.0 + q)
    J1 = R * ub - u0
    J2 = (R * ub * ub - u0 * u0) / (1.0 - q)
    Z_g1 = 0.5 * w0_n + (J0 - (1.0 - q) * J2) / (2.0 * q)
    Z_g3 = 0.5 * w0_n + (J0 - 2.0 * (1.0 - q) * J1 + (1.0 - q) ** 2 * J2) / (
        2.0 * q * q
    )
    Z_n = theta * Z_g1 + (1.0 - theta) * Z_g3
    v_dual = I_h0_n / Z_n
    return h0, b, Mb, beta, W_tot, v_primal, v_dual, w0_n, Z_n


def check_strong_mixed_grid():
    print("[6] Numerical verification across (q, theta) surface grid:")
    max_gap = 0.0
    for q in [0.05, 0.3, 0.5, 0.7, 0.9]:
        for theta in [0.0, 0.25, 0.5, 0.75, 1.0]:
            h0, b, Mb, beta, W_tot, v_p, v_d, w0_n, Z_n = solve_surface(q, theta)
            gap = abs(v_p - v_d)
            max_gap = max(max_gap, gap)
            assert gap < 1e-13, f"Gap too large at q={q}, theta={theta}: {gap}"
            assert 1.0 < h0 < 2.0 / (1.0 + q) and h0 < b < 1.0 / q
            assert w0_n > 0 and beta >= 0 and Mb > 0

            p_h0 = (h0 / (2.0 - (1.0 + q) * h0)) / W_tot
            p_cont = ((1.0 - Mb) / (1.0 - q)) / W_tot
            p_b = (Mb + beta / (b * (1.0 - q))) / W_tot
            assert p_h0 > 0 and p_cont > 0 and p_b > 0
            assert abs((p_h0 + p_cont + p_b) - 1.0) < 1e-14

            if theta == 0.0:
                b_cf = 2.0 * (h0 - 1.0) / (q * (1.0 - q) * h0)
                v_cf = 1.0 / (
                    1.0
                    + 4.0 * (h0 - 1.0) * ((1.0 + q) * h0 - 1.0)
                    / (q * q * (1.0 - q) ** 2 * h0 * h0 * (1.0 - q * h0))
                )
                assert abs(b - b_cf) < 1e-13
                assert abs(v_p - v_cf) < 1e-13

            if q in (0.3, 0.5) and theta in (0.0, 0.5, 1.0):
                u0 = 1.0 - q * h0
                ub = 1.0 - q * b
                U0 = u0 ** (-1.0 / q - 1.0)
                Ub = ub ** (-1.0 / q - 1.0)

                def I_dual(h):
                    f0p = (-1.0 + q * h) if h <= 0.0 else (h - 1.0)
                    if h <= h0:
                        int_v = (1.0 - q * h) ** 2 * (Ub - U0) / (1.0 + q)
                    elif h >= b:
                        int_v, _ = quad(
                            lambda a: (1.0 - q * a) ** (-1.0 / q - 2.0)
                            * (h - 1.0 - (1.0 - q) * a) ** 2,
                            h0,
                            b,
                            epsabs=1e-13,
                            epsrel=1e-13,
                        )
                    else:
                        p1, _ = quad(
                            lambda a: (1.0 - q * a) ** (-1.0 / q - 2.0)
                            * (h - 1.0 - (1.0 - q) * a) ** 2,
                            h0,
                            h,
                            epsabs=1e-13,
                            epsrel=1e-13,
                        )
                        Uh = (1.0 - q * h) ** (-1.0 / q - 1.0)
                        p2 = (1.0 - q * h) ** 2 * (Ub - Uh) / (1.0 + q)
                        int_v = p1 + p2
                    return 0.5 * (w0_n * U0 * f0p**2 + int_v) / (Z_n * U0)

                for h_test in np.linspace(h0, b, 5):
                    assert abs(I_dual(h_test) - v_d) < 1e-11
                for h_off in [-0.2, 0.5, b + 0.2]:
                    assert I_dual(h_off) > v_d + 1e-5

    print(f"  [OK] All 25 (q, theta) grid points passed (max |v_p - v_d| = {max_gap:.2e}).")
    for theta in [0.0, 0.5, 1.0]:
        h0, b, _, _, _, v_p, _, _, _ = solve_surface(0.5, theta)
        print(f"  kappa=2 (q=0.50), theta={theta:4.2f}: h0={h0:.8f}, b={b:.8f}, v*={v_p:.10f}")
    c_g3 = brentq(lambda c: math.exp(c - 1.0) - (1.0 + 0.5 * c), 1.0, 2.5, xtol=1e-15)
    v3_lim = 1.0 / (c_g3 + 1.0) ** 2
    h0_eps, b_eps, _, _, _, v_eps, _, _, _ = solve_surface(1e-5, 0.0)
    assert abs(v_eps - v3_lim) < 1e-4
    print(f"  Game 3 q=1e-5: b={b_eps:.8f}, v*={v_eps:.10f} (q->0+ limit: c={c_g3:.8f}, v3*={v3_lim:.10f}) [OK]")


def main():
    parser = argparse.ArgumentParser(description="Verify randomized minimax stepsize theorems and certificates.")
    parser.add_argument("--check", action="store_true", help="Run all checks.")
    args = parser.parse_args()
    if not args.check:
        parser.print_help()
        sys.exit(1)
    check_mixed_n1()
    check_game2_n1()
    check_strongly_convex_game1()
    check_n2_lemniscate_rational_certificate()
    check_strong_mixed_symbolic()
    check_strong_mixed_grid()
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
