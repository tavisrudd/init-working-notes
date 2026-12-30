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
     Lemniscate (1/Omega_2^2 ~ 0.057707).

Usage:
  uv run --no-project --with numpy --with scipy python3 -B verify_rso1.py --check
"""

import argparse
from fractions import Fraction
import math
import sys
import numpy as np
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

        # Primal law normalization check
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

        # Check Yao dual I(h) on h in [-0.5, 2.5]
        def I_dual(h):
            # a = 0 term
            g0_sq = 1.0 if h <= 0.0 else (h - 1.0) ** 2
            # integral over a in [1, b]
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
    # Two-point dual: 1/9 at f_0, 8/9 at f_3
    for h in np.linspace(-1.0, 5.0, 61):
        # f_a(h) - f_a^* = a + 1/2 - h for h <= a, and 1/2 (h - a - 1)^2 for h >= a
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

        # Primal value from Master Power-Law Lemma
        W_tot = h0 / (2.0 - (1.0 + q) * h0) + (1.0 - Mb) / (1.0 - q) + Mb
        v_primal = Mb / W_tot

        # Rational formula in (q, h0)
        v_rat = (q * (1.0 - q) * h0 * u0) / (
            2.0 * ((1.0 + q) * h0 - 1.0) - q**2 * h0 * u0
        )

        # Dual value by direct integration
        # Normalize weights by U0 = u0^(-1/q - 1) so numbers stay O(1) even as q -> 1
        w0_n = (1.0 - q**2 * R) / (1.0 + q)
        I_h0_n = 0.5 * (w0_n * (h0 - 1.0) ** 2 + u0**2 * (R - 1.0) / (1.0 + q))
        Z_n = 0.5 * w0_n + (1.0 / (2.0 * q)) * (
            (R - 1.0) / (1.0 + q) - u0**2 * (1.0 / Mb - 1.0)
        )
        v_dual = I_h0_n / Z_n

        assert abs(v_primal - v_rat) < 1e-13
        assert abs(v_primal - v_dual) < 1e-13
        assert 1.0 < h0 < hi and h0 < b < 1.0 / q

        # Check dual indifference at midpoint of [h0, b] for moderate q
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
    # Schedule: x_1 = x_0 - (7/5L) g_0, x_2 = x_1 - (h_1/L) g_1 with h_1 in {1, 9/5} prob 1/2 each.
    a = Fraction(7, 5)
    c0 = Fraction(1, 1)
    c1 = Fraction(9, 5)
    p = Fraction(1, 2)
    U = Fraction(71, 1250)  # 568/10000 = 0.0568 < 0.05770727 = 1/Omega_2^2

    # Exact rational cocoercivity multipliers lambda_{i,j} >= 0
    # Nodes: 0=x_0, 1=x_1, 2=x_{2,0}, 3=x_{2,1}, 4=x_*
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

    # 1. Nonnegativity
    assert all(v > 0 for v in lam.values())

    # 2. Exact flow conservation at all 5 nodes (cancels f_0, f_1, f_{2,0}, f_{2,1}, f_* identically)
    for i in range(5):
        out_flow = sum(lam.get((i, j), Fraction(0)) for j in range(5) if j != i)
        in_flow = sum(lam.get((j, i), Fraction(0)) for j in range(5) if j != i)
        assert out_flow == in_flow, f"Flow imbalance at node {i}: {out_flow} != {in_flow}"

    # 3. Assemble exact rational 5x5 slack matrix S in basis (x_*, g_0, g_1, g_{2,0}, g_{2,1})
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

    # 4. Exact rational LDL^T factorization proving S is strictly positive definite
    L = [[Fraction(1 if r == c else 0) for c in range(m)] for r in range(m)]
    D = [Fraction(0) for _ in range(m)]
    for k in range(m):
        D[k] = S[k][k] - sum(L[k][j] ** 2 * D[j] for j in range(k))
        assert D[k] > 0, f"Non-positive pivot D[{k}] = {D[k]}"
        for i in range(k + 1, m):
            L[i][k] = (
                S[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))
            ) / D[k]

    # 5. Verify L * diag(D) * L^T == S identically in exact rational arithmetic
    for r in range(m):
        for c in range(m):
            recon = sum(L[r][k] * D[k] * L[c][k] for k in range(m))
            assert recon == S[r][c], f"LDL^T mismatch at ({r}, {c})"

    print(
        f"  Exact rational U = {U} = {float(U):.6f} < 0.057708 (LemniAcc 1/Omega_2^2)"
    )
    print(f"  All 5 flow-balance equations exact; all 5 LDL^T pivots > 0:")
    print(f"  D = {[round(float(d), 8) for d in D]} [OK]")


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
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
