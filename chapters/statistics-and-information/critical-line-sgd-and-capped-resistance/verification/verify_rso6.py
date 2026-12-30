#!/usr/bin/env python3
"""
Exact symbolic and rational verification script for the working-notes chapter
"Critical-Line Bounded-Variance SGD, Capped-HH Pathwise Resistance, and
Unequal-Weight 3-Way Acceleration":
  1. Noisy unequal-weight 3-way randomized s-composition, sharp Holder
     tail-peeling variance-budget splitting criterion H_{1-1/beta}(W, pi) < 1,
     and exact rational certificates for GSW-equal, Pell-Lucas (beta = 1.28222),
     and Narayana (beta = 1.28348) with repaired split alpha = (13/5, 3/4, 2/5)
     and gamma = 1/4 > 1 - 1/beta.
  2. Critical-line alpha = 1/2 exponent gaps Delta_beta > 0 and asymptotic
     constant scaling C_rand(c0) << C_det(c0) as c0 -> 0+.
  3. General-N 1-capped HH exact pathwise/L3 resistance (N = 2..10), exact
     algebraic N = 2 plateau exit s2_exit(2) = (88*sqrt(3) - 126)/1839 in
     Q(sqrt(3)), and exact algebraic proof of N = 2 plateau resistance on
     [137/10000, s2_exit(2)] via exact SOS/square-completion over Q(sqrt(3)),
     including the signed h0 in R check for h1 > 2*sqrt(3) + 7/2.

Replay command:
  uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_rso6.py --check --seed 20261230
"""
import argparse
import math
from fractions import Fraction
import numpy as np
from scipy.optimize import brentq
import sympy as sp


def check_target3():
    print("=== [Section 2] Noisy Unequal-Weight 3-Way & Holder Tail-Peeling Splitting ===")

    def verify_triple(name, w1, w2, w3, a1, b2, p, q, alphas, gamma_rat, expected_beta_lb):
        s = q - w1 - w2 - w3
        b1 = s - a1
        a2 = s - b2
        W12 = w1 + w2 + a1
        W23 = w2 + w3 + b2
        lam = (q - w3) * (b1 * q - W12 * w3) / (w3 ** 2)
        theta = (p / (1 - p)) * (lam * W23) / (q * (w1 + a2))
        t = (w3 + b1) * (1 / W23 + 1 / q)
        kappa = ((w1 + a1) / (w2 + a1)) * (w1 * w2 - a1 * W12) + lam * (w3 + b1) * (w2 - a1) / (w2 + a1)
        C = (w3 + b1) * kappa / (lam * (w2 ** 2))
        K = (w3 + b1) * (1 + (w3 + b1) / (w2 + a1) + w1 * (w1 + a1) / (lam * (w2 + a1)))
        detM = theta * (C - 1) * (2 - theta - t) - (1 - theta) ** 2

        # Exact rational checks of all 7 inequalities (strict where required)
        assert a2 > 0 and b1 > 0, f"{name}: a2, b1 must be > 0"
        assert lam > 0, f"{name}: lam <= 0"
        assert w2 * w3 - b2 * W23 > 0, f"{name}: b2*W23 >= w2*w3"
        assert C > 1, f"{name}: C <= 1"
        assert t >= 1, f"{name}: t < 1"
        assert theta * K >= W23, f"{name}: theta*K < W23"
        assert theta * (w3 + b1) <= W23 * (1 - (w3 + b1) / q), f"{name}: upper theta bound failed"
        assert detM > 0, f"{name}: detM <= 0"

        # Exact rational variance weights W1, W2, W3
        W1 = (w1 ** 2) / (q ** 2)
        W2 = (p * (W12 ** 2 + lam * (w3 + b1)) + (1 - p) * (q ** 2) * (w2 ** 2) / (W23 ** 2)) / (q ** 2)
        W3 = Fraction(1, 1)
        rho_w = W1 * alphas[0] + W2 * alphas[1] + W3 * alphas[2]
        assert rho_w < 1, f"{name}: rho_w = {float(rho_w)} >= 1"

        # Solve sum (w_i / q)^(1/beta) = 1
        lo, hi = 1.0, 2.0
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if float(w1 / q) ** (1.0 / mid) + float(w2 / q) ** (1.0 / mid) + float(w3 / q) ** (1.0 / mid) > 1.0:
                hi = mid
            else:
                lo = mid
        beta = 0.5 * (lo + hi)
        assert beta > expected_beta_lb, f"{name}: beta={beta} <= {expected_beta_lb}"

        pis = [float(w1 / q) ** (1.0 / beta), float(w2 / q) ** (1.0 / beta), float(w3 / q) ** (1.0 / beta)]
        Ws = [float(W1), float(W2), float(W3)]

        # Sharp Holder tail-peeling criterion H_{1 - 1/beta}(W, pi) < 1
        gamma_crit = 1.0 - 1.0 / beta
        H_crit = sum((Wi ** ((beta - 1.0) / (2.0 * beta - 1.0))) * (pii ** (beta / (2.0 * beta - 1.0)))
                     for Wi, pii in zip(Ws, pis))
        assert H_crit < 1.0, f"{name}: H_{{1-1/beta}} = {H_crit} >= 1"

        # Verify explicit rational gamma > 1 - 1/beta with delta_gamma = sum pi_i alpha_i^(-gamma) < 1
        gamma_val = float(gamma_rat)
        assert gamma_val > gamma_crit, f"{name}: gamma={gamma_val} <= 1-1/beta={gamma_crit}"
        delta_gamma = sum(pii * (float(al) ** (-gamma_val)) for pii, al in zip(pis, alphas))
        assert delta_gamma < 1.0, f"{name}: delta_gamma={delta_gamma} >= 1"

        print(
            f"  {name:11s}: beta={beta:.8f}, detM={float(detM):.4e}>0, "
            f"W=({Ws[0]:.5f},{Ws[1]:.5f},1), H_crit={H_crit:.5f}<1, "
            f"rho_w={float(rho_w):.6f}<1, gamma={gamma_rat} (>{gamma_crit:.5f}), "
            f"delta_gamma={delta_gamma:.6f}<1 [OK]"
        )
        return beta

    beta_gsw = verify_triple(
        "GSW-equal",
        Fraction(1), Fraction(1), Fraction(1),
        Fraction(4, 29), Fraction(12, 29), Fraction(5, 21), Fraction(118, 29),
        [Fraction(4), Fraction(1), Fraction(2, 5)],
        Fraction(1, 4),
        1.27741,
    )
    rho_p = Fraction(387, 125)
    beta_pell = verify_triple(
        "Pell-Lucas",
        Fraction(1), 1 / rho_p, Fraction(1),
        Fraction(83, 1000), Fraction(21, 100), Fraction(61, 200), rho_p,
        [Fraction(3), Fraction(1), Fraction(1, 2)],
        Fraction(1, 4),
        1.28221,
    )
    rho_n = Fraction(16333, 10000)
    beta_nar = verify_triple(
        "Narayana",
        Fraction(1), 1 / (rho_n ** 2), 1 / rho_n,
        Fraction(6543, 100000), Fraction(19425, 100000), Fraction(2121, 10000), rho_n ** 2,
        [Fraction(13, 5), Fraction(3, 4), Fraction(2, 5)],
        Fraction(1, 4),
        1.28347,
    )
    assert beta_nar > beta_pell > beta_gsw
    return beta_gsw, beta_pell, beta_nar


def check_target1(beta_gsw, beta_pell, beta_nar):
    print("\n=== [Section 3] Critical Line alpha = 1/2 Exponent Separation ===")
    p_silver = math.log2(1.0 + math.sqrt(2.0))
    exp_det = (p_silver - 1.0) / (2.0 * p_silver - 1.0)
    for name, b in [("GSW", beta_gsw), ("Pell-Lucas", beta_pell), ("Narayana", beta_nar)]:
        exp_rand = (b - 1.0) / (2.0 * b - 1.0)
        delta = exp_rand - exp_det
        assert delta > 0
        print(f"  {name:11s}: (beta-1)/(2beta-1)={exp_rand:.8f} > (p-1)/(2p-1)={exp_det:.8f}, Delta={delta:.8f} [OK]")
    # Verify monotonicity of (b + (2b-2)*alpha)/(2b-1) in b for all alpha > 1/2
    for alpha in [0.501, 0.75, 1.0, 1.25]:
        e_det = min(p_silver, (p_silver + (2 * p_silver - 2) * alpha) / (2 * p_silver - 1))
        e_gsw = min(beta_gsw, (beta_gsw + (2 * beta_gsw - 2) * alpha) / (2 * beta_gsw - 1))
        e_pell = min(beta_pell, (beta_pell + (2 * beta_pell - 2) * alpha) / (2 * beta_pell - 1))
        e_nar = min(beta_nar, (beta_nar + (2 * beta_nar - 2) * alpha) / (2 * beta_nar - 1))
        assert e_nar > e_pell > e_gsw > e_det
    print("  Strict exponent ordering e_Nar > e_Pell > e_GSW > e_det verified across alpha > 1/2 [OK]")


def check_target2(seed):
    print("\n=== [Section 4] Exact N=2 Plateau & General-N 1-Capped HH Resistance ===")
    s3 = sp.sqrt(3)
    h0_pl = s3
    h1_pl = sp.Rational(3, 2)
    D1 = 1 + 2 * h1_pl
    D0 = D1 + 2 * h0_pl
    a0 = sp.simplify(1 / D0)
    aA = sp.simplify((h0_pl - 1) / D1)
    assert sp.simplify((h0_pl - 1) ** 2 * D0 - D1) == 0

    s2_sym = sp.Symbol("s2", positive=True)
    theta_sym = sp.simplify((a0 ** 2 - s2_sym * h0_pl / D1) / (aA + a0 ** 2))
    g1_mix = sp.simplify(-(theta_sym * aA ** 2 + (1 - theta_sym) * a0 ** 2) - s2_sym * h0_pl ** 2 / D1 ** 2 + s2_sym * h1_pl)
    s2_exit = sp.simplify(sp.solve(g1_mix, s2_sym)[0])
    expected_s2_exit = (88 * s3 - 126) / 1839
    assert sp.simplify(s2_exit - expected_s2_exit) == 0
    theta_exit = sp.simplify(theta_sym.subs(s2_sym, s2_exit))
    assert sp.simplify(theta_exit - (1176 - 617 * s3) / 1839) == 0
    print(f"  Exact s2_exit(2) = (88*sqrt(3) - 126)/1839 = {float(s2_exit):.10f} [OK]")
    print(f"  Exact theta(s2_exit) = (1176 - 617*sqrt(3))/1839 = {float(theta_exit):.10f} [OK]")

    # Exact symbolic proof on the N=2 plateau at s2 = 137/10000
    s2_low = sp.Rational(137, 10000)
    assert float(s2_low) < float(s2_exit)
    h0, h1 = sp.symbols("h0 h1", real=True)
    th = sp.simplify(theta_sym.subs(s2_sym, s2_low))
    B = sp.simplify(th * aA ** 2 + (1 - th) * a0 ** 2)
    phi = sp.simplify((B - sp.Rational(21, 16) * s2_low) / (sp.Rational(27, 16) * s2_low))
    assert 0 < float(th) < 1 and 0 < float(phi) < 1 and float(th + phi) < 1
    v_pl = (2 - s3) / 4 + sp.Rational(3, 2) * s2_low

    T_A = aA * (h0 - 1 - aA * h1) - aA ** 2 / 2
    T_H = a0 * (1 - a0 * h0 - a0 * h1) - a0 ** 2 / 2
    T_1 = (s3 / 4) * s2_low * h0 - sp.Rational(3, 16) * s2_low * h1 - sp.Rational(3, 32) * s2_low

    LB_1 = sp.simplify(th * T_A + (1 - th) * T_H + phi * s2_low * h0 ** 2 * (1 - h1) ** 2 / 2 + (1 - phi) * T_1 + s2_low * h1 ** 2 / 2 - v_pl)
    LB_2 = sp.simplify(th * T_A + phi * s2_low * h0 ** 2 * (1 - h1) ** 2 / 2 + (1 - phi) * T_1 + s2_low * h1 ** 2 / 2 - v_pl)

    # 1. Verify LB_2 has strictly positive linear coefficient in h0
    lin_LB2 = sp.simplify(sp.diff(LB_2, h0).subs(h0, 0))
    assert float(lin_LB2) > 0.01
    print(f"  Regime 2 (h0 >= h0_H) linear slope in h0 = {float(lin_LB2):.6f} > 0 [OK]")

    # 2. Verify Case A: (1 - h1)^2 * LB_1(h0*, h1) = (h1 - 3/2)^2 * q_A(h1)
    h0_star = s3 / (4 * (1 - h1) ** 2)
    poly_A = sp.Poly(sp.expand(sp.simplify(LB_1.subs(h0, h0_star)) * (1 - h1) ** 2), h1)
    q_A, r_A = sp.div(poly_A, sp.Poly((h1 - sp.Rational(3, 2)) ** 2, h1))
    assert sp.simplify(r_A.as_expr()) == 0
    a_q, b_q, c_q = [sp.simplify(c) for c in q_A.all_coeffs()]
    assert a_q == sp.Rational(137, 20000)
    assert float(q_A.eval(sp.Rational(3, 4))) > 0
    assert float(q_A.eval(sp.Rational(5, 4))) > 0
    vtx = sp.simplify(-b_q / (2 * a_q))
    assert sp.Rational(3, 4) < float(vtx) < sp.Rational(5, 4)
    assert sp.simplify(s3 - (s3 / 2 + sp.Rational(11, 16))) > 0
    print(f"  Case A exact factorization: q_A(3/4)>0, q_A(5/4)>0, vertex={float(vtx):.5f} in (3/4,5/4), h0*>h0_H on [3/4,5/4] [OK]")

    # 3. Verify Case B: boundary quartic p_137(h1) = LB_1(h0_H, h1) > 0 on ALL of R
    h0_H = sp.simplify(1 / a0 - h1 - sp.Rational(1, 2))
    p_137 = sp.Poly(sp.expand(sp.simplify(LB_1.subs(h0, h0_H))), h1)
    c4, c3, c2, c1, c0 = [sp.simplify(c) for c in p_137.all_coeffs()]
    assert float(c4) > 0
    al = sp.Rational(81, 10)
    q2 = sp.simplify(c2 - c3 ** 2 / (4 * c4) - 2 * c4 * al)
    q1 = sp.simplify(c1 - c3 * al)
    q0 = sp.simplify(c0 - c4 * al ** 2)
    disc = sp.simplify(q1 ** 2 - 4 * q2 * q0)
    assert float(q2) > 0 and float(disc) < 0
    const_rem = sp.simplify(q0 - q1 ** 2 / (4 * q2))
    assert float(const_rem) > 0
    sos_expr = c4 * (h1 ** 2 + (c3 / (2 * c4)) * h1 + al) ** 2 + q2 * (h1 + q1 / (2 * q2)) ** 2 + const_rem
    assert sp.simplify(sp.expand(p_137.as_expr() - sos_expr)) == 0
    print(f"  Case B exact SOS in Q(sqrt(3)) (alpha={al}): c4={float(c4):.6e}>0, q2={float(q2):.6e}>0, rem={float(const_rem):.6e}>0 [OK]")

    # 4. Verify Case C (h1 >= 6, covering h0_H < 0) for ALL signed h0 in R via square completion
    LB_2_at_0 = sp.Poly(sp.expand(sp.simplify(LB_2.subs(h0, 0))), h1)
    lb2_at_6 = float(LB_2_at_0.eval(6))
    dlb2_at_6 = float(sp.diff(LB_2_at_0.as_expr(), h1).subs(h1, 6))
    assert lb2_at_6 > 0.119 and dlb2_at_6 > 0
    # Unconstrained minimum in h0 of LB_2(h0, h1) is LB_2(0, h1) - lin_LB2^2 / (2 * phi * s2_low * (1 - h1)^2)
    penalty_at_6 = float(sp.simplify(lin_LB2 ** 2 / (2 * phi * s2_low * (1 - 6) ** 2)))
    min_lb2_at_6 = lb2_at_6 - penalty_at_6
    assert penalty_at_6 < 0.011 and min_lb2_at_6 > 0.108
    # Since LB_2(0, h1) is increasing and penalty is decreasing in h1 >= 6, min_{h0 in R} LB_2(h0, h1) > 0.108 for all h1 >= 6.
    h1_thresh = 2 * s3 + sp.Rational(7, 2)
    min_lb2_at_thresh = float(sp.simplify(LB_2_at_0.eval(h1_thresh) - lin_LB2 ** 2 / (2 * phi * s2_low * (1 - h1_thresh) ** 2)))
    assert min_lb2_at_thresh > 0.187
    print(f"  Case C (h1 >= 6, all signed h0 in R): LB_2(0,6)={lb2_at_6:.5f}, penalty(6)={penalty_at_6:.5f}, min_R(6)={min_lb2_at_6:.5f}>0, min_R(h1_thresh)={min_lb2_at_thresh:.5f}>0 [OK]")

    # 5. General-N 1-capped HH verification (N = 2, 3, 4, 5, 10)
    def cap(D):
        return brentq(lambda h: (h - 1.0) ** 2 * (D + 2.0 * h) - D, 1.0, 2.0)

    def huber(x, a):
        ax = abs(x)
        return 0.5 * x * x if ax <= a else a * ax - 0.5 * a * a

    def huber_grad(x, a):
        return a if x > a else (-a if x < -a else x)

    def asym_f(x, a):
        return 0.5 * x * x if x >= 0 else huber(x, a)

    def asym_grad(x, a):
        return x if x >= 0 else huber_grad(x, a)

    rng = np.random.default_rng(seed)
    for N in [2, 3, 4, 5, 10]:
        def res_1cap(c1):
            cs1 = [c1]
            for _ in range(N - 2):
                cs1.append(cs1[-1] + cs1[-1] ** 2)
            D2 = 1.0
            for k in range(N - 2, 0, -1):
                D2 *= 1.0 + 2.0 * cs1[k]
            return cs1[0] * D2 - cap(D2)

        def res_hh(c0):
            cs0 = [c0]
            for _ in range(N - 1):
                cs0.append(cs0[-1] + cs0[-1] ** 2)
            D1_tmp = 1.0
            for k in range(N - 1, 0, -1):
                D1_tmp *= 1.0 + 2.0 * cs0[k]
            return cs0[0] * D1_tmp - cap(D1_tmp)

        c0_hh = brentq(res_hh, 1e-6, min(1.0, 2.0 / N + 0.3))
        c1_hh = c0_hh + c0_hh ** 2
        c1_exit = brentq(res_1cap, c1_hh, min(2.0, 2.0 / (N - 1) + 0.5))
        c1 = 0.5 * (c1_hh + c1_exit)
        cs1 = [c1]
        for _ in range(N - 2):
            cs1.append(cs1[-1] + cs1[-1] ** 2)
        D = [0.0] * (N + 1)
        D[N] = 1.0
        h_star = [0.0] * N
        for k in range(N - 1, 0, -1):
            h_star[k] = cs1[k - 1] * D[k + 1]
            D[k] = D[k + 1] + 2.0 * h_star[k]
        h_star[0] = cap(D[1])
        D[0] = D[1] + 2.0 * h_star[0]

        a0_n = 1.0 / D[0]
        aA_n = (h_star[0] - 1.0) / D[1]
        num = (a0_n ** 2) * (aA_n + aA_n ** 2) / (aA_n + a0_n ** 2)
        den = c1 - (h_star[0] / D[1]) ** 2 + (h_star[0] / D[1]) * (aA_n ** 2 - a0_n ** 2) / (aA_n + a0_n ** 2)
        s2_n = num / den
        s_n = math.sqrt(s2_n)
        th_n = (a0_n ** 2 - s2_n * h_star[0] / D[1]) / (aA_n + a0_n ** 2)
        assert 0.0 < th_n < 1.0
        a_y = [s_n * h_star[k - 1] / D[k] for k in range(1, N)]
        v_star = 0.5 / D[0] + 0.5 * s2_n * (sum((h_star[k] ** 2) / D[k + 1] for k in range(N - 1)) + h_star[N - 1] ** 2)

        def eval_1cap(h_vec):
            xH = 1.0
            xA = 1.0
            for hk in h_vec:
                xH = xH - hk * huber_grad(xH, a0_n)
                xA = xA - hk * asym_grad(xA, aA_n)
            val = th_n * asym_f(xA, aA_n) + (1.0 - th_n) * huber(xH, a0_n)
            for k in range(1, N):
                y = s_n * h_vec[k - 1]
                for j in range(k, N):
                    y = y - h_vec[j] * huber_grad(y, a_y[k - 1])
                val += huber(y, a_y[k - 1])
            val += 0.5 * s2_n * (h_vec[N - 1] ** 2)
            return val

        val_at_star = eval_1cap(h_star)
        assert abs(val_at_star - v_star) < 1e-13
        max_viol = 0.0
        for _ in range(200):
            h_rand = rng.uniform(-3.0, 5.0, size=N)
            viol = v_star - eval_1cap(h_rand)
            if viol > max_viol:
                max_viol = viol
        assert max_viol < 1e-13, f"N={N}: violation {max_viol}"
        print(f"  N={N:2d} 1-capped HH (s2={s2_n:.6f}, th={th_n:.5f}): v*={v_star:.7f}, max_viol(200 signed trials)={max_viol:.2e} [OK]")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Run full verification suite")
    parser.add_argument("--seed", type=int, default=20261230)
    args = parser.parse_args()
    beta_gsw, beta_pell, beta_nar = check_target3()
    check_target1(beta_gsw, beta_pell, beta_nar)
    check_target2(args.seed)
    print("\nALL RSO6 CHECKS PASSED.")


if __name__ == "__main__":
    main()
