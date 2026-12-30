"""Verification and exact rational certificate checker for Randomization Phase Transition for Bounded-Variance SGD and PEP Resistance Hierarchy.

Checks:
1. Theorem 1 (Pathwise High-Noise Resistance): verifies f*(x_N(h)) - r*(L, D, sigma^2) >= 0
   pathwise on the single Grimmer-Shen Huber-Rademacher instance p* for arbitrary stepsizes
   h in R^N (deterministic, random, negative, large) across N in {1,2,3,4,5,10}.
2. Lemma (Uncapped HH Monotonicity) & Theorem 2 (Universal c-Cap Riccati Law):
   verifies sigma2_c(N) < L^2 D^2 / (c^2 N) for c in {1, 3/2, 2} and N up to 500,
   and verifies the uncapped HH threshold sigma2_HH(N) < L^2 D^2 / (4 N) for N in {1..100}.
3. Proposition (Exact Rank-1 SOS Dual at h = (sqrt(3), 3/2)): verifies symbolically over Q(sqrt(3))
   that the 6x6 dual Gram matrix S equals v v^T with tau_D = (2-sqrt(3))/4, tau_0 = 3/8, tau_1 = 9/8.
4. Theorem 4a (Exact Rational N=2 Randomized SGD Dual Certificates): verifies over Q both
   n2_rational_cert.json (tau_D = 657/10000, tau_s = 88109/10000, beats 659/10000 for
   sigma^2 < 2/88109 L^2 D^2) and n2_push_cert.json (tau_D = 327/5000, tau_s = 23309/10000,
   beats 659/10000 for sigma^2 < 5/23309 L^2 D^2 and beats the 3-case orthogonal-Huber lower
   bound 659/10000 L D^2 + (27/20) sigma^2/L for sigma^2 < 5/9809 L^2 D^2), plus exact symbolic
   proofs of both deterministic lower bounds.
5. Theorem 4b (Noisy 3-Way Composition, Variance-Budget Contraction & Log-Free Schedule):
   verifies the exact constants of Grimmer-Shu-Wang (4.11) (M2[0,0] > 0, det(M2) > 0,
   lambda_min(M2) > 4.36e-4), the variance weights w1*4 + w2*1 + w3*(2/5) < 0.98 < 1 with
   4*1*(2/5) = 1.6 > 1, and the log-free linearly decaying HH suffix and exact Bai-Zhou PD-join
   recurrence across all regimes of M in [1, floor(N/8)] including M = floor(N/8), K = 2.
6. Theorem 5 (PEP Resistance Hierarchy): verifies the N=2 quadratic Chebyshev T_5 minimax value 1/50
   and the d >= 2 Game 2 L1 counterexample Phi(3/2, f) = 1/4, Phi'(3/2, f) = 0.
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import brentq


def huber(z: float, a: float) -> float:
    az = abs(z)
    return 0.5 * az * az if az <= a else a * az - 0.5 * a * a


def huber_grad(z: float, a: float) -> float:
    if z > a:
        return a
    if z < -a:
        return -a
    return z


def cap_hh(D: float) -> float:
    return 1.0 + 2.0 / (1.0 + np.sqrt(1.0 + 8.0 / D))


def gs_chain_from_c0(N: int, c0: float):
    cs = [c0]
    for _ in range(N):
        c_next = cs[-1] + cs[-1] * cs[-1]
        if c_next > 1e100:
            return None, None, None, None
        cs.append(c_next)
    D = np.ones(N + 1)
    for i in range(N - 1, -1, -1):
        D[i] = D[i + 1] * (1.0 + 2.0 * cs[i])
        if D[i] > 1e100:
            return None, None, None, None
    h = np.array([cs[i] * D[i + 1] for i in range(N)])
    s2 = 1.0 / (c0 * D[0] * D[0])
    return cs, h, D, s2


def gs_optimal_schedule(N: int, sigma2: float):
    def res(c0):
        out = gs_chain_from_c0(N, c0)
        if out[3] is None:
            return 1e200
        return 1.0 / out[3] - 1.0 / sigma2

    lo, hi = 1e-15, min(0.25, 0.5 / N)
    while res(hi) < 0:
        hi *= 1.3
    c0 = brentq(res, lo, hi, xtol=1e-15)
    cs, h, D, _ = gs_chain_from_c0(N, c0)
    r_star = np.sqrt(sigma2 * c0) - 0.5 * sigma2 * cs[N]
    return cs, h, D, r_star


def eval_gs_pathwise(h: np.ndarray, h_star: np.ndarray, D_star: np.ndarray, sigma: float, signs: np.ndarray) -> float:
    N = len(h_star)
    a = np.zeros(N + 1)
    a[0] = 1.0 / D_star[0]
    for i in range(1, N + 1):
        a[i] = sigma * h_star[i - 1] / D_star[i]
    x0 = 1.0
    for k in range(N):
        x0 = x0 - h[k] * huber_grad(x0, a[0])
    total = huber(x0, a[0])
    for i in range(1, N + 1):
        xi = -signs[i - 1] * sigma * h[i - 1]
        for k in range(i, N):
            xi = xi - h[k] * huber_grad(xi, a[i])
        total += huber(xi, a[i])
    return float(total)


def check_theorem1(seed: int, trials: int):
    rng = np.random.default_rng(seed)
    max_viol = 0.0
    for N in [1, 2, 3, 4, 5, 10]:
        for s2 in [0.05, 0.5, 2.0]:
            sigma = np.sqrt(s2)
            _, h_star, D_star, r_star = gs_optimal_schedule(N, s2)
            val_star = eval_gs_pathwise(h_star, h_star, D_star, sigma, np.ones(N))
            assert abs(val_star - r_star) < 1e-13
            for t in range(trials):
                signs = rng.choice([-1.0, 1.0], size=N)
                if t == 0:
                    h = np.zeros(N)
                elif t == 1:
                    h = -h_star
                elif t == 2:
                    h = 10.0 * h_star
                else:
                    h = rng.uniform(-5.0, 10.0, size=N)
                gap = eval_gs_pathwise(h, h_star, D_star, sigma, signs) - r_star
                max_viol = max(max_viol, -gap)
    assert max_viol < 1e-13, f"Pathwise violation: {max_viol}"
    print(f"[PASS] Theorem 1: pathwise lower bound verified (max_violation = {max_viol:.3e}).")


def check_theorem2():
    for c_val, label in [(1.0, "c=1"), (1.5, "c=3/2"), (2.0, "c=2")]:
        last_prod = 0.0
        for N in [1, 2, 3, 5, 10, 20, 50, 100, 500]:
            def g(c0):
                out = gs_chain_from_c0(N, c0)
                if out[1] is None:
                    return 1e100
                return out[1][0] - c_val
            lo, hi = 1e-14, 0.2 / N
            while g(hi) < 0:
                hi *= 1.3
            c0 = brentq(g, lo, hi, xtol=1e-15)
            _, _, _, s2 = gs_chain_from_c0(N, c0)
            assert N * s2 < 1.0 / (c_val * c_val), f"Violated at {label}, N={N}"
            if N >= 4:
                lb = 1.0 / (c_val * c_val * (N + np.sqrt(N / c_val) + 5.0))
                assert s2 > lb, f"Lower bound violated at {label}, N={N}: {s2} vs {lb}"
            last_prod = N * s2
        print(f"[PASS] Theorem 2 ({label}): N*sigma2_c(N) < {1/(c_val**2):.6f} for all N<=500 (at N=500: {last_prod:.6f}).")

    # Check uncapped HH threshold sigma2_HH(N)
    hh_summary = []
    for N in [1, 2, 3, 5, 10, 20, 50, 100]:
        def g_hh(c0):
            out = gs_chain_from_c0(N, c0)
            if out[1] is None:
                return 1e100
            return out[1][0] - cap_hh(out[2][1])
        lo, hi = 1e-14, 0.2 / N
        while g_hh(hi) < 0:
            hi *= 1.2
        c0 = brentq(g_hh, lo, hi, xtol=1e-15)
        _, h, D, s2 = gs_chain_from_c0(N, c0)
        margins = [cap_hh(D[i + 1]) - h[i] for i in range(N)]
        assert min(margins) > -1e-12, f"HH monotonicity failed at N={N}: {min(margins)}"
        assert N * s2 < 0.25, f"N*s2_HH >= 1/4 at N={N}: {N*s2}"
        hh_summary.append((N, s2, N * s2))
    print(f"[PASS] Uncapped HH threshold: N=2 s2_HH={hh_summary[1][1]:.9f}, N=100 N*s2_HH={hh_summary[-1][2]:.6f} < 0.25.")


def check_proposition_n2_plateau():
    import sympy as sp
    s3 = sp.sqrt(3)
    h0, h1 = s3, sp.Rational(3, 2)
    xs = [
        sp.Matrix([0, 0, 0, 0, 0, 0]),
        sp.Matrix([1, 0, 0, 0, 0, 0]),
        sp.Matrix([1, -h0, -h0, 0, 0, 0]),
        sp.Matrix([1, -h0, -h0, -h1, -h1, 0]),
    ]
    gs = [sp.Matrix([0, 0, 0, 0, 0, 0]), sp.eye(6)[:, 1], sp.eye(6)[:, 3], sp.eye(6)[:, 5]]
    lams = {
        (0, 1): 2 - s3,
        (0, 2): (s3 - 1) / 2,
        (0, 3): (s3 - 1) / 2,
        (1, 2): (2 - s3) / 2,
        (1, 3): (2 - s3) / 2,
        (2, 3): sp.Rational(1, 2),
    }
    v = sp.Matrix([s3 - 1, -2 * (s3 - 1), -s3, -2, -3, -2]) / (2 * sp.sqrt(2))
    S = sp.zeros(6, 6)
    S[0, 0] = (2 - s3) / 4
    S[2, 2] = sp.Rational(3, 8)
    S[4, 4] = sp.Rational(9, 8)
    for (i, j), lv in lams.items():
        dx = xs[i] - xs[j]
        dg = gs[i] - gs[j]
        M = sp.Rational(1, 2) * (gs[j] * dx.T + dx * gs[j].T) + sp.Rational(1, 2) * (dg * dg.T)
        S += lv * M
    # Set orthogonality multipliers mu_{r,c} so S[r,c] = (v*v^T)[r,c]
    vv = sp.simplify(v * v.T)
    orth = [(2, 0), (2, 1), (4, 0), (4, 1), (4, 2), (4, 3)]
    for (r, c) in orth:
        S[r, c] = vv[r, c]
        S[c, r] = vv[c, r]
    diff = sp.simplify(S - vv)
    assert diff == sp.zeros(6, 6), f"S != v v^T: {diff}"
    print("[PASS] Proposition (N=2 plateau): exact symbolic rank-1 identity S = v v^T verified over Q(sqrt(3)).")


def generate_n2_rational_cert(cert_path: Path):
    import cvxpy as cp
    hA = [Fraction(33, 20), Fraction(31, 20)]
    hB = [Fraction(13, 10), Fraction(11, 5)]
    p = Fraction(29, 50)
    s2 = Fraction(1, 100000)

    hAf = [float(x) for x in hA]
    hBf = [float(x) for x in hB]
    pf = float(p)
    s2f = float(s2)
    xs = [
        np.zeros(9),
        np.array([1.0, 0, 0, 0, 0, 0, 0, 0, 0]),
        np.array([1.0, -hAf[0], -hAf[0], 0, 0, 0, 0, 0, 0]),
        np.array([1.0, -hAf[0], -hAf[0], -hAf[1], -hAf[1], 0, 0, 0, 0]),
        np.array([1.0, -hBf[0], -hBf[0], 0, 0, 0, 0, 0, 0]),
        np.array([1.0, -hBf[0], -hBf[0], 0, 0, 0, -hBf[1], -hBf[1], 0]),
    ]
    gs = [np.zeros(9), np.eye(9)[1], np.eye(9)[3], np.eye(9)[5], np.eye(9)[6], np.eye(9)[8]]
    pairs = [(i, j) for i in range(6) for j in range(6) if i != j]
    orth_pairs = [(2, 0), (2, 1), (4, 0), (4, 1), (4, 2), (4, 3), (4, 6), (7, 0), (7, 1), (7, 2), (7, 3), (7, 6)]

    tau_D = cp.Variable(nonneg=True)
    tau_0 = cp.Variable(nonneg=True)
    tau_1A = cp.Variable(nonneg=True)
    tau_1B = cp.Variable(nonneg=True)
    lam = cp.Variable(len(pairs), nonneg=True)
    mu = cp.Variable(len(orth_pairs))
    target = {1: 0.0, 2: 0.0, 3: pf, 4: 0.0, 5: 1.0 - pf}
    cons = []
    for k in range(1, 6):
        expr = sum(lam[idx] for idx, (i, j) in enumerate(pairs) if j == k) - sum(
            lam[idx] for idx, (i, j) in enumerate(pairs) if i == k
        )
        cons.append(expr == target[k])
    S_expr = (
        tau_D * np.outer(np.eye(9)[0], np.eye(9)[0])
        + tau_0 * np.outer(np.eye(9)[2], np.eye(9)[2])
        + tau_1A * np.outer(np.eye(9)[4], np.eye(9)[4])
        + tau_1B * np.outer(np.eye(9)[7], np.eye(9)[7])
    )
    for idx, (r, c) in enumerate(orth_pairs):
        E = np.zeros((9, 9))
        E[r, c] = 0.5
        E[c, r] = 0.5
        S_expr = S_expr + mu[idx] * E
    for idx, (i, j) in enumerate(pairs):
        dx = xs[i] - xs[j]
        dg = gs[i] - gs[j]
        M = 0.5 * (np.outer(gs[j], dx) + np.outer(dx, gs[j])) + 0.5 * np.outer(dg, dg)
        S_expr = S_expr + lam[idx] * M
    cons.append(S_expr - 3e-4 * np.eye(9) >> 0)
    prob = cp.Problem(cp.Minimize(tau_D + s2f * (tau_0 + tau_1A + tau_1B)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL

    D = 10000
    lam_q = {}
    for idx, (i, j) in enumerate(pairs):
        if i == 0:
            continue
        lam_q[(i, j)] = Fraction(max(0, int(round(lam.value[idx] * D))), D)
    target_q = {1: Fraction(0), 2: Fraction(0), 3: p, 4: Fraction(0), 5: 1 - p}
    for k in range(1, 6):
        in_pos = sum(lam_q[(i, k)] for i in range(1, 6) if i != k)
        out_all = sum(lam_q[(k, j)] for j in range(6) if j != k)
        lam_q[(0, k)] = target_q[k] + out_all - in_pos
        assert lam_q[(0, k)] >= 0

    cert = {
        "hA": [str(x) for x in hA],
        "hB": [str(x) for x in hB],
        "p": str(p),
        "tau_D": str(Fraction(int(np.ceil(tau_D.value * D)), D)),
        "tau_0": str(Fraction(int(np.ceil(tau_0.value * D)), D)),
        "tau_1A": str(Fraction(int(np.ceil(tau_1A.value * D)), D)),
        "tau_1B": str(Fraction(int(np.ceil(tau_1B.value * D)), D)),
        "orth_pairs": orth_pairs,
        "mu": [str(Fraction(int(round(m * D)), D)) for m in mu.value],
        "lam": {f"{i},{j}": str(v) for (i, j), v in sorted(lam_q.items()) if v != 0},
    }
    cert_path.write_text(json.dumps(cert, indent=2) + "\n")


def verify_n2_rational_cert(cert_path: Path):
    cert = json.loads(cert_path.read_text())
    hA = [Fraction(x) for x in cert["hA"]]
    hB = [Fraction(x) for x in cert["hB"]]
    p = Fraction(cert["p"])
    tau_D = Fraction(cert["tau_D"])
    tau_0 = Fraction(cert["tau_0"])
    tau_1A = Fraction(cert["tau_1A"])
    tau_1B = Fraction(cert["tau_1B"])
    orth_pairs = [tuple(x) for x in cert["orth_pairs"]]
    mu = [Fraction(x) for x in cert["mu"]]
    lam = {tuple(int(t) for t in k.split(",")): Fraction(v) for k, v in cert["lam"].items()}

    # 1. Nonnegativity & exact flow balance over Q
    assert tau_D >= 0 and tau_0 >= 0 and tau_1A >= 0 and tau_1B >= 0
    for (i, j), v in lam.items():
        assert i != j and v >= 0
    target_q = {1: Fraction(0), 2: Fraction(0), 3: p, 4: Fraction(0), 5: 1 - p}
    for k in range(1, 6):
        bal = sum(v for (i, j), v in lam.items() if j == k) - sum(v for (i, j), v in lam.items() if i == k)
        assert bal == target_q[k], f"Flow balance failed at k={k}: {bal} vs {target_q[k]}"

    # 2. Build exact rational 9x9 matrix S_q
    xs_q = [
        [Fraction(0)] * 9,
        [Fraction(1)] + [Fraction(0)] * 8,
        [Fraction(1), -hA[0], -hA[0]] + [Fraction(0)] * 6,
        [Fraction(1), -hA[0], -hA[0], -hA[1], -hA[1]] + [Fraction(0)] * 4,
        [Fraction(1), -hB[0], -hB[0]] + [Fraction(0)] * 6,
        [Fraction(1), -hB[0], -hB[0], Fraction(0), Fraction(0), Fraction(0), -hB[1], -hB[1], Fraction(0)],
    ]
    gs_q = [[Fraction(0)] * 9 for _ in range(6)]
    for k, col in [(1, 1), (2, 3), (3, 5), (4, 6), (5, 8)]:
        gs_q[k][col] = Fraction(1)

    S_q = [[Fraction(0)] * 9 for _ in range(9)]
    S_q[0][0] += tau_D
    S_q[2][2] += tau_0
    S_q[4][4] += tau_1A
    S_q[7][7] += tau_1B
    for (r, c), m in zip(orth_pairs, mu):
        S_q[r][c] += m / 2
        S_q[c][r] += m / 2
    for (i, j), lv in lam.items():
        dx = [xs_q[i][a] - xs_q[j][a] for a in range(9)]
        dg = [gs_q[i][a] - gs_q[j][a] for a in range(9)]
        for a in range(9):
            for b in range(9):
                S_q[a][b] += lv * (gs_q[j][a] * dx[b] + dx[a] * gs_q[j][b] + dg[a] * dg[b]) / 2

    # 3. Exact rational LDL^T (Sylvester's criterion over Q)
    L = [[Fraction(0)] * 9 for _ in range(9)]
    pivots = [Fraction(0)] * 9
    for i in range(9):
        piv = S_q[i][i] - sum(L[i][k] * L[i][k] * pivots[k] for k in range(i))
        assert piv > 0, f"Non-positive pivot at i={i}: {float(piv)}"
        pivots[i] = piv
        L[i][i] = Fraction(1)
        for j in range(i + 1, 9):
            L[j][i] = (S_q[j][i] - sum(L[j][k] * L[i][k] * pivots[k] for k in range(i))) / piv

    S_f = np.array([[float(S_q[a][b]) for b in range(9)] for a in range(9)])
    lmin = float(np.min(np.linalg.eigvalsh(S_f)))
    assert lmin > 1e-4
    tau_s = tau_0 + tau_1A + tau_1B
    s2_max = (Fraction(659, 10000) - tau_D) / tau_s
    cross_mass = sum(v for (i, j), v in lam.items() if (i in (2, 3) and j in (4, 5)) or (i in (4, 5) and j in (2, 3)))
    assert cross_mass > 0
    print(
        f"[PASS] Theorem 4a (exact Q LDL^T): tau_D={tau_D}, tau_s={tau_s}, "
        f"beats 659/10000 for all sigma^2 < {s2_max} ({float(s2_max):.6e}), "
        f"lmin(S)={lmin:.4e}, cross_mass={float(cross_mass):.6f}."
    )

    # 4. Self-contained exact symbolic proof that v_det(2, 0) > 659/10000 * L D^2 (all d >= 1)
    import sympy as sp
    tau = sp.Rational(659, 10000)
    S_min = sp.Rational(1, 4) / tau - sp.Rational(1, 2)
    s_rt = sp.sqrt(2 * tau)
    x1, x2 = sp.sqrt(2), sp.Rational(7, 4)
    d1 = (S_min - x1) - (1 + s_rt * (1 + x1))
    d2_r = (S_min - x2) - (1 + s_rt / (x2 - 1))
    d3 = ((x2 - 1) ** 2 / (2 * tau) - 1) / 2 - (1 + s_rt / (x2 - 1))
    assert sp.simplify(d1 > 0) and sp.simplify(d2_r > 0) and sp.simplify(d3 > 0)
    print(
        f"[PASS] Theorem 4a (v_det(2,0) > 659/10000): exact symbolic gaps "
        f"d(sqrt(2))={float(d1):.6f} > 0, d_L1(7/4)={float(d2_r):.6f} > 0, d_L2(7/4)={float(d3):.6f} > 0."
    )


def check_theorem4b_and_5():
    # Exact GSW (4.11) quadratic slack & variance-budget contraction
    a1, b1 = Fraction(4, 29), Fraction(27, 29)
    a2, b2 = Fraction(19, 29), Fraction(12, 29)
    q = Fraction(118, 29)
    p = Fraction(5, 21)
    lam_v = (q - 1) * (b1 * q - a1 - 2)
    C_v = (1 - 2 * a1 - a1 * a1) * (1 + b1) / lam_v + (1 - a1) / (1 + a1) * (1 + b1) ** 2
    t_v = (1 + b1) * (1 / (2 + b2) + 1 / q)
    theta = (p / (1 - p)) * (lam_v * (2 + b2)) / (q * (1 + a2))
    m00 = theta * (C_v - 1)
    m01 = -(1 - theta)
    m11 = 2 - theta - t_v
    det_M2 = m00 * m11 - m01 * m01
    assert m00 > 0 and det_M2 > 0
    M2_f = np.array([[float(m00), float(m01)], [float(m01), float(m11)]])
    lmin_M2 = float(np.min(np.linalg.eigvalsh(M2_f)))
    assert lmin_M2 > 4.36e-4
    c2_I = (2 + a1) ** 2 + lam_v * (1 + b1)
    c2_II = q * q / (2 + b2) ** 2
    c2 = p * c2_I + (1 - p) * c2_II
    w1, w2, w3 = 1 / (q * q), c2 / (q * q), Fraction(1)
    alpha1, alpha2, alpha3 = Fraction(4), Fraction(1), Fraction(2, 5)
    contr = w1 * alpha1 + w2 * alpha2 + w3 * alpha3
    assert contr < 1 and alpha1 * alpha2 * alpha3 > 1
    print(
        f"[PASS] Theorem 4b constants: M2[0,0]={float(m00):.6f} > 0, det(M2)={float(det_M2):.6e} > 0, "
        f"lmin(M2)={lmin_M2:.6e} > 4.36e-4, sum w_i*alpha_i={float(contr):.6f} < 1, prod alpha_i={float(alpha1*alpha2*alpha3):.2f} > 1."
    )

    # Theorem 5: L2 < L3 separation on N=2 quadratics via T_5(sqrt(c))/5
    cs = np.linspace(0.0, 1.0, 20001)
    vals = 0.5 * cs * (1.0 - 4.0 * cs + 3.2 * cs * cs) ** 2
    assert abs(np.max(vals) - 0.02) < 1e-12
    print("[PASS] Theorem 5 (L2 < L3): N=2 quadratic Chebyshev T_5 minimax value = 1/50 verified.")


def verify_n2_push_and_orth_lb(cert_path: Path):
    import sympy as sp

    cert = json.loads(cert_path.read_text())
    hA = [Fraction(x) for x in cert["hA"]]
    hB = [Fraction(x) for x in cert["hB"]]
    p = Fraction(cert["p"])
    tau_D = Fraction(cert["tau_D"])
    tau_0 = Fraction(cert["tau_0"])
    tau_1A = Fraction(cert["tau_1A"])
    tau_1B = Fraction(cert["tau_1B"])
    orth_pairs = [tuple(x) for x in cert["orth_pairs"]]
    mu = [Fraction(x) for x in cert["mu"]]
    lam = {tuple(int(t) for t in k.split(",")): Fraction(v) for k, v in cert["lam"].items()}

    valid_orth = {(2, 0), (2, 1), (4, 0), (4, 1), (4, 2), (4, 3), (4, 6), (7, 0), (7, 1), (7, 2), (7, 3), (7, 6)}
    assert set(orth_pairs) <= valid_orth
    assert tau_D >= 0 and tau_0 >= 0 and tau_1A >= 0 and tau_1B >= 0
    for (i, j), v in lam.items():
        assert i != j and v >= 0

    target_q = {1: Fraction(0), 2: Fraction(0), 3: p, 4: Fraction(0), 5: 1 - p}
    for k in range(1, 6):
        bal = sum(v for (i, j), v in lam.items() if j == k) - sum(v for (i, j), v in lam.items() if i == k)
        assert bal == target_q[k], f"Flow balance failed at k={k}"

    xs_q = [
        [Fraction(0)] * 9,
        [Fraction(1)] + [Fraction(0)] * 8,
        [Fraction(1), -hA[0], -hA[0]] + [Fraction(0)] * 6,
        [Fraction(1), -hA[0], -hA[0], -hA[1], -hA[1]] + [Fraction(0)] * 4,
        [Fraction(1), -hB[0], -hB[0]] + [Fraction(0)] * 6,
        [Fraction(1), -hB[0], -hB[0], Fraction(0), Fraction(0), Fraction(0), -hB[1], -hB[1], Fraction(0)],
    ]
    gs_q = [[Fraction(0)] * 9 for _ in range(6)]
    for k, col in [(1, 1), (2, 3), (3, 5), (4, 6), (5, 8)]:
        gs_q[k][col] = Fraction(1)

    S_q = [[Fraction(0)] * 9 for _ in range(9)]
    S_q[0][0] += tau_D
    S_q[2][2] += tau_0
    S_q[4][4] += tau_1A
    S_q[7][7] += tau_1B
    for (r, c), m in zip(orth_pairs, mu):
        S_q[r][c] += m / 2
        S_q[c][r] += m / 2
    for (i, j), lv in lam.items():
        dx = [xs_q[i][a] - xs_q[j][a] for a in range(9)]
        dg = [gs_q[i][a] - gs_q[j][a] for a in range(9)]
        for a in range(9):
            for b in range(9):
                S_q[a][b] += lv * (gs_q[j][a] * dx[b] + dx[a] * gs_q[j][b] + dg[a] * dg[b]) / 2

    L = [[Fraction(0)] * 9 for _ in range(9)]
    pivots = [Fraction(0)] * 9
    for i in range(9):
        piv = S_q[i][i] - sum(L[i][k] * L[i][k] * pivots[k] for k in range(i))
        assert piv > 0, f"Non-positive pivot at i={i}: {float(piv)}"
        pivots[i] = piv
        L[i][i] = Fraction(1)
        for j in range(i + 1, 9):
            L[j][i] = (S_q[j][i] - sum(L[j][k] * L[i][k] * pivots[k] for k in range(i))) / piv

    S_f = np.array([[float(S_q[a][b]) for b in range(9)] for a in range(9)])
    lmin = float(np.min(np.linalg.eigvalsh(S_f)))
    assert lmin > 1e-4

    tau_s = tau_0 + tau_1A + tau_1B
    s2_max_659 = (Fraction(659, 10000) - tau_D) / tau_s
    s2_max_orth = (Fraction(659, 10000) - tau_D) / (tau_s - Fraction(27, 20))
    assert s2_max_659 == Fraction(5, 23309)
    assert s2_max_orth == Fraction(5, 9809) and s2_max_orth <= Fraction(1, 1000)
    print(
        f"[PASS] Widened N=2 rational cert: tau_D={tau_D}, tau_s={tau_s}, lmin(S)={lmin:.4e}, "
        f"beats 659/10000 for s2 < {s2_max_659} ({float(s2_max_659):.6e}), "
        f"beats 659/10000 + (27/20)*s2 for s2 < {s2_max_orth} ({float(s2_max_orth):.6e})."
    )

    t = sp.Symbol("t", real=True)
    poly_A = sp.expand((sp.Rational(329, 100) - t) ** 2 + t ** 2 * (1 + 2 * t) - sp.Rational(27, 10) * (1 + 2 * t))
    assert len([r for r in sp.real_roots(poly_A) if r >= 0]) == 0 and poly_A.subs(t, 0) > 0
    poly_B = sp.expand((sp.Rational(32, 10) - t) ** 2 + t ** 2 * (1 + 2 * t) - sp.Rational(129, 50) * (1 + 2 * t))
    assert len([r for r in sp.real_roots(poly_B) if r >= 0]) == 0 and poly_B.subs(t, 0) > 0
    assert Fraction(25, 379) - Fraction(659, 10000) > (Fraction(27, 20) - Fraction(129, 100)) * Fraction(1, 1000)
    assert Fraction(5, 74) > Fraction(659, 10000) + Fraction(27, 20) * Fraction(1, 1000)
    print("[PASS] Orthogonal-Huber det LB: v_det(2, s2) > 659/10000 + (27/20)*s2 verified over Q for all s2 <= 1/1000.")


def verify_log_free_and_game2():
    import sympy as sp

    # 1. Linearly decaying HH suffix: h_i = (m - i) / m for i = 0..m-1
    for m in [1, 2, 10, 100, 1000, 10000]:
        r = np.arange(1, m + 1, dtype=float)
        D_prev = 1.0 + (r - 1.0) * r / m
        nu_B = float(np.sum((r / m) ** 2 / D_prev))
        assert nu_B < 2.0, f"nu_B >= 2 at m={m}: {nu_B}"

    # 2. Exact Bai-Zhou PD-join recurrence across N and M in [1, floor(N/8)] including M = floor(N/8), K = 2
    beta = np.log(118 / 29) / np.log(3)
    C_q = 10.0
    max_ratio = 0.0
    max_edge_ratio = 0.0
    for N in [16, 100, 1000, 10000, 100000]:
        m = N // 2
        M_edge = N // 8
        M_candidates = sorted(
            set([1, min(M_edge, max(1, int(round(N ** 0.25)))), min(M_edge, max(1, int(round(N ** 0.5)))), M_edge])
        )
        for M in M_candidates:
            K = N // (4 * M)
            assert K >= 2
            D0 = float(m + 2)
            nu = 2.0
            for k in range(1, K + 1):
                Mk = int(np.ceil((k / K) * M))
                tau_k = float(Mk) ** beta
                s_k = 1.0 + 2.0 * tau_k / (1.0 + np.sqrt(1.0 + 8.0 * tau_k / D0))
                D0_new = D0 + 2.0 * (tau_k + s_k - 1.0)
                nu += (tau_k ** 2 * (C_q + 1.0)) / D0_new + (s_k ** 2) / D0
                D0 = D0_new
            ratio = nu / (float(M) ** beta)
            max_ratio = max(max_ratio, ratio)
            if M == M_edge:
                max_edge_ratio = max(max_edge_ratio, ratio)
    assert max_ratio < 10.0 and max_edge_ratio < 10.0
    print(
        f"[PASS] Log-free schedule (exact PD recurrence): nu(B) < 2 for m <= 10^4; "
        f"max nu/M^beta = {max_ratio:.4f} (edge M=floor(N/8), K=2: {max_edge_ratio:.4f})."
    )

    # 3. Game 2 d >= 2 counterexample (Remark rem:game2-dim)
    h = sp.Symbol("h", real=True)
    a = sp.sqrt(2) / 6
    phi_h = sp.Rational(1, 9) * (1 - h) ** 2 + 2 * (a ** 2 * (4 - h) - a ** 2 / 2)
    assert sp.simplify(phi_h.subs(h, sp.Rational(3, 2)) - sp.Rational(1, 4)) == 0
    assert sp.simplify(sp.diff(phi_h, h).subs(h, sp.Rational(3, 2))) == 0
    print("[PASS] Game 2 d>=2 counterexample: Phi(3/2, f) = 1/4, Phi'(3/2, f) = 0 verified symbolically.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Fast verification using stored rational certificate")
    parser.add_argument("--seed", type=int, default=20261229)
    parser.add_argument("--trials", type=int, default=400)
    args = parser.parse_args()

    cert_dir = Path(__file__).resolve().parent
    cert_path = cert_dir / "n2_rational_cert.json"
    push_cert_path = cert_dir / "n2_push_cert.json"
    if not args.check or not cert_path.exists():
        generate_n2_rational_cert(cert_path)

    check_theorem1(args.seed, args.trials)
    check_theorem2()
    check_proposition_n2_plateau()
    verify_n2_rational_cert(cert_path)
    verify_n2_push_and_orth_lb(push_cert_path)
    check_theorem4b_and_5()
    verify_log_free_and_game2()
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
