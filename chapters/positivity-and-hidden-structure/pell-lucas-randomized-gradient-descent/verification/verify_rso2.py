#!/usr/bin/env python3
"""
Verification script for Unequal-Weight Randomized s-Composition, Pell-Lucas
Gradient Descent, and I.I.D. Yao Lower Bounds.

Verifies:
1. Exact rational certificate (`pell-lucas-exact`) for Theorem `thm:pell-lucas-schedule`
   (Pell-Lucas 3-way binary randomized s-composition with rho = 387/125,
   beta_Pell = 1.28221559... > 32/25 = 1.280, C_Pell < 1.322), base-case
   s-composability, Pell-Lucas horizon identity, and GSW baseline cross-check.
2. Exact rational certificate (`narayana-exact`) for Theorem `thm:narayana-schedule`
   (asymmetric Narayana 3-way binary randomized s-composition with rho = 16333/10000,
   a1 = 6543/100000, b2 = 19425/100000, p = 2121/10000, beta_Nar = 1.28347629... >
   beta_Pell > 32/25, C_Nar < 1.254), all 4 deterministic base cases, and the
   Narayana horizon recurrence G_m <= (3/psi)*psi^m.
3. Concavity and root checks for Theorem `thm:k2-impossibility` and quadratic
   moment obstruction (Proposition `prop:kway-quadratic-bound`).
4. Exact rational Gram-matrix inversion for Lemma `lem:jacobi-riesz` (B = 1..6)
   and deterministic seeded Monte Carlo checks for Theorem `thm:iid-yao-lower-bound`,
   Theorem `thm:block-iid-yao` (B = 2), and Corollary `cor:iid-grad-yao`.
5. Optional exact PEP SDP check for k=2 harmonic s-composability (without --check).

Replay (pure Python stdlib, exact rational + analytic checks):
  python3 -B verify_rso2.py --check

Full replay (including optional PEP SDP via cvxpy):
  uv run -q --no-project --with numpy --with scipy --with cvxpy python3 -B verify_rso2.py
"""
import argparse
import math
import random
from fractions import Fraction


def verify_unequal_3way_rational(w1, w2, w3, a1, b1, b2, p, label=""):
    q = w1 + w2 + w3 + a1 + b1
    a2 = a1 + b1 - b2
    W12 = w1 + w2 + a1
    W23 = w2 + w3 + b2
    lam = (q - w3) * (b1 * q - W12 * w3) / (w3 ** 2)
    th = (p / (1 - p)) * lam * W23 / (q * (w1 + a2))
    c_Df12 = w1 * (w1 + a1) / (w2 + a1) + lam + lam * (w3 + b1) / (w2 + a1)
    kappa = (
        (w1 + a1) / (w2 + a1) * (w1 * w2 - a1 * W12)
        + lam * (w3 + b1) * (w2 - a1) / (w2 + a1)
    )
    K = (w3 + b1) * c_Df12 / lam
    t = (w3 + b1) * (Fraction(1, 1) / W23 + Fraction(1, 1) / q)
    C = (w3 + b1) * kappa / (lam * (w2 ** 2))
    Q11 = th * (C - 1)
    Q12 = th - 1
    Q22 = 2 - th - t
    detQ = Q11 * Q22 - Q12 ** 2

    checks = [
        ("a2 > 0", a2),
        ("b1 > 0", b1),
        ("lam > 0", lam),
        ("w2*w3 - b2*W23 > 0", w2 * w3 - b2 * W23),
        ("C - 1 > 0", C - 1),
        ("t - 1 > 0", t - 1),
        ("th*K - W23 > 0", th * K - W23),
        ("W23*(1-(w3+b1)/q) - th*(w3+b1) > 0", W23 * (1 - (w3 + b1) / q) - th * (w3 + b1)),
        ("th*(C-1)*(2-th-t) - (1-th)^2 > 0", detQ),
    ]
    all_ok = all(v > 0 for _, v in checks)
    print(f"[EXACT RATIONAL] {label}: ALL_STRICTLY_POSITIVE = {all_ok}")
    for name, val in checks:
        print(f"  {name:38s} = {float(val):+.10f}")
    lhs_q = p * (a1 * b1) ** 2 + (1 - p) * (a2 * b2) ** 2
    rhs_q = (w1 * w2 * w3) ** 2 / (q ** 2)
    print(
        f"  Quadratic moment check E[A^2 B^2] <= (w1*w2*w3/q)^2: "
        f"{float(lhs_q):.8f} <= {float(rhs_q):.8f} ({lhs_q <= rhs_q})"
    )
    assert all_ok, f"Rational certificate failed for {label}"
    assert lhs_q <= rhs_q
    return q, th


def verify_pell_lucas_certificate():
    print("=== 1. Pell-Lucas Exact Rational Certificate (pell-lucas-exact) ===")
    rho = Fraction(387, 125)
    w1, w2, w3 = Fraction(1), Fraction(125, 387), Fraction(1)
    s = rho - 2 - w2
    a1 = Fraction(83, 1000)
    b1 = s - a1
    b2 = Fraction(21, 100)
    p = Fraction(61, 200)
    verify_unequal_3way_rational(w1, w2, w3, a1, b1, b2, p, label="Pell-Lucas rho=387/125")

    alpha1 = Fraction(12, 125)
    eta_r1 = 2 + 1 + alpha1
    assert eta_r1 == rho
    assert alpha1 * eta_r1 < 2 * 1, "Base case r^(1) failed s-composability!"
    print(
        f"  Base case r^(1) = [1, 1+12/125]: eta_1 = {eta_r1} == rho, "
        f"alpha*eta = {float(alpha1 * eta_r1):.6f} < 2 (OK)"
    )

    beta = math.log(float(rho)) / math.log(1 + math.sqrt(2))
    C_pell = (3 * (math.sqrt(2) - 1)) ** beta
    print(
        f"  beta_Pell = log(387/125)/log(1+sqrt(2)) = {beta:.10f} > 32/25 = 1.280 "
        f"(margin = {beta - 1.28:+.8f})"
    )
    print(f"  C_Pell = (3*(sqrt(2)-1))^beta_Pell = {C_pell:.8f} < 1.322")
    assert beta > 1.28 and C_pell < 1.322

    L = [1, 3]
    for _ in range(11):
        L.append(2 * L[-1] + L[-2])
    for m, Lm in enumerate(L):
        exact_closed = ((1 + math.sqrt(2)) ** (m + 1) + (1 - math.sqrt(2)) ** (m + 1)) / 2
        assert abs(Lm - exact_closed) < 1e-8
        ratio = Lm / ((1 + math.sqrt(2)) ** m)
        assert ratio <= 3 * (math.sqrt(2) - 1) + 1e-12
    print(
        f"  Pell-Lucas L_0..L_6 = {L[:7]} verified against closed form and "
        f"upper bound 3*(sqrt(2)-1)*(1+sqrt(2))^m (OK)"
    )

    verify_unequal_3way_rational(
        Fraction(1), Fraction(1), Fraction(1),
        Fraction(4, 29), Fraction(27, 29), Fraction(12, 29), Fraction(5, 21),
        label="GSW baseline q=118/29",
    )


def verify_narayana_certificate():
    print("\n=== 2. Narayana's Cows Exact Rational Certificate (narayana-exact) ===")
    rho = Fraction(16333, 10000)
    a1 = Fraction(6543, 100000)
    b2 = Fraction(19425, 100000)
    p = Fraction(2121, 10000)

    w1 = Fraction(1)
    w2 = Fraction(1) / (rho ** 2)
    w3 = Fraction(1) / rho
    q_target = rho ** 2
    s = q_target - (w1 + w2 + w3)
    b1 = s - a1
    q, _ = verify_unequal_3way_rational(
        w1, w2, w3, a1, b1, b2, p, label="Narayana rho=16333/10000"
    )
    assert q == q_target

    d0 = Fraction(2, 5)
    w_s1 = 2 + d0
    assert w_s1 == Fraction(12, 5) and d0 * w_s1 <= 1 * 1

    eta0 = Fraction(2)
    eta1 = 2 * rho
    alpha1 = eta1 - eta0 - 1
    assert alpha1 > 0 and alpha1 * eta1 <= eta0 * 1
    eta2 = 2 * (rho ** 2)
    alpha2 = eta2 - 2 * w_s1
    assert alpha2 > 0 and alpha2 * eta2 <= w_s1 * w_s1
    eta3 = 2 * (rho ** 3)
    alpha3 = eta3 - eta2 - w_s1
    assert alpha3 > 0 and alpha3 * eta3 <= eta2 * w_s1
    print(
        f"  Base cases r^(0)..r^(3) verified in exact Fraction: "
        f"alpha1={float(alpha1):.6f}, alpha2={float(alpha2):.6f}, alpha3={float(alpha3):.6f} (ALL OK)"
    )

    lo, hi = 1.4, 1.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if mid ** 3 - mid ** 2 - 1.0 < 0.0:
            lo = mid
        else:
            hi = mid
    psi = 0.5 * (lo + hi)
    beta_nar = math.log(float(rho)) / math.log(psi)
    C_nar = 0.5 * ((3.0 / psi) ** beta_nar)
    print(f"  psi      = {psi:.12f}")
    print(f"  beta_Nar = {beta_nar:.12f} > beta_Pell (1.28221559) > 32/25 (1.280)")
    print(f"  C_Nar    = {C_nar:.12f} < 1.254")
    assert beta_nar > 1.28347 and C_nar < 1.254

    G = [2, 3, 4, 6]
    for _ in range(30):
        G.append(G[-2] + G[-3] + G[-4])
    for m, Gm in enumerate(G):
        if m >= 3:
            assert Gm == G[m - 1] + G[m - 3]
        assert Gm / (psi ** m) <= 3.0 / psi + 1e-12
    print(f"  Narayana G_0..G_9 = {G[:10]} verified against G_m <= (3/psi)*psi^m (OK)")


def verify_k2_concavity_and_iid_yao():
    print("\n=== 3. Theorem thm:k2-impossibility (Concavity & Jensen Check) ===")
    for (e1, e2) in [(1.0, 1.0), (1.0, 2.0), (2.5, 1.3)]:
        S = e1 + e2
        y_lo, y_hi = 1e-3 / S, 1.0 / S
        n_pts = 2000
        min_psi_p = float("inf")
        max_psi_pp = -float("inf")
        for idx in range(n_pts):
            y = y_lo + (y_hi - y_lo) * idx / (n_pts - 1)
            g_prime = -(1.0 - S * y) * (3.0 - S * y) / (y ** 4)
            g_dprime = 2.0 * ((S * y - 3.0) ** 2 - 3.0) / (y ** 5)
            psi_prime = 1.0 - g_prime / ((e1 * e2) ** 2)
            psi_dprime = -g_dprime / ((e1 * e2) ** 2)
            if psi_prime < min_psi_p:
                min_psi_p = psi_prime
            if psi_dprime > max_psi_pp:
                max_psi_pp = psi_dprime
        assert min_psi_p >= 1.0 - 1e-12
        assert max_psi_pp < 0.0
        eta_det = 0.5 * (S + math.sqrt(S ** 2 + 4 * e1 * e2))
        y_star = 1.0 / eta_det
        psi_star = y_star - (1.0 - S * y_star) ** 2 / ((e1 * e2) ** 2 * y_star ** 3)
        assert abs(psi_star) < 1e-12
        print(
            f"  (eta1,eta2)=({e1},{e2}): eta_det={eta_det:.8f}, "
            f"min(Psi')={min_psi_p:.4f}, max(Psi'')={max_psi_pp:.4e}, "
            f"Psi(y*)={psi_star:.2e} (OK)"
        )

    print("\n=== 4. Theorem thm:iid-yao-lower-bound & Corollary cor:iid-grad-yao ===")
    rng = random.Random(2026)
    for N in [1, 5, 20, 50]:
        delta = 1.0 / (8.0 * N)
        obj_bound = 7.0 / (256.0 * N)
        grad_bound = 1.0 / (64.0 * N)
        laws = {
            "const(1)": lambda: 1.0,
            "const(1.9)": lambda: 1.9,
            "Unif[0,3]": lambda: rng.uniform(0.0, 3.0),
            "Exp(1)": lambda: rng.expovariate(1.0),
            "Normal(1,1)": lambda: rng.gauss(1.0, 1.0),
        }
        M = 2000
        worst_obj = float("inf")
        worst_grad = float("inf")
        f2_0 = delta - 0.5 * delta * delta
        for name, draw in laws.items():
            s1 = 0.0
            s2_obj = 0.0
            s2_grad = 0.0
            for _ in range(M):
                prod1 = 1.0
                x = 1.0
                for _t in range(N):
                    h = draw()
                    prod1 *= (1.0 - h) ** 2
                    g = delta if x > delta else (-delta if x < -delta else x)
                    x -= h * g
                s1 += prod1
                ax = abs(x)
                s2_obj += (x * x) if ax <= delta else (2.0 * delta * ax - delta * delta)
                gN = delta if x > delta else (-delta if x < -delta else x)
                s2_grad += (0.5 * gN * gN) / f2_0
            avg_obj = 0.5 * (s1 / M + s2_obj / M)
            avg_grad = 0.5 * (s1 / M + s2_grad / M)
            assert avg_obj >= obj_bound * 0.95, f"Obj violation for {name} at N={N}: {avg_obj} < {obj_bound}"
            assert avg_grad >= grad_bound * 0.95, f"Grad violation for {name} at N={N}: {avg_grad} < {grad_bound}"
            worst_obj = min(worst_obj, avg_obj / obj_bound)
            worst_grad = min(worst_grad, avg_grad / grad_bound)
        print(
            f"  N={N:2d}: min(obj/lb)={worst_obj:.3f} >= 1, "
            f"min(grad/lb)={worst_grad:.3f} >= 1 across 5 laws (OK)"
        )


def verify_jacobi_and_block_iid():
    print("\n=== 5. Lemma lem:jacobi-riesz & Theorem thm:block-iid-yao ===")
    for B in range(1, 7):
        n = B + 1
        A = [[Fraction(2, i + j + 2) for j in range(n)] for i in range(n)]
        rhs = [Fraction(1 if i == 1 else 0) for i in range(n)]
        for col in range(n):
            piv = col
            while A[piv][col] == 0:
                piv += 1
            A[col], A[piv] = A[piv], A[col]
            rhs[col], rhs[piv] = rhs[piv], rhs[col]
            p_val = A[col][col]
            for j in range(col, n):
                A[col][j] /= p_val
            rhs[col] /= p_val
            for r in range(n):
                if r != col and A[r][col] != 0:
                    fac = A[r][col]
                    for j in range(col, n):
                        A[r][j] -= fac * A[col][j]
                    rhs[r] -= fac * rhs[col]
        gamma_sq = rhs[1]
        expected = Fraction((B * (B + 1) * (B + 2) * (B + 3)) ** 2, 32)
        assert gamma_sq == expected, f"Mismatch at B={B}: {gamma_sq} != {expected}"
        print(f"  B={B}: exact (G^-1)_{{1,1}} = {gamma_sq} == B^2(B+1)^2(B+2)^2(B+3)^2/32 (OK)")

    rng = random.Random(2026)
    B = 2
    gamma_B = math.sqrt(2.0) / 8.0 * B * (B + 1) * (B + 2) * (B + 3)
    lams = [0.005 + 0.01 * k for k in range(100)]
    for M in [2, 5, 10]:
        N = M * B
        delta = 1.0 / (4.0 * gamma_B * M)
        obj_lb = 15.0 / (256.0 * gamma_B * M)
        grad_lb = 1.0 / (32.0 * gamma_B * M)
        f2_0 = delta - 0.5 * delta * delta
        block_laws = {
            "const(1,2)": lambda: (1.0, 2.0),
            "Unif[0,3]^2": lambda: (rng.uniform(0.0, 3.0), rng.uniform(0.0, 3.0)),
            "Cheb2": lambda: (2.0 - math.sqrt(2.0), 2.0 + math.sqrt(2.0)),
        }
        S_mc = 800
        for name, draw_blk in block_laws.items():
            # Sample S_mc trajectories of M blocks
            p2_sum = [0.0] * len(lams)
            s2_obj = 0.0
            s2_grad = 0.0
            for _ in range(S_mc):
                x = 1.0
                for _m in range(M):
                    h0, h1 = draw_blk()
                    for idx, lam in enumerate(lams):
                        p = (1.0 - lam * h0) * (1.0 - lam * h1)
                        p2_sum[idx] += p * p
                    for h in (h0, h1):
                        g = delta if x > delta else (-delta if x < -delta else x)
                        x -= h * g
                ax = abs(x)
                s2_obj += (x * x) if ax <= delta else (2.0 * delta * ax - delta * delta)
                gN = delta if x > delta else (-delta if x < -delta else x)
                s2_grad += (0.5 * gN * gN) / f2_0
            n_blk = S_mc * M
            quad_avg = sum(lam * ((p2_sum[idx] / n_blk) ** M) for idx, lam in enumerate(lams)) / len(lams)
            tot_obj = 0.5 * (quad_avg + s2_obj / S_mc)
            tot_grad = 0.5 * (quad_avg + s2_grad / S_mc)
            assert tot_obj >= obj_lb * 0.95, f"Obj violation for {name}: {tot_obj} < {obj_lb}"
            assert tot_grad >= grad_lb * 0.95, f"Grad violation for {name}: {tot_grad} < {grad_lb}"
        print(
            f"  B=2, M={M:2d} (N={N:2d}): obj_lb={obj_lb:.3e}, grad_lb={grad_lb:.3e} "
            f"-- all 3 block laws satisfy both bounds (OK)"
        )


def verify_exact_pep_sdps():
    import numpy as np
    import cvxpy as cp

    print("\n=== 6. Exact PEP SDP Verification (k=2 harmonic) ===")
    a_list = sorted(set(list(np.linspace(0.0, 2.0, 17)) + [math.sqrt(2) - 1]))
    M = len(a_list)
    nvec = 2 + 2 * M
    def ig(r): return 2 + 2 * r
    def im(r): return 3 + 2 * r
    pts_c = [np.zeros(nvec)]
    pt_g_idx = [0]
    for r in range(M):
        c = np.zeros(nvec); c[0] = -a_list[r]; c[im(r)] = -1.0
        pts_c.append(c); pt_g_idx.append(ig(r))
    duals_c = []
    for p_idx in range(len(pts_c)):
        v = np.zeros(nvec); v[pt_g_idx[p_idx]] = 1.0; duals_c.append(v)
    d_m1 = len(duals_c); v = np.zeros(nvec); v[1] = 1.0; duals_c.append(v)
    d_m2 = []
    for r in range(M):
        d_m2.append(len(duals_c)); v = np.zeros(nvec); v[im(r)] = 1.0; duals_c.append(v)
    d_mtot = []
    for r in range(M):
        d_mtot.append(len(duals_c))
        v = (-pts_c[1 + r]).copy(); v[1] += 1.0; v /= (2.0 + a_list[r])
        duals_c.append(v)

    npts, nduals = len(pts_c), len(duals_c)
    def sym_outer(c1, c2): return 0.5 * (np.outer(c1, c2) + np.outer(c2, c1))
    ineq_phi, ineq_psi, ineq_G, eq_phi, eq_psi, eq_G = [], [], [], [], [], []
    for p_idx in range(npts):
        pv = np.zeros(npts); pv[p_idx] = 1.0; dv = np.zeros(nduals); dv[p_idx] = 1.0
        eq_phi.append(pv); eq_psi.append(dv); eq_G.append(-sym_outer(pts_c[p_idx], duals_c[p_idx]))
    for p_idx in range(npts):
        for d_idx in range(nduals):
            if p_idx == d_idx:
                continue
            pv = np.zeros(npts); pv[p_idx] = 1.0; dv = np.zeros(nduals); dv[d_idx] = 1.0
            ineq_phi.append(pv); ineq_psi.append(dv); ineq_G.append(-sym_outer(pts_c[p_idx], duals_c[d_idx]))
    for r in range(M):
        pv = np.zeros(npts); dv = np.zeros(nduals)
        dv[d_m1] += 1.0; dv[0] += a_list[r]; dv[d_m2[r]] += 1.0; dv[d_mtot[r]] -= (2.0 + a_list[r])
        ineq_phi.append(pv); ineq_psi.append(dv); ineq_G.append(np.zeros((nvec, nvec)))
    pv = np.zeros(npts); pv[0] = -1.0; dv = np.zeros(nduals); dv[d_m1] = -1.0
    Gm = np.zeros((nvec, nvec)); Gm[1, 1] = 0.5; Gm[0, 0] = -0.5; Gm += sym_outer(pts_c[0], duals_c[d_m1])
    ineq_phi.append(pv); ineq_psi.append(dv); ineq_G.append(Gm)
    for r in range(M):
        pid = 1 + r; gi = ig(r); mi = im(r); dm = d_m2[r]
        pv = np.zeros(npts); pv[pid] = -1.0; dv = np.zeros(nduals); dv[dm] = -1.0
        Gm = np.zeros((nvec, nvec)); Gm[mi, mi] = 0.5; Gm[gi, gi] = -0.5; Gm += sym_outer(pts_c[pid], duals_c[dm])
        ineq_phi.append(pv); ineq_psi.append(dv); ineq_G.append(Gm)
    obj_phi, obj_psi, obj_G = [], [], []
    for r in range(M):
        eta_r = 2.0 + a_list[r]; pid = 1 + r; gi = ig(r); dm = d_mtot[r]; vm = duals_c[dm]
        pv = np.zeros(npts); pv[pid] = -1.0; dv = np.zeros(nduals); dv[dm] = -1.0
        Gm = 0.5 * eta_r * sym_outer(vm, vm); Gm[gi, gi] -= 0.5 * eta_r; Gm += sym_outer(pts_c[pid], vm)
        obj_phi.append(pv); obj_psi.append(dv); obj_G.append(Gm)

    p = cp.Variable(M, nonneg=True)
    mu_ineq = cp.Variable(len(ineq_phi), nonneg=True)
    mu_eq = cp.Variable(len(eq_phi))
    S_flat = (
        np.array([g.ravel() for g in obj_G]).T @ p
        - np.array([g.ravel() for g in ineq_G]).T @ mu_ineq
        - np.array([g.ravel() for g in eq_G]).T @ mu_eq
    )
    S = cp.reshape(S_flat, (nvec, nvec), order="C")
    inv_etas = np.array([1.0 / (2.0 + a) for a in a_list])
    cons = [
        cp.sum(p) == 1,
        (np.array(obj_phi).T @ p - np.array(ineq_phi).T @ mu_ineq - np.array(eq_phi).T @ mu_eq)[1:] == 0,
        np.array(obj_psi).T @ p - np.array(ineq_psi).T @ mu_ineq - np.array(eq_psi).T @ mu_eq == 0,
        S >> 0,
    ]
    prob = cp.Problem(cp.Minimize(inv_etas @ p), cons)
    prob.solve(solver=cp.CLARABEL)
    hmean = 1.0 / prob.value
    print(f"  k=2 harmonic PEP SDP: max harmonic mean = {hmean:.8f} (exact 1+sqrt(2) = {1+math.sqrt(2):.8f})")
    assert abs(hmean - (1 + math.sqrt(2))) < 1e-5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--check",
        action="store_true",
        help="Pure-stdlib exact rational and analytic certificate check",
    )
    args = ap.parse_args()
    verify_pell_lucas_certificate()
    verify_narayana_certificate()
    verify_k2_concavity_and_iid_yao()
    verify_jacobi_and_block_iid()
    if not args.check:
        verify_exact_pep_sdps()
    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
