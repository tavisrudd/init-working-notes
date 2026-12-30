#!/usr/bin/env python3
"""
Verification and certificate generator for the chapter
"Hodge-Orthogonal Stability, Positive-Definite Reversibility, and Noisy-Channel
Forcing for Multimodal Fusion".

What this script checks:
1. Full 3-cube (9 states, non-uniform pi > 0):
   - Strictly positive, strictly positive definite (M > 0 in L^2(pi)), pi-reversible
     stochastic counterexample with d_{12}=d_{23}=d_{13}=0 < d_{123}.
   - Unified Hodge-stability inequality d_{[3]}^2 <= d_harm^2 + (1/lmin^+) sum d_j^2
     checked on 500 random non-reversible chains, with exact attainment at (alpha,beta)=(0.6,0.8)
     by a strictly positive, strictly positive definite (M > 0) pi-reversible Markov chain.
2. Disconnected k=2 forest (rho=1, rho_cond<1) + comparable pair (P > Q, K_2=K_inf=1):
   - 500 random non-reversible chains satisfy d_{P v Q} <= K_2 ||(d_P,d_Q)||_2 and <= K_inf max(d_P,d_Q).
   - Exact attainment of both K_2 and K_inf by a strictly positive, PSD (M > 0) pi-reversible chain.
3. Noisy binary channels (k=2, |X|=5, non-uniform pi > 0):
   - On a hyperbola (ker Delta_W = 0): 200 random chains satisfy the Hodge inequality and exact attainment by M > 0.
   - Off the hyperbola (dim ker Delta_W = 1): strictly positive M > 0 pi-reversible counterexample
     with d_1 = d_2 = 0 < d_{12}.
4. Punctured k-cube A_k = {0,1}^k \\ {0^k}:
   - Exact closed forms for k=2,3,4; Perron-Frobenius reduction & K_inf = sqrt(k) K_2 for k=2..7;
   - Two-sided exponential sandwich for k=2..12;
   - Non-uniform 3-cube certificate showing strict K_2 < K_inf < sqrt(3) K_2.

Usage:
  Record:  uv run --with numpy --with scipy python verify_jepa_cohomology.py
  Verify:  uv run --with numpy python verify_jepa_cohomology.py --check verify_jepa_cohomology.out
"""
import argparse
import json
import math
from itertools import product
import numpy as np


def build_projections_on_X(X_tuples, pi):
    n = len(X_tuples)
    k = len(X_tuples[0])
    pi = np.asarray(pi, dtype=float)
    pi = pi / pi.sum()

    def proj(keys):
        groups = {}
        for i, key in enumerate(keys):
            groups.setdefault(key, []).append(i)
        E = np.zeros((n, n))
        for idxs in groups.values():
            w = pi[idxs]
            v = np.sqrt(w / w.sum())
            E[np.ix_(idxs, idxs)] = np.outer(v, v)
        return E

    E_full = proj(X_tuples)
    Es = [proj([t[:j] + t[j + 1 :] for t in X_tuples]) for j in range(k)]
    return E_full, Es, pi


def proj_from_columns(cols, pi):
    """L^2(pi)-orthogonal projection onto span(cols) in orthonormal u = sqrt(pi)*f coordinates."""
    sw = np.sqrt(pi)
    A = sw[:, None] * np.asarray(cols, dtype=float)
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    Q = U[:, s > 1e-12]
    return Q @ Q.T


def op_defect(M_orth, E):
    I = np.eye(E.shape[0])
    return float(np.linalg.norm((I - E) @ M_orth @ E, ord=2))


def to_stochastic(M_orth, pi):
    sw = np.sqrt(pi)
    return (1.0 / sw[:, None]) * M_orth * (sw[None, :])


def to_orth(P_mat, pi):
    sw = np.sqrt(pi)
    return (sw[:, None]) * P_mat * (1.0 / sw[None, :])


def make_psd_chain(pi, u_vec, v_vec, alpha=0.05, eps=0.01):
    """Construct M = (1-alpha) J_pi + alpha I + eps (u v^T + v u^T) in L^2(pi) orthonormal coords."""
    n = len(pi)
    sw = np.sqrt(pi)
    J = np.outer(sw, sw)
    M_orth = (1.0 - alpha) * J + alpha * np.eye(n) + eps * (np.outer(u_vec, v_vec) + np.outer(v_vec, u_vec))
    P = to_stochastic(M_orth, pi)
    min_eval = float(np.linalg.eigvalsh(M_orth)[0])
    assert min_eval > 0.0, f"Not strictly positive definite: min_eval={min_eval}"
    assert np.all(P > 0.0), "Not strictly positive entrywise"
    assert np.allclose(P.sum(axis=1), 1.0, atol=1e-13), "Not stochastic"
    assert np.allclose(pi[:, None] * P, (pi[:, None] * P).T, atol=1e-13), "Not pi-reversible"
    return M_orth, P, min_eval


def build_Dsym(k):
    M = np.zeros((k, k))
    for r in range(1, k + 1):
        M[r - 1, r - 1] = (k + 1) / 2.0 if r == 1 else k / 2.0
        if r < k:
            off = 0.5 * math.sqrt((k - r) * (r + 1))
            M[r - 1, r] = off
            M[r, r - 1] = off
    return M


def run_all(seed=20261229):
    rng = np.random.default_rng(seed)
    cert = {"seed": seed}

    # ------------------------------------------------------------------
    # 1. Full 3-cube (9 states, non-uniform pi): B1 (PSD M > 0) & C2 (Unified Hodge)
    # ------------------------------------------------------------------
    X_cube = [(0, 0, 0)] + list(product([0, 1], repeat=3))
    pi_cube = np.array([0.08, 0.07, 0.12, 0.11, 0.14, 0.10, 0.13, 0.12, 0.13])
    pi_cube = pi_cube / pi_cube.sum()
    E_full, Es, pi_cube = build_projections_on_X(X_cube, pi_cube)
    U, s, _ = np.linalg.svd(E_full)
    Q_basis = U[:, s > 0.5]
    V_perp = U[:, s < 0.5]
    Delta_cube = Q_basis.T @ sum(Es) @ Q_basis
    evals_c, evecs_c = np.linalg.eigh(Delta_cube)
    harm_mask = evals_c < 1e-12
    assert int(harm_mask.sum()) == 1
    psi_harm = Q_basis @ evecs_c[:, harm_mask][:, 0]
    phi_cob = Q_basis @ evecs_c[:, ~harm_mask][:, 0]
    lmin_pos = float(evals_c[~harm_mask][0])
    v_perp = V_perp[:, 0]

    # B1: Strictly positive PSD pi-reversible counterexample
    M1_orth, P1, min_ev1 = make_psd_chain(pi_cube, psi_harm, v_perp, alpha=0.05, eps=0.01)
    d1_full = op_defect(M1_orth, E_full)
    d1_sub = [op_defect(M1_orth, Ej) for Ej in Es]
    assert max(d1_sub) < 1e-15 and abs(d1_full - 0.01) < 1e-14

    # C2: Unified Hodge-stability attainment at (0.6, 0.8) by PSD M > 0
    w_mix = 0.6 * psi_harm + 0.8 * phi_cob
    M3_orth, P3, min_ev3 = make_psd_chain(pi_cube, w_mix, v_perp, alpha=0.05, eps=0.01)
    P_harm = np.outer(psi_harm, psi_harm)
    d3_full = op_defect(M3_orth, E_full)
    d3_harm = float(np.linalg.norm((np.eye(9) - E_full) @ M3_orth @ P_harm, ord=2))
    d3_sub = [op_defect(M3_orth, Ej) for Ej in Es]
    rhs3 = math.sqrt(d3_harm**2 + sum(d**2 for d in d3_sub) / lmin_pos)
    assert abs(d3_full - rhs3) < 1e-14

    max_unified_ratio = 0.0
    for _ in range(500):
        R = rng.random((9, 9))
        P_rnd = R / R.sum(axis=1, keepdims=True)
        M_rnd = to_orth(P_rnd, pi_cube)
        df = op_defect(M_rnd, E_full)
        dh = float(np.linalg.norm((np.eye(9) - E_full) @ M_rnd @ P_harm, ord=2))
        ds = [op_defect(M_rnd, Ej) for Ej in Es]
        rhs = math.sqrt(dh**2 + sum(d**2 for d in ds) / lmin_pos)
        if rhs > 0:
            max_unified_ratio = max(max_unified_ratio, df / rhs)
    assert max_unified_ratio <= 1.0 + 1e-12

    cert["full_3cube"] = {
        "X_tuples": [list(t) for t in X_cube],
        "pi": pi_cube.tolist(),
        "dim_H2": 1,
        "lmin_pos": lmin_pos,
        "P_counterexample": P1.tolist(),
        "min_eval_counterexample": min_ev1,
        "d_counterexample": {"full": d1_full, "sub": d1_sub},
        "P_unified_attain": P3.tolist(),
        "min_eval_unified_attain": min_ev3,
        "d_unified_attain": {"full": d3_full, "harm": d3_harm, "sub": d3_sub, "rhs": rhs3},
        "random_500_max_ratio": max_unified_ratio,
    }

    # ------------------------------------------------------------------
    # 2. Disconnected k=2 forest (rho=1, rho_cond<1) + Comparable pair
    # ------------------------------------------------------------------
    X_for = [(0, 0), (0, 0), (1, 0), (1, 1), (2, 2), (2, 3), (3, 3)]
    pi_for = np.array([0.10, 0.10, 0.15, 0.15, 0.20, 0.15, 0.15])
    Ef_full, Ef_sub, pi_for = build_projections_on_X(X_for, pi_for)
    Uf, sf, _ = np.linalg.svd(Ef_full)
    Qf = Uf[:, sf > 0.5]
    Vpf = Uf[:, sf < 0.5]
    Delta_f = Qf.T @ sum(Ef_sub) @ Qf
    evals_f, evecs_f = np.linalg.eigh(Delta_f)
    lmin_f = float(evals_f[0])
    rho_cond = 1.0 - lmin_f
    K2_f = 1.0 / math.sqrt(lmin_f)
    Kinf_f = math.sqrt(2.0 / lmin_f)

    phi_f = Qf @ evecs_f[:, 0]
    vf = Vpf[:, 0]
    Mf_orth, Pf, min_ev_f = make_psd_chain(pi_for, phi_f, vf, alpha=0.05, eps=0.01)
    df_full = op_defect(Mf_orth, Ef_full)
    df_sub = [op_defect(Mf_orth, Ej) for Ej in Ef_sub]
    assert abs(df_full / math.hypot(*df_sub) - K2_f) < 1e-12
    assert abs(df_full / max(df_sub) - Kinf_f) < 1e-12

    max_for_r2 = 0.0
    max_for_rinf = 0.0
    for _ in range(500):
        R = rng.random((len(pi_for), len(pi_for)))
        P_rnd = R / R.sum(axis=1, keepdims=True)
        M_rnd = to_orth(P_rnd, pi_for)
        df = op_defect(M_rnd, Ef_full)
        ds = [op_defect(M_rnd, Ej) for Ej in Ef_sub]
        max_for_r2 = max(max_for_r2, df / math.hypot(*ds))
        max_for_rinf = max(max_for_rinf, df / max(ds))
    assert max_for_r2 <= K2_f + 1e-12 and max_for_rinf <= Kinf_f + 1e-12

    # Comparable partitions P > Q: K_2 = K_inf = 1
    X_comp = [(0, 0), (0, 0), (1, 0), (2, 1)]
    pi_comp = np.array([0.25, 0.25, 0.25, 0.25])
    Ec_full, Ec_sub, pi_comp = build_projections_on_X(X_comp, pi_comp)
    Uc, sc, _ = np.linalg.svd(Ec_full)
    Qc = Uc[:, sc > 0.5]
    evals_c2, evecs_c2 = np.linalg.eigh(Qc.T @ sum(Ec_sub) @ Qc)
    lmin_comp = float(evals_c2[0])
    phi_comp = Qc @ evecs_c2[:, 0]
    norms_comp = [float(np.linalg.norm(Ej @ phi_comp)) for Ej in Ec_sub]
    assert abs(lmin_comp - 1.0) < 1e-14 and abs(max(norms_comp) - 1.0) < 1e-14

    cert["disconnected_forest"] = {
        "X_tuples": [list(t) for t in X_for],
        "pi": pi_for.tolist(),
        "lmin": lmin_f,
        "rho_cond": rho_cond,
        "K2": K2_f,
        "Kinf": Kinf_f,
        "P_attain": Pf.tolist(),
        "min_eval_attain": min_ev_f,
        "d_attain": {"full": df_full, "sub": df_sub},
        "random_500_max_r2": max_for_r2,
        "random_500_max_rinf": max_for_rinf,
        "comparable_lmin": lmin_comp,
        "comparable_max_norm": max(norms_comp),
    }

    # ------------------------------------------------------------------
    # 3. Noisy binary channels (k=2, |X|=5, non-uniform pi)
    # ------------------------------------------------------------------
    pi_ch = np.array([0.15, 0.20, 0.25, 0.18, 0.22])
    ones5 = np.ones(5)
    # (a) On hyperbola p1*p2 = 0.5*p1 + 0.5*p2 - 0.125 => (p1-0.5)(p2-0.5) = 0.125
    # Choose p1 in {0.75, 0.70, 0.80, 0.90, 0.75}, p2 = 0.5 + 0.125/(p1 - 0.5) -> wait: keep in (0,1)!
    # Use (p1 - 0.2)(p2 - 0.2) = 0.12 => p1 in [0.4, 0.8], p2 = 0.2 + 0.12/(p1-0.2) in [0.4, 0.8]!
    p1_hyp = np.array([0.40, 0.50, 0.60, 0.70, 0.80])
    p2_hyp = 0.20 + 0.12 / (p1_hyp - 0.20)
    assert np.all((p2_hyp > 0.0) & (p2_hyp < 1.0))
    E_ch1 = proj_from_columns(np.column_stack([ones5, p1_hyp]), pi_ch)
    E_ch2 = proj_from_columns(np.column_stack([ones5, p2_hyp]), pi_ch)
    E_ch12 = proj_from_columns(np.column_stack([ones5, p1_hyp, p2_hyp, p1_hyp * p2_hyp]), pi_ch)
    U_h, s_h, _ = np.linalg.svd(E_ch12)
    Q_h = U_h[:, s_h > 0.5]
    Vp_h = U_h[:, s_h < 0.5]
    assert Q_h.shape[1] == 3  # V_12 = V_1 + V_2 has dim 3 < 5
    ev_h, evec_h = np.linalg.eigh(Q_h.T @ (E_ch1 + E_ch2) @ Q_h)
    lmin_h = float(ev_h[0])
    assert lmin_h > 1e-6
    K2_h = 1.0 / math.sqrt(lmin_h)
    phi_h = Q_h @ evec_h[:, 0]
    vh = Vp_h[:, 0]
    Mh_orth, Ph, min_ev_h = make_psd_chain(pi_ch, phi_h, vh, alpha=0.05, eps=0.01)
    dh_full = op_defect(Mh_orth, E_ch12)
    dh_sub = [op_defect(Mh_orth, E_ch1), op_defect(Mh_orth, E_ch2)]
    assert abs(dh_full / math.hypot(*dh_sub) - K2_h) < 1e-12
    max_ch_r2 = 0.0
    for _ in range(200):
        R = rng.random((5, 5))
        P_rnd = R / R.sum(axis=1, keepdims=True)
        M_rnd = to_orth(P_rnd, pi_ch)
        df = op_defect(M_rnd, E_ch12)
        ds = [op_defect(M_rnd, E_ch1), op_defect(M_rnd, E_ch2)]
        max_ch_r2 = max(max_ch_r2, df / math.hypot(*ds))
    assert max_ch_r2 <= K2_h + 1e-12

    # (b) Off the hyperbola (generic noisy channels, dim V_12 = 4 < 5, dim ker Delta_W = 1)
    p2_gen = np.array([0.20, 0.70, 0.30, 0.80, 0.50])
    E_g1 = proj_from_columns(np.column_stack([ones5, p1_hyp]), pi_ch)
    E_g2 = proj_from_columns(np.column_stack([ones5, p2_gen]), pi_ch)
    E_g12 = proj_from_columns(np.column_stack([ones5, p1_hyp, p2_gen, p1_hyp * p2_gen]), pi_ch)
    U_g, s_g, _ = np.linalg.svd(E_g12)
    Q_g = U_g[:, s_g > 0.5]
    Vp_g = U_g[:, s_g < 0.5]
    assert Q_g.shape[1] == 4
    ev_g, evec_g = np.linalg.eigh(Q_g.T @ (E_g1 + E_g2) @ Q_g)
    assert abs(ev_g[0]) < 1e-13 and ev_g[1] > 1e-6
    psi_g = Q_g @ evec_g[:, 0]
    vg = Vp_g[:, 0]
    Mg_orth, Pg, min_ev_g = make_psd_chain(pi_ch, psi_g, vg, alpha=0.05, eps=0.01)
    dg_full = op_defect(Mg_orth, E_g12)
    dg_sub = [op_defect(Mg_orth, E_g1), op_defect(Mg_orth, E_g2)]
    assert max(dg_sub) < 1e-15 and abs(dg_full - 0.01) < 1e-14

    cert["noisy_binary_channels"] = {
        "pi": pi_ch.tolist(),
        "p1_hyp": p1_hyp.tolist(),
        "p2_hyp": p2_hyp.tolist(),
        "hyp_lmin": lmin_h,
        "hyp_K2": K2_h,
        "hyp_P_attain": Ph.tolist(),
        "hyp_min_eval": min_ev_h,
        "hyp_random_200_max_r2": max_ch_r2,
        "p2_gen": p2_gen.tolist(),
        "gen_P_counterexample": Pg.tolist(),
        "gen_min_eval": min_ev_g,
        "gen_d_counterexample": {"full": dg_full, "sub": dg_sub},
    }

    # ------------------------------------------------------------------
    # 4. Punctured k-cube A_k = {0,1}^k \ {0^k}
    # ------------------------------------------------------------------
    exact_closed = {
        2: 0.5,
        3: 1.0 - 1.0 / math.sqrt(2.0),
        4: (3.0 - math.sqrt(7.0)) / 2.0,
    }
    punctured_rows = []
    for k in range(2, 13):
        Dsym = build_Dsym(k)
        ev_s, evec_s = np.linalg.eigh(Dsym)
        lmin_s = float(ev_s[0])
        v0_s = evec_s[:, 0]
        Rk = sum(math.comb(k, r) / r for r in range(1, k + 1)) / (2**k)
        lb = 1.0 / (2**k * Rk + 1.0)
        ub = k / (2**k - 1.0)
        assert lb < lmin_s < ub
        if k in exact_closed:
            assert abs(lmin_s - exact_closed[k]) < 1e-14
        row = {
            "k": k,
            "lmin_Dsym": lmin_s,
            "lower_bound": lb,
            "upper_bound": ub,
            "K2": 1.0 / math.sqrt(lmin_s),
            "Kinf": math.sqrt(k / lmin_s),
            "v0_Dsym": v0_s.tolist(),
        }
        if k <= 7:
            Ak = [t for t in product([0, 1], repeat=k) if any(t)]
            pi_k = np.ones(len(Ak)) / len(Ak)
            Ek_full, Ek_sub, _ = build_projections_on_X(Ak, pi_k)
            Delta_k = sum(Ek_sub)
            ev_full, evec_full = np.linalg.eigh(Delta_k)
            assert abs(ev_full[0] - lmin_s) < 1e-13
            norms = [float(np.linalg.norm(Ej @ evec_full[:, 0])) for Ej in Ek_sub]
            assert max(norms) - min(norms) < 1e-13
            row["full_matrix_verified"] = True
            row["norms_spread"] = max(norms) - min(norms)
        punctured_rows.append(row)

    # Non-uniform punctured 3-cube: strict K_2 < K_inf < sqrt(3) K_2
    A3 = [t for t in product([0, 1], repeat=3) if any(t)]
    w_asym = np.array([1.0, 1.0, 1.0, 10.0, 10.0, 1.0, 1.0])
    w_asym = w_asym / w_asym.sum()
    E3_full, E3_sub, _ = build_projections_on_X(A3, w_asym)
    ev_a, _ = np.linalg.eigh(sum(E3_sub))
    lmin_a = float(ev_a[0])
    K2_a = 1.0 / math.sqrt(lmin_a)
    from scipy.optimize import minimize

    best_max_norm = 10.0
    best_phi = None
    for _ in range(40):
        x0 = rng.normal(size=7)
        x0 /= np.linalg.norm(x0)

        def obj(x):
            x = x / np.linalg.norm(x)
            return max(np.linalg.norm(Ej @ x) for Ej in E3_sub)

        res = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 10000})
        if res.fun < best_max_norm:
            best_max_norm = float(res.fun)
            best_phi = res.x / np.linalg.norm(res.x)

    res_dual = minimize(
        lambda u: -float(np.linalg.eigvalsh(sum(a * Ej for a, Ej in zip(np.exp(u) / np.sum(np.exp(u)), E3_sub)))[0]),
        np.zeros(3),
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-12},
    )
    alpha_star = np.exp(res_dual.x) / np.sum(np.exp(res_dual.x))
    dual_lb_sq = -float(res_dual.fun)
    Kinf_upper = 1.0 / math.sqrt(dual_lb_sq)
    Kinf_lower = 1.0 / best_max_norm
    assert K2_a < Kinf_lower <= Kinf_upper + 1e-9 < math.sqrt(3.0) * K2_a

    cert["punctured_cubes"] = punctured_rows
    cert["nonuniform_3cube"] = {
        "weights": w_asym.tolist(),
        "lmin": lmin_a,
        "K2": K2_a,
        "sqrt3_K2": math.sqrt(3.0) * K2_a,
        "Kinf_lower_from_phi": Kinf_lower,
        "Kinf_upper_from_simplex_dual": Kinf_upper,
        "dual_alpha": alpha_star.tolist(),
        "phi_witness": best_phi.tolist(),
    }

    print(json.dumps(cert, indent=2))


def verify_psd_stochastic(P, pi):
    assert np.all(P > 0.0) and np.allclose(P.sum(axis=1), 1.0, atol=1e-12)
    assert np.allclose(pi[:, None] * P, (pi[:, None] * P).T, atol=1e-12)
    M = to_orth(P, pi)
    assert float(np.linalg.eigvalsh(M)[0]) > 0.0
    return M


def check_certificate(path):
    with open(path, "r") as f:
        cert = json.load(f)

    # 1. Full 3-cube
    c1 = cert["full_3cube"]
    X_cube = [tuple(t) for t in c1["X_tuples"]]
    pi_cube = np.array(c1["pi"])
    E_full, Es, pi_cube = build_projections_on_X(X_cube, pi_cube)
    M1 = verify_psd_stochastic(np.array(c1["P_counterexample"]), pi_cube)
    assert max(op_defect(M1, Ej) for Ej in Es) < 1e-13 and op_defect(M1, E_full) > 0.009

    M3 = verify_psd_stochastic(np.array(c1["P_unified_attain"]), pi_cube)
    U, s, _ = np.linalg.svd(E_full)
    Q = U[:, s > 0.5]
    evals, evecs = np.linalg.eigh(Q.T @ sum(Es) @ Q)
    psi = Q @ evecs[:, 0]
    P_harm = np.outer(psi, psi)
    lmin_pos = float(evals[1])
    d3f = op_defect(M3, E_full)
    d3h = float(np.linalg.norm((np.eye(9) - E_full) @ M3 @ P_harm, ord=2))
    d3s = [op_defect(M3, Ej) for Ej in Es]
    assert abs(d3f - math.sqrt(d3h**2 + sum(d**2 for d in d3s) / lmin_pos)) < 1e-12

    # 2. Disconnected forest
    c2 = cert["disconnected_forest"]
    X_for = [tuple(t) for t in c2["X_tuples"]]
    pi_for = np.array(c2["pi"])
    Ef_full, Ef_sub, pi_for = build_projections_on_X(X_for, pi_for)
    Mf = verify_psd_stochastic(np.array(c2["P_attain"]), pi_for)
    dff = op_defect(Mf, Ef_full)
    dfs = [op_defect(Mf, Ej) for Ej in Ef_sub]
    assert abs(dff / math.hypot(*dfs) - c2["K2"]) < 1e-11
    assert abs(dff / max(dfs) - c2["Kinf"]) < 1e-11

    # 3. Noisy binary channels
    c3 = cert["noisy_binary_channels"]
    pi_ch = np.array(c3["pi"])
    ones5 = np.ones(5)
    p1 = np.array(c3["p1_hyp"])
    p2h = np.array(c3["p2_hyp"])
    p2g = np.array(c3["p2_gen"])
    E_ch1 = proj_from_columns(np.column_stack([ones5, p1]), pi_ch)
    E_ch2 = proj_from_columns(np.column_stack([ones5, p2h]), pi_ch)
    E_ch12 = proj_from_columns(np.column_stack([ones5, p1, p2h, p1 * p2h]), pi_ch)
    Mh = verify_psd_stochastic(np.array(c3["hyp_P_attain"]), pi_ch)
    assert abs(op_defect(Mh, E_ch12) / math.hypot(op_defect(Mh, E_ch1), op_defect(Mh, E_ch2)) - c3["hyp_K2"]) < 1e-11

    E_g1 = proj_from_columns(np.column_stack([ones5, p1]), pi_ch)
    E_g2 = proj_from_columns(np.column_stack([ones5, p2g]), pi_ch)
    E_g12 = proj_from_columns(np.column_stack([ones5, p1, p2g, p1 * p2g]), pi_ch)
    Mg = verify_psd_stochastic(np.array(c3["gen_P_counterexample"]), pi_ch)
    assert max(op_defect(Mg, E_g1), op_defect(Mg, E_g2)) < 1e-13 and op_defect(Mg, E_g12) > 0.009

    # 4. Punctured k-cube residuals & non-uniform 3-cube
    for row in cert["punctured_cubes"]:
        k = row["k"]
        Dsym = build_Dsym(k)
        v0 = np.array(row["v0_Dsym"])
        lam = row["lmin_Dsym"]
        assert float(np.linalg.norm(Dsym @ v0 - lam * v0)) < 1e-12
        assert row["lower_bound"] < lam < row["upper_bound"]

    c4 = cert["nonuniform_3cube"]
    A3 = [t for t in product([0, 1], repeat=3) if any(t)]
    _, E3_sub, _ = build_projections_on_X(A3, np.array(c4["weights"]))
    alpha = np.array(c4["dual_alpha"])
    assert np.all(alpha >= 0.0) and abs(float(alpha.sum()) - 1.0) < 1e-12
    dual_lb = float(np.linalg.eigvalsh(sum(a * Ej for a, Ej in zip(alpha, E3_sub)))[0])
    phi = np.array(c4["phi_witness"])
    phi = phi / np.linalg.norm(phi)
    Kinf_lb = 1.0 / max(float(np.linalg.norm(Ej @ phi)) for Ej in E3_sub)
    Kinf_ub = 1.0 / math.sqrt(dual_lb)
    assert c4["K2"] < Kinf_lb <= Kinf_ub + 1e-8 < c4["sqrt3_K2"]

    print("ALL CERTIFICATES VERIFIED OK")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", metavar="CERT_JSON", help="Verify stored JSON certificate")
    args = p.parse_args()
    if args.check:
        check_certificate(args.check)
    else:
        run_all()
