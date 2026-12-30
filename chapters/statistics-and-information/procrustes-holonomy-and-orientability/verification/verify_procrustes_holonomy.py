"""Verification and certificate checker for Procrustes Holonomy and Orientability.

Checks:
  (A1) First-order O(eps) cancellation & exact O(eps^2) Bures-Wasserstein curvature
       for horizontal, general non-horizontal, and degenerate (non-simple sigma) triples.
  (A2) Non-asymptotic Sylvester-Lyapunov bound ||H_ABC - I||_F <= ||Delta_B^T Delta_C - ...||_F / (2 lambda_min(M_s)).
  (A3) Power-law spectral-tail blowup on sigma_k = k^{-alpha}.
  (A4) Linearized N-model coboundary synchronization bound via up-Laplacian lambda_1^up.
  (B1) GL(d)^3-invariance of spec(H~_ABC) and Grassmannian rank bound rank(H~_{1..m} - I) <= min(d, (m-1)(D-d)).
  (B2) Exact sharpness construction attaining rank(H~_ABC - I) = min(d, 2(D-d)) for 1 <= d <= 6, d <= D <= d+4.
  (B3) Exact D = d+1 codimension-1 dichotomy: Girard spherical excess (det=+1) vs single reflection (det=-1).
  (C1) Sharp Z/2-holonomy thresholds (Procrustes & CKA) + regular Mobius m-gon equality (uncentered & centered).
  (C2) Unwhitened sigma_d-weighted inequality d_P(X,Y)^2 >= ((sigma_d(X)^2+sigma_d(Y)^2)/2) d_P(X~,Y~)^2
       and det(H) = det(H~) invariance + anisotropy catastrophe equality case.
  (C3) Platonic holonomy excess rho_hol <= 5/3 (d=1) and exact Mobius m-gon cycle-GPA energy (m=3,4,5; d=1,2,3).

Replay:
  uv run -q --with numpy --with scipy python3 verify_procrustes_holonomy.py --seed 20261229
Fast check:
  uv run -q --with numpy --with scipy python3 verify_procrustes_holonomy.py --check verify_procrustes_holonomy.out
"""

import argparse
import json
import math
import sys
import numpy as np
from scipy.linalg import expm, logm, polar, solve_sylvester


def proc(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    R, _ = polar(A.T @ B)
    return R


def whiten(X: np.ndarray) -> np.ndarray:
    W, _ = polar(X)
    return W


def dP2(A: np.ndarray, B: np.ndarray) -> float:
    s = np.linalg.svd(A.T @ B, compute_uv=False)
    return max(0.0, float(np.sum(A**2) + np.sum(B**2) - 2.0 * np.sum(s)))


def cka_uncentered(A: np.ndarray, B: np.ndarray) -> float:
    num = float(np.sum((A.T @ B) ** 2))
    den = float(np.linalg.norm(A.T @ A, "fro") * np.linalg.norm(B.T @ B, "fro"))
    return num / den


def horiz_proj(X: np.ndarray, E: np.ndarray) -> np.ndarray:
    G = X.T @ X
    Om = solve_sylvester(G, G, X.T @ E - E.T @ X)
    return E - X @ Om


def spherical_excess(nA: np.ndarray, nB: np.ndarray, nC: np.ndarray) -> float:
    """Unsigned area of geodesic triangle (nA, nB, nC) on S^2 via van Oosterom-Strackee formula."""
    num = float(np.linalg.det(np.column_stack([nA, nB, nC])))
    den = 1.0 + float(nA @ nB + nB @ nC + nC @ nA)
    return 2.0 * math.atan2(abs(num), den)


def run_all(seed: int) -> dict:
    rng = np.random.default_rng(seed)
    cert = {"seed": seed}

    # --- (A1) Asymptotic Bures-Wasserstein curvature (horizontal, non-horizontal, non-simple) ---
    n, d = 24, 5
    X = rng.standard_normal((n, d))
    U = rng.standard_normal((n, d))
    V = rng.standard_normal((n, d))
    W = rng.standard_normal((n, d))
    G = X.T @ X
    Uh, Vh, Wh = horiz_proj(X, U), horiz_proj(X, V), horiz_proj(X, W)

    # Horizontal case (U=0, Vh, Wh)
    Om_h = solve_sylvester(G, G, Vh.T @ Wh - Wh.T @ Vh)
    errs_h = {}
    for eps in [1e-2, 1e-3, 1e-4]:
        H = proc(X, X + eps * Vh) @ proc(X + eps * Vh, X + eps * Wh) @ proc(X + eps * Wh, X)
        L = np.real(logm(H))
        errs_h[f"{eps:.0e}"] = float(np.linalg.norm(L / eps**2 - Om_h, "fro") / np.linalg.norm(Om_h, "fro"))

    # General non-horizontal case
    dV, dW = Vh - Uh, Wh - Uh
    Om_gen = solve_sylvester(G, G, dV.T @ dW - dW.T @ dV)
    errs_gen = {}
    for eps in [1e-2, 1e-3, 1e-4]:
        H = (
            proc(X + eps * U, X + eps * V)
            @ proc(X + eps * V, X + eps * W)
            @ proc(X + eps * W, X + eps * U)
        )
        L = np.real(logm(H))
        errs_gen[f"{eps:.0e}"] = float(np.linalg.norm(L / eps**2 - Om_gen, "fro") / np.linalg.norm(Om_gen, "fro"))

    # Non-simple singular values (2, 2, 2, 0.5, 0.5)
    Q0, _ = np.linalg.qr(rng.standard_normal((n, d)))
    X_deg = Q0 @ np.diag([2.0, 2.0, 2.0, 0.5, 0.5])
    G_deg = X_deg.T @ X_deg
    Uh_d, Vh_d, Wh_d = horiz_proj(X_deg, U), horiz_proj(X_deg, V), horiz_proj(X_deg, W)
    Om_deg = solve_sylvester(G_deg, G_deg, (Vh_d - Uh_d).T @ (Wh_d - Uh_d) - (Wh_d - Uh_d).T @ (Vh_d - Uh_d))
    errs_deg = {}
    for eps in [1e-2, 1e-3, 1e-4]:
        H = (
            proc(X_deg + eps * U, X_deg + eps * V)
            @ proc(X_deg + eps * V, X_deg + eps * W)
            @ proc(X_deg + eps * W, X_deg + eps * U)
        )
        L = np.real(logm(H))
        errs_deg[f"{eps:.0e}"] = float(np.linalg.norm(L / eps**2 - Om_deg, "fro") / np.linalg.norm(Om_deg, "fro"))

    cert["A1_curvature_rel_errors"] = {
        "horizontal": errs_h,
        "non_horizontal": errs_gen,
        "non_simple_sv": errs_deg,
    }

    # --- (A2) Non-asymptotic Sylvester-Lyapunov bound ---
    max_ratio_tight = 0.0
    max_ratio_dp = 0.0
    tested_a2 = 0
    det_neg_with_pos_Ms = 0
    for _ in range(300):
        d_t = int(rng.integers(2, 6))
        n_t = d_t + int(rng.integers(2, 8))
        XA = rng.standard_normal((n_t, d_t))
        scale = float(10.0 ** rng.uniform(-2.0, -0.5))
        XB = XA + scale * rng.standard_normal((n_t, d_t))
        XC = XA + scale * rng.standard_normal((n_t, d_t))
        R_BA = proc(XB, XA)
        R_CA = proc(XC, XA)
        dB = XB @ R_BA - XA
        dC = XC @ R_CA - XA
        M = (XA + dB).T @ (XA + dC)
        Ms = 0.5 * (M + M.T)
        lam_min = float(np.linalg.eigvalsh(Ms)[0])
        if lam_min <= 1e-6:
            continue
        tested_a2 += 1
        H = proc(XA, XB) @ proc(XB, XC) @ proc(XC, XA)
        if np.linalg.det(H) < 0:
            det_neg_with_pos_Ms += 1
        lhs = float(np.linalg.norm(H - np.eye(d_t), "fro"))
        K2 = dB.T @ dC - dC.T @ dB
        rhs_tight = float(np.linalg.norm(K2, "fro")) / (2.0 * lam_min)
        rhs_dp = math.sqrt(dP2(XA, XB) * dP2(XA, XC)) / lam_min
        if rhs_tight > 1e-14:
            max_ratio_tight = max(max_ratio_tight, lhs / rhs_tight)
            max_ratio_dp = max(max_ratio_dp, lhs / rhs_dp)

    cert["A2_nonasymptotic"] = {
        "tested": tested_a2,
        "max_ratio_tight": max_ratio_tight,
        "max_ratio_dp": max_ratio_dp,
        "det_neg_with_pos_Ms": det_neg_with_pos_Ms,
    }

    # --- (A3) Power-law spectral-tail blowup ---
    d_pl, n_pl = 10, 40
    Q_pl, _ = np.linalg.qr(rng.standard_normal((n_pl, d_pl)))
    V_pl = rng.standard_normal((n_pl, d_pl))
    W_pl = rng.standard_normal((n_pl, d_pl))
    # Project V_pl, W_pl orthogonal to col(Q_pl) so they are horizontal for ALL diagonal spectra!
    V_pl = V_pl - Q_pl @ (Q_pl.T @ V_pl)
    W_pl = W_pl - Q_pl @ (Q_pl.T @ W_pl)
    pl_norms = {}
    for alpha in [0.0, 0.5, 1.0, 2.0]:
        sig = np.arange(1, d_pl + 1, dtype=float) ** (-alpha)
        X_pl = Q_pl @ np.diag(sig)
        G_pl = np.diag(sig**2)
        Om_pl = solve_sylvester(G_pl, G_pl, V_pl.T @ W_pl - W_pl.T @ V_pl)
        top3 = np.linalg.norm(Om_pl[:3, :3], "fro")
        full = np.linalg.norm(Om_pl, "fro")
        pl_norms[f"alpha={alpha}"] = {
            "full_omega_norm": float(full),
            "top3_omega_norm": float(top3),
            "ratio_full_to_top3": float(full / top3),
        }
    cert["A3_power_law_blowup"] = pl_norms

    # --- (A4) Linearized N-model coboundary synchronization on K_5 ---
    m_v = 5
    edges = [(i, j) for i in range(m_v) for j in range(i + 1, m_v)]
    faces = [(i, j, k) for i in range(m_v) for j in range(i + 1, m_v) for k in range(j + 1, m_v)]
    edge_idx = {e: idx for idx, e in enumerate(edges)}
    B0 = np.zeros((len(edges), m_v))
    for idx, (i, j) in enumerate(edges):
        B0[idx, i] = -1.0
        B0[idx, j] = 1.0
    B1 = np.zeros((len(faces), len(edges)))
    for fidx, (i, j, k) in enumerate(faces):
        B1[fidx, edge_idx[(i, j)]] = 1.0
        B1[fidx, edge_idx[(j, k)]] = 1.0
        B1[fidx, edge_idx[(i, k)]] = -1.0
    L_up = B1.T @ B1
    L_down = B0 @ B0.T
    evals_up = np.linalg.eigvalsh(L_up)
    lam1_up = float(evals_up[evals_up > 1e-10][0])
    # Random so(4) 1-cochain A
    d_c = 4
    A_vec = np.zeros((len(edges), d_c * d_c))
    for idx in range(len(edges)):
        M = rng.standard_normal((d_c, d_c))
        M = 0.5 * (M - M.T)
        A_vec[idx] = M.ravel()
    # Project A_vec onto ker(B0^T) = (im B0)^perp
    P_im = B0 @ np.linalg.pinv(B0)
    A_perp = A_vec - P_im @ A_vec
    lhs_a4 = float(np.sum(A_perp**2))
    rhs_a4 = float(np.sum((B1 @ A_vec) ** 2)) / lam1_up
    # Also verify the repaired gauged perturbation coboundary expansion in prop:coboundary-sync
    X0 = rng.standard_normal((16, d_c))
    G0 = X0.T @ X0
    Qs_p = [polar(rng.standard_normal((d_c, d_c)))[0] for _ in range(3)]
    Es_p = [rng.standard_normal((16, d_c)) for _ in range(3)]
    Oms_p = [
        solve_sylvester(G0, G0, X0.T @ (Es_p[v] @ Qs_p[v].T) - (Es_p[v] @ Qs_p[v].T).T @ X0)
        for v in range(3)
    ]
    Es_h = [horiz_proj(X0, Es_p[v] @ Qs_p[v].T) @ Qs_p[v] for v in range(3)]
    gauged_errs = {}
    horiz_errs = {}
    for eps in [1e-2, 1e-3, 1e-4]:
        # General non-horizontal E_v with first-order gauge Qhat_v = exp(eps * Om_v) Q_v
        Xvs = [X0 @ Qs_p[v] + eps * Es_p[v] for v in range(3)]
        Qhats = [expm(eps * Oms_p[v]) @ Qs_p[v] for v in range(3)]
        R01, R12, R20 = proc(Xvs[0], Xvs[1]), proc(Xvs[1], Xvs[2]), proc(Xvs[2], Xvs[0])
        A01 = np.real(logm(Qhats[0] @ R01 @ Qhats[1].T))
        A12 = np.real(logm(Qhats[1] @ R12 @ Qhats[2].T))
        A20 = np.real(logm(Qhats[2] @ R20 @ Qhats[0].T))
        d1A = A01 + A12 + A20
        logH = np.real(logm(Qs_p[0] @ (R01 @ R12 @ R20) @ Qs_p[0].T))
        gauged_errs[f"{eps:.0e}"] = float(np.linalg.norm(d1A - logH, "fro") / (eps**2))
        # Horizontal E_v Q_v^T (no gauge needed, O(eps^4) error)
        Xvs_h = [X0 @ Qs_p[v] + eps * Es_h[v] for v in range(3)]
        R01h, R12h, R20h = proc(Xvs_h[0], Xvs_h[1]), proc(Xvs_h[1], Xvs_h[2]), proc(Xvs_h[2], Xvs_h[0])
        A01h = np.real(logm(Qs_p[0] @ R01h @ Qs_p[1].T))
        A12h = np.real(logm(Qs_p[1] @ R12h @ Qs_p[2].T))
        A20h = np.real(logm(Qs_p[2] @ R20h @ Qs_p[0].T))
        d1Ah = A01h + A12h + A20h
        logHh = np.real(logm(Qs_p[0] @ (R01h @ R12h @ R20h) @ Qs_p[0].T))
        horiz_errs[f"{eps:.0e}"] = float(np.linalg.norm(d1Ah - logHh, "fro") / (eps**2))

    cert["A4_coboundary_sync_K5"] = {
        "lambda1_up": lam1_up,
        "A_perp_sq": lhs_a4,
        "bound_rhs": rhs_a4,
        "ratio": lhs_a4 / rhs_a4,
        "gauged_coboundary_rel_Oeps": gauged_errs,
        "horiz_coboundary_rel_Oeps2": horiz_errs,
    }

    # --- (B1) GL(d)^3-invariance and Grassmannian rank bound ---
    n_b, d_b = 40, 6
    max_spec_diff = 0.0
    rank_checks = {}
    for D_b in range(d_b, d_b + 5):
        Z = rng.standard_normal((n_b, D_b)) @ np.diag(np.arange(1, D_b + 1, dtype=float) ** (-0.7))
        Xs = [Z @ rng.standard_normal((D_b, d_b)) for _ in range(4)]
        Xts = [whiten(Xm) for Xm in Xs]
        H3 = proc(Xts[0], Xts[1]) @ proc(Xts[1], Xts[2]) @ proc(Xts[2], Xts[0])
        H4 = proc(Xts[0], Xts[1]) @ proc(Xts[1], Xts[2]) @ proc(Xts[2], Xts[3]) @ proc(Xts[3], Xts[0])
        r3 = int(np.sum(np.linalg.svd(H3 - np.eye(d_b), compute_uv=False) > 1e-10))
        r4 = int(np.sum(np.linalg.svd(H4 - np.eye(d_b), compute_uv=False) > 1e-10))
        rank_checks[f"D={D_b}"] = {
            "r3": r3,
            "bound3": min(d_b, 2 * (D_b - d_b)),
            "r4": r4,
            "bound4": min(d_b, 3 * (D_b - d_b)),
        }
        # GL(d)^3 invariance test
        Gs = [rng.standard_normal((d_b, d_b)) for _ in range(3)]
        Xts_g = [whiten(Xs[i] @ Gs[i]) for i in range(3)]
        H3_g = proc(Xts_g[0], Xts_g[1]) @ proc(Xts_g[1], Xts_g[2]) @ proc(Xts_g[2], Xts_g[0])
        ev1 = np.sort_complex(np.linalg.eigvals(H3))
        ev2 = np.sort_complex(np.linalg.eigvals(H3_g))
        max_spec_diff = max(max_spec_diff, float(np.linalg.norm(ev1 - ev2)))

    cert["B1_grassmann"] = {
        "max_GLd3_spec_diff": max_spec_diff,
        "rank_checks": rank_checks,
    }

    # --- (B2) Exact sharpness of min(d, 2(D-d)) for 1 <= d <= 6, d <= D <= d+4 ---
    # Building blocks:
    #   block_2_3: d=2, D=3 with normals (1,0,0), (1,1,0)/sqrt2, (1,0,1)/sqrt2 -> det=+1, rank=2
    #   block_1_2: d=1, D=2 with lines at 0, pi/3, 2pi/3 -> det=-1, rank=1
    #   block_1_1: d=1, D=1 trivial -> rank=0
    def block_2_3():
        normals = [
            np.array([1.0, 0.0, 0.0]),
            np.array([1.0, 1.0, 0.0]) / math.sqrt(2),
            np.array([1.0, 0.0, 1.0]) / math.sqrt(2),
        ]
        frames = []
        for nv in normals:
            # orthonormal basis of nv^perp in R^3
            u = np.array([0.0, 1.0, 0.0]) if abs(nv[0]) > 0.5 else np.array([1.0, 0.0, 0.0])
            u = u - (u @ nv) * nv
            u /= np.linalg.norm(u)
            v = np.cross(nv, u)
            frames.append(np.column_stack([u, v]))
        return frames

    def block_1_2():
        return [
            np.array([[math.cos(k * math.pi / 3.0)], [math.sin(k * math.pi / 3.0)]])
            for k in range(3)
        ]

    b23 = block_2_3()
    b12 = block_1_2()
    sharp_failures = 0
    sharp_tested = 0
    for d_s in range(1, 7):
        for D_s in range(d_s, d_s + 5):
            k_cod = D_s - d_s
            target = min(d_s, 2 * k_cod)
            # Assemble direct sum of n23 copies of (2,3), n12 copies of (1,2), n11 copies of (1,1),
            # plus extra zero rows to reach D_s.
            n23 = target // 2
            n12 = target % 2
            n11 = d_s - 2 * n23 - n12
            D_used = 3 * n23 + 2 * n12 + n11
            assert D_used <= D_s, f"D_used={D_used} > D_s={D_s}"
            frames = [np.zeros((D_s, d_s)) for _ in range(3)]
            r_off, c_off = 0, 0
            for _ in range(n23):
                for j in range(3):
                    frames[j][r_off : r_off + 3, c_off : c_off + 2] = b23[j]
                r_off += 3
                c_off += 2
            for _ in range(n12):
                for j in range(3):
                    frames[j][r_off : r_off + 2, c_off : c_off + 1] = b12[j]
                r_off += 2
                c_off += 1
            for _ in range(n11):
                for j in range(3):
                    frames[j][r_off, c_off] = 1.0
                r_off += 1
                c_off += 1
            H = proc(frames[0], frames[1]) @ proc(frames[1], frames[2]) @ proc(frames[2], frames[0])
            rk = int(np.sum(np.linalg.svd(H - np.eye(d_s), compute_uv=False) > 1e-10))
            sharp_tested += 1
            if rk != target:
                sharp_failures += 1
    cert["B2_rank_sharpness"] = {"tested": sharp_tested, "failures": sharp_failures}

    # --- (B3) Exact D = d+1 codimension-1 dichotomy (Girard spherical excess vs reflection) ---
    d_c1 = 5
    D_c1 = d_c1 + 1
    max_angle_err = 0.0
    neg_det_ranks = set()
    for trial in range(40):
        # 3 random unit normals in R^3 embedded in R^{d+1}
        ns = []
        for _ in range(3):
            v = rng.standard_normal(3)
            v /= np.linalg.norm(v)
            ns.append(v)
        sign_prod = float((ns[0] @ ns[1]) * (ns[1] @ ns[2]) * (ns[2] @ ns[0]))
        if abs(sign_prod) < 1e-3:
            continue
        # Embed normals in R^{d+1}
        Xs = []
        for nv in ns:
            nv_full = np.zeros(D_c1)
            nv_full[:3] = nv
            # orthonormal basis of nv_full^perp
            Q, _ = np.linalg.qr(np.column_stack([nv_full, rng.standard_normal((D_c1, d_c1))]))
            Xs.append(Q[:, 1:])
        H = proc(Xs[0], Xs[1]) @ proc(Xs[1], Xs[2]) @ proc(Xs[2], Xs[0])
        detH = float(np.linalg.det(H))
        rk = int(np.sum(np.linalg.svd(H - np.eye(d_c1), compute_uv=False) > 1e-10))
        if sign_prod > 0:
            # Make all pairwise dot products positive by flipping signs of normals if needed
            nA, nB, nC = ns[0].copy(), ns[1].copy(), ns[2].copy()
            if nA @ nB < 0:
                nB = -nB
            if nA @ nC < 0:
                nC = -nC
            area = spherical_excess(nA, nB, nC)
            # Eigenangles of H
            evals = np.linalg.eigvals(H)
            angles = sorted([abs(math.atan2(z.imag, z.real)) for z in evals])
            max_angle_err = max(max_angle_err, abs(angles[-1] - area))
        else:
            neg_det_ranks.add((round(detH), rk))
    cert["B3_codim1_dichotomy"] = {
        "max_girard_angle_err": max_angle_err,
        "neg_det_det_rank_pairs": sorted([list(p) for p in neg_det_ranks]),
    }

    # --- (C1) Sharp Z/2-holonomy threshold (random trials + Mobius m-gon equality) ---
    c1_violations_dp = 0
    c1_violations_cka = 0
    c1_neg_tested = 0
    for m_c in [3, 4, 5]:
        dp_thresh = 2.0 * m_c * (1.0 - math.cos(math.pi / m_c))
        for d_c in [2, 3, 4]:
            n_c = d_c + 2
            cka_thresh = 1.0 - (math.sin(math.pi / m_c) ** 2) / d_c
            for _ in range(150):
                Xs = [whiten(rng.standard_normal((n_c, d_c))) for _ in range(m_c)]
                H = np.eye(d_c)
                ok = True
                for k in range(m_c):
                    M = Xs[k].T @ Xs[(k + 1) % m_c]
                    if abs(np.linalg.det(M)) < 1e-10:
                        ok = False
                        break
                    H = H @ proc(Xs[k], Xs[(k + 1) % m_c])
                if not ok or np.linalg.det(H) > 0:
                    continue
                c1_neg_tested += 1
                s_dp = sum(dP2(Xs[k], Xs[(k + 1) % m_c]) for k in range(m_c))
                m_cka = min(cka_uncentered(Xs[k], Xs[(k + 1) % m_c]) for k in range(m_c))
                if s_dp < dp_thresh - 1e-9:
                    c1_violations_dp += 1
                if m_cka > cka_thresh + 1e-9:
                    c1_violations_cka += 1

    # Equality check on regular Mobius m-gon (uncentered n=d+1 and centered n=d+2)
    max_eq_dp_err = 0.0
    max_eq_cka_err = 0.0
    for m_c in [3, 4, 5, 6]:
        dp_thresh = 2.0 * m_c * (1.0 - math.cos(math.pi / m_c))
        for d_c in [1, 2, 3, 4, 5]:
            cka_thresh = 1.0 - (math.sin(math.pi / m_c) ** 2) / d_c
            for centered in [False, True]:
                n_c = d_c + 2 if centered else d_c + 1
                if centered:
                    # Orthonormal basis of 1^perp in R^{n_c}
                    ones = np.ones((n_c, 1)) / math.sqrt(n_c)
                    Q_perp, _ = np.linalg.qr(np.hstack([ones, rng.standard_normal((n_c, d_c + 1))]))
                    B = Q_perp[:, 1:]  # n_c x (d_c + 1), columns orthogonal to 1
                else:
                    B = np.eye(n_c)
                Xs = []
                for k in range(m_c):
                    ang = k * math.pi / m_c
                    w = math.cos(ang) * B[:, d_c - 1] + math.sin(ang) * B[:, d_c]
                    cols = [B[:, r] for r in range(d_c - 1)] + [w]
                    Xs.append(np.column_stack(cols))
                H = np.eye(d_c)
                for k in range(m_c):
                    H = H @ proc(Xs[k], Xs[(k + 1) % m_c])
                assert np.linalg.det(H) < -0.5
                s_dp = sum(dP2(Xs[k], Xs[(k + 1) % m_c]) for k in range(m_c))
                m_cka = min(cka_uncentered(Xs[k], Xs[(k + 1) % m_c]) for k in range(m_c))
                max_eq_dp_err = max(max_eq_dp_err, abs(s_dp - dp_thresh))
                max_eq_cka_err = max(max_eq_cka_err, abs(m_cka - cka_thresh))

    cert["C1_z2_threshold"] = {
        "random_neg_det_tested": c1_neg_tested,
        "dp_violations": c1_violations_dp,
        "cka_violations": c1_violations_cka,
        "max_mobius_eq_dp_err": max_eq_dp_err,
        "max_mobius_eq_cka_err": max_eq_cka_err,
    }

    # --- (C2) Unwhitened sigma_d-weighted inequality & det(H)=det(H~) ---
    min_weighted_ratio = float("inf")
    det_mismatches = 0
    for _ in range(1000):
        d_u = int(rng.integers(1, 6))
        n_u = d_u + int(rng.integers(1, 5))
        A = rng.standard_normal((n_u, d_u)) @ np.diag(10.0 ** rng.uniform(-2.0, 0.0, d_u))
        B = rng.standard_normal((n_u, d_u)) @ np.diag(10.0 ** rng.uniform(-2.0, 0.0, d_u))
        At, Bt = whiten(A), whiten(B)
        sA = float(np.linalg.svd(A, compute_uv=False)[-1])
        sB = float(np.linalg.svd(B, compute_uv=False)[-1])
        dw = dP2(At, Bt)
        if dw > 1e-10:
            ratio = dP2(A, B) / (0.5 * (sA**2 + sB**2) * dw)
            min_weighted_ratio = min(min_weighted_ratio, ratio)
        if abs(np.linalg.det(A.T @ B)) > 1e-12:
            if np.sign(np.linalg.det(proc(A, B))) != np.sign(np.linalg.det(proc(At, Bt))):
                det_mismatches += 1
    # Anisotropy catastrophe equality check at eps = 1e-3, d = 3, m = 3
    eps_cat = 1e-3
    Xs_cat = []
    for k in range(3):
        ang = k * math.pi / 3.0
        X = np.zeros((4, 3))
        X[0, 0] = 1.0
        X[1, 1] = 1.0
        X[2, 2] = eps_cat * math.cos(ang)
        X[3, 2] = eps_cat * math.sin(ang)
        Xs_cat.append(X)
    H_cat = proc(Xs_cat[0], Xs_cat[1]) @ proc(Xs_cat[1], Xs_cat[2]) @ proc(Xs_cat[2], Xs_cat[0])
    s_dp_cat = sum(dP2(Xs_cat[k], Xs_cat[(k + 1) % 3]) for k in range(3))
    min_cka_cat = min(cka_uncentered(Xs_cat[k], Xs_cat[(k + 1) % 3]) for k in range(3))
    cert["C2_unwhitened_weighted"] = {
        "min_weighted_ratio": min_weighted_ratio,
        "det_mismatches": det_mismatches,
        "catastrophe_det": float(np.linalg.det(H_cat)),
        "catastrophe_sum_dp2": s_dp_cat,
        "catastrophe_weighted_bound": 3.0 * eps_cat**2,
        "catastrophe_1_minus_min_cka": 1.0 - min_cka_cat,
    }

    # --- (C3) Platonic holonomy excess ---
    max_rho_d1 = 0.0
    for _ in range(2000):
        x1, x2, x3 = rng.standard_normal(5), rng.standard_normal(5), rng.standard_normal(5)
        S = dP2(x1[:, None], x2[:, None]) + dP2(x2[:, None], x3[:, None]) + dP2(x3[:, None], x1[:, None])
        if S < 1e-10:
            continue
        best_norm2 = max(
            float(np.sum((x1 + s2 * x2 + s3 * x3) ** 2)) for s2 in (-1.0, 1.0) for s3 in (-1.0, 1.0)
        )
        E_gpa = 3.0 * float(np.sum(x1**2) + np.sum(x2**2) + np.sum(x3**2)) - best_norm2
        max_rho_d1 = max(max_rho_d1, E_gpa / S)

    mobius_gpa = {}
    for m_g in [3, 4, 5]:
        c_g = math.cos(math.pi / m_g)
        pred_E = 2.0 * m_g * (1.0 - c_g) + 4.0 * c_g
        for d_g in [1, 2, 3]:
            n_g = d_g + 1
            Xs = []
            for k in range(m_g):
                X = np.zeros((n_g, d_g))
                for r in range(d_g - 1):
                    X[r, r] = 1.0
                ang = k * math.pi / m_g
                X[d_g - 1, d_g - 1] = math.cos(ang)
                X[d_g, d_g - 1] = math.sin(ang)
                Xs.append(X)
            best_E = float("inf")
            for _ in range(15):
                Qs = [np.eye(d_g)] + [polar(rng.standard_normal((d_g, d_g)))[0] for _ in range(m_g - 1)]
                for _it in range(60):
                    for k in range(1, m_g):
                        M = Xs[k].T @ (Xs[(k - 1) % m_g] @ Qs[(k - 1) % m_g] + Xs[(k + 1) % m_g] @ Qs[(k + 1) % m_g])
                        Qs[k] = polar(M)[0]
                E = sum(float(np.sum((Xs[k] @ Qs[k] - Xs[(k + 1) % m_g] @ Qs[(k + 1) % m_g]) ** 2)) for k in range(m_g))
                best_E = min(best_E, E)
            mobius_gpa[f"m={m_g},d={d_g}"] = {"E_gpa": best_E, "pred": pred_E, "diff": abs(best_E - pred_E)}

    cert["C3_platonic_excess"] = {
        "max_rho_d1": max_rho_d1,
        "mobius_gpa": mobius_gpa,
    }
    return cert


def check_certificate(path: str) -> None:
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    # A1
    for mode, errs in cert["A1_curvature_rel_errors"].items():
        assert errs["1e-04"] < 5e-4, f"A1 {mode} failed: {errs}"
        assert errs["1e-04"] < 0.15 * errs["1e-03"], f"A1 {mode} not O(eps): {errs}"
    # A2
    a2 = cert["A2_nonasymptotic"]
    assert a2["tested"] >= 100
    assert a2["max_ratio_tight"] <= 1.0 + 1e-12
    assert a2["max_ratio_dp"] <= 1.0 + 1e-12
    assert a2["det_neg_with_pos_Ms"] == 0
    # A3
    a3 = cert["A3_power_law_blowup"]
    assert a3["alpha=2.0"]["ratio_full_to_top3"] > 50.0
    # A4
    a4 = cert["A4_coboundary_sync_K5"]
    assert abs(a4["lambda1_up"] - 5.0) < 1e-10
    assert a4["ratio"] <= 1.0 + 1e-12
    assert a4["gauged_coboundary_rel_Oeps"]["1e-04"] < 5e-3
    assert a4["gauged_coboundary_rel_Oeps"]["1e-04"] < 0.15 * a4["gauged_coboundary_rel_Oeps"]["1e-03"]
    assert a4["horiz_coboundary_rel_Oeps2"]["1e-04"] < 1e-6
    # B1
    b1 = cert["B1_grassmann"]
    assert b1["max_GLd3_spec_diff"] < 1e-12
    for row in b1["rank_checks"].values():
        assert row["r3"] <= row["bound3"]
        assert row["r4"] <= row["bound4"]
    # B2
    assert cert["B2_rank_sharpness"]["failures"] == 0
    assert cert["B2_rank_sharpness"]["tested"] == 30
    # B3
    b3 = cert["B3_codim1_dichotomy"]
    assert b3["max_girard_angle_err"] < 1e-12
    assert b3["neg_det_det_rank_pairs"] == [[-1, 1]]
    # C1
    c1 = cert["C1_z2_threshold"]
    assert c1["random_neg_det_tested"] >= 50
    assert c1["dp_violations"] == 0
    assert c1["cka_violations"] == 0
    assert c1["max_mobius_eq_dp_err"] < 1e-12
    assert c1["max_mobius_eq_cka_err"] < 1e-12
    # C2
    c2 = cert["C2_unwhitened_weighted"]
    assert c2["min_weighted_ratio"] >= 1.0 - 1e-12
    assert c2["det_mismatches"] == 0
    assert c2["catastrophe_det"] < -0.5
    assert abs(c2["catastrophe_sum_dp2"] - c2["catastrophe_weighted_bound"]) < 1e-12
    assert c2["catastrophe_1_minus_min_cka"] < 1e-11
    # C3
    c3 = cert["C3_platonic_excess"]
    assert c3["max_rho_d1"] <= 5.0 / 3.0 + 1e-12
    for row in c3["mobius_gpa"].values():
        assert row["diff"] < 1e-10

    print("CHECK PASSED")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--check", type=str, default=None)
    args = ap.parse_args()
    if args.check:
        check_certificate(args.check)
        return
    cert = run_all(args.seed)
    print(json.dumps(cert, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
