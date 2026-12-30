"""
verify_sn_cka.py -- Exact algebraic and permutation verification for the chapter.

Verifies:
  1. Exact S_n-isotypic decomposition Sym^2(1^perp) = V_[n] (+) V_[n-1,1] (+) V_[n-2,2],
     orthogonality, Pearson-correlation identity for V_[n-1,1], Song unbiased HSIC identity
     for V_[n-2,2], and exact S_n-null mean and variance over all n! permutations for n=3..7.
  2. Star-tree / orthocentric-simplex null cone ker(P_{Z_n}), including both non-obtuse
     (w_i >= 0) and obtuse/degenerate (w = (-1, 3, 3, 3) at n=4) PSD witnesses, plus exact
     private diagonal noise invariance.
  3. Dual antipodal (-1) catastrophes for n=4, 5, 6, 8, 10:
     (a) Exact metric catastrophe X_eps, Y_eps (closed-form CKA, NBS, uCKA = -1);
     (b) Simultaneous tie-free metric + ordinal exact (-1) catastrophe;
     (c) Tie-free Schoenberg-snowflake (d_Y = d_X^alpha) ordinal (-1) catastrophe.
  4. Pareto family: CKA_0 variance-inflation law over S_6 and [n-1,1]-vs-[n-2,2] channel
     separation (uCKA = 0 identically, CKA_0 = 1 - O(eps^2)).
  5. Third moment: All 8 injective 3-edge multigraph sums on Z_6, exact S_n 3rd-moment
     formula for n=4, 5, 6, 7 (all n! permutations), and non-negative self-skewness.
  6. Spherical barrier: Spherical monotone positivity barrier (random centered-spherical clouds)
     and general-n (n=4, 5, 6, 8, 10) tie-free negative CKA_cal construction matching exact
     closed-form formula.

Replay command (from verification/):
  uv run --with numpy python3 verify_sn_cka.py --seed 2026
Fast certificate check:
  python3 verify_sn_cka.py --check verify_sn_cka.txt
"""
import argparse
import itertools
import json
import math
import sys


def run_all(seed: int) -> dict:
    import numpy as np

    rng = np.random.default_rng(seed)

    def center(G):
        n = G.shape[0]
        H = np.eye(n) - np.ones((n, n)) / n
        return H @ G @ H

    def proj_isotypic(K):
        n = K.shape[0]
        H = np.eye(n) - np.ones((n, n)) / n
        P0 = (np.trace(K) / (n - 1)) * H
        if n == 2:
            return P0, np.zeros_like(K), np.zeros_like(K)
        d = np.diag(K) - (np.trace(K) / n)
        P1 = (n / (n - 2)) * (H @ np.diag(d) @ H)
        P2 = K - P0 - P1
        return P0, P1, P2

    def hsic_song(G1, G2):
        n = G1.shape[0]
        K1 = G1.copy()
        np.fill_diagonal(K1, 0.0)
        K2 = G2.copy()
        np.fill_diagonal(K2, 0.0)
        s1, s2 = K1.sum(), K2.sum()
        r1, r2 = K1.sum(axis=1), K2.sum(axis=1)
        return float((np.sum(K1 * K2) + s1 * s2 / ((n - 1) * (n - 2)) - 2.0 / (n - 2) * (r1 @ r2)) / (n * (n - 3)))

    def ucka(G1, G2):
        return hsic_song(G1, G2) / math.sqrt(hsic_song(G1, G1) * hsic_song(G2, G2))

    def cka_biased(G1, G2):
        K1, K2 = center(G1), center(G2)
        return float(np.sum(K1 * K2) / (np.linalg.norm(K1) * np.linalg.norm(K2)))

    def nbs(G1, G2):
        K1, K2 = center(G1), center(G2)
        rho1 = K1 / np.trace(K1)
        rho2 = K2 / np.trace(K2)
        e1, u1 = np.linalg.eigh(rho1)
        e2, u2 = np.linalg.eigh(rho2)
        s1 = (u1 * np.sqrt(np.maximum(e1, 0.0))) @ u1.T
        s2 = (u2 * np.sqrt(np.maximum(e2, 0.0))) @ u2.T
        return float(np.sum(np.linalg.svd(s1 @ s2, compute_uv=False)))

    cert = {"seed": seed, "part_A": {}, "part_B": {}, "part_C": {}, "push1": {}, "push2": {}, "push3": {}}

    # === PART A: Exact S_n decomposition, Pearson identity, Song HSIC, exact S_n moments (n=3..7) ===
    for n in [3, 4, 5, 6, 7]:
        X = rng.normal(size=(n, n + 2))
        Y = rng.normal(size=(n, n + 2))
        GA, GB = X @ X.T, Y @ Y.T
        KA, KB = center(GA), center(GB)
        A0, A1, A2 = proj_isotypic(KA)
        B0, B1, B2 = proj_isotypic(KB)

        nA2_sq = float(np.sum(KA ** 2))
        ortho_err = max(
            abs(float(np.sum(A0 * A1))),
            abs(float(np.sum(A0 * A2))),
            abs(float(np.sum(A1 * A2))),
        ) / nA2_sq
        dA = np.diag(KA) - np.mean(np.diag(KA))
        dB = np.diag(KB) - np.mean(np.diag(KB))
        pearson = float((dA @ dB) / (np.linalg.norm(dA) * np.linalg.norm(dB)))
        cka1 = float(np.sum(A1 * B1) / (np.linalg.norm(A1) * np.linalg.norm(B1)))
        pearson_err = abs(pearson - cka1)

        if n >= 4:
            hsic_err = abs(hsic_song(GA, GB) - float(np.sum(A2 * B2)) / (n * (n - 3)))
        else:
            hsic_err = float(np.linalg.norm(A2))

        nA, nB = float(np.linalg.norm(KA)), float(np.linalg.norm(KB))
        nA2, nB2 = (float(np.linalg.norm(A2)), float(np.linalg.norm(B2))) if n >= 4 else (1.0, 1.0)

        sum1 = sum2 = 0.0
        u_sum1 = u_sum2 = 0.0
        cnt = 0
        for p in itertools.permutations(range(n)):
            idx = list(p)
            KBp = KB[np.ix_(idx, idx)]
            v = float(np.sum(KA * KBp)) / (nA * nB)
            sum1 += v
            sum2 += v * v
            if n >= 4:
                B2p = B2[np.ix_(idx, idx)]
                u = float(np.sum(A2 * B2p)) / (nA2 * nB2)
                u_sum1 += u
                u_sum2 += u * u
            cnt += 1
        mean_emp = sum1 / cnt
        var_emp = sum2 / cnt - mean_emp * mean_emp

        rA = float(np.trace(KA) ** 2 / np.sum(KA ** 2))
        rB = float(np.trace(KB) ** 2 / np.sum(KB ** 2))
        w1A = float(np.sum(A1 ** 2) / np.sum(KA ** 2))
        w1B = float(np.sum(B1 ** 2) / np.sum(KB ** 2))
        w2A = float(np.sum(A2 ** 2) / np.sum(KA ** 2))
        w2B = float(np.sum(B2 ** 2) / np.sum(KB ** 2))
        mean_thy = math.sqrt(rA * rB) / (n - 1)
        var_thy = w1A * w1B / (n - 1) + (2.0 * w2A * w2B / (n * (n - 3)) if n >= 4 else 0.0)

        entry = {
            "n_perms": cnt,
            "ortho_err": ortho_err,
            "pearson_err": pearson_err,
            "hsic_err": hsic_err,
            "mean_err": abs(mean_emp - mean_thy),
            "var_err": abs(var_emp - var_thy),
        }
        if n >= 4:
            u_mean = u_sum1 / cnt
            u_var = u_sum2 / cnt - u_mean * u_mean
            entry["ucka_mean_err"] = abs(u_mean)
            entry["ucka_var_err"] = abs(u_var - 2.0 / (n * (n - 3)))
        cert["part_A"][f"n={n}"] = entry

    # === PART B: Null cone (non-obtuse star-tree, obtuse orthocentric simplex, private noise) ===
    w_star = np.array([1.0, 2.0, 5.0, 9.0, 14.0])
    K_star = center(np.diag(w_star))
    _, _, P2_star = proj_isotypic(K_star)

    w_obt = np.array([-1.0, 3.0, 3.0, 3.0])
    K_obt = center(np.diag(w_obt))
    _, _, P2_obt = proj_isotypic(K_obt)
    ev_obt = np.linalg.eigvalsh(K_obt)

    X6 = rng.normal(size=(6, 4))
    G6 = X6 @ X6.T
    D_noise = np.diag(rng.uniform(0.5, 5.0, size=6))
    _, _, P2_orig = proj_isotypic(center(G6))
    _, _, P2_noisy = proj_isotypic(center(G6 + D_noise))
    cert["part_B"] = {
        "star_tree_P2_norm": float(np.linalg.norm(P2_star)),
        "obtuse_n4_min_ev": float(ev_obt.min()),
        "obtuse_n4_P2_norm": float(np.linalg.norm(P2_obt)),
        "private_noise_diff": float(np.linalg.norm(P2_orig - P2_noisy)),
    }

    # Tangent-sphere refutation of Szekely-Rizzo (2014, p. 5)
    tangent_spheres = {}
    for n in [4, 5, 6, 8]:
        r = np.array([1.0 + 0.001 * (2 ** i) for i in range(n)])
        if n == 4:
            r = np.array([1.0, 2.0, 3.0, 4.0])
        kappa = 1.0 / r
        descartes_gap = float((kappa.sum()) ** 2 - (n - 2) * np.sum(kappa ** 2))
        A_dist = r[:, None] + r[None, :]
        np.fill_diagonal(A_dist, 0.0)
        K_ts = -0.5 * center(A_dist ** 2)
        ev_ts = np.sort(np.linalg.eigvalsh(K_ts))
        _, _, P2_dist = proj_isotypic(center(A_dist))
        tangent_spheres[f"n={n}"] = {
            "descartes_gap": descartes_gap,
            "min_ev_on_1perp": float(ev_ts[1]),
            "P2_dist_norm": float(np.linalg.norm(P2_dist)),
        }
    cert["part_B"]["tangent_spheres"] = tangent_spheres

    # Theorem B2: Sharp quantitative instability near orthocentric cone (n=5, t in [-1, -0.5, 0, 0.5, 1])
    n_b2 = 5
    w_b2 = np.array([2.0, 4.0, 8.0, 16.0, 32.0])
    K0_b2 = center(np.diag(w_b2))
    M_u = rng.normal(size=(n_b2, n_b2)); M_u = M_u + M_u.T
    M_v = rng.normal(size=(n_b2, n_b2)); M_v = M_v + M_v.T
    _, _, U_b2 = proj_isotypic(center(M_u))
    _, _, V_b2 = proj_isotypic(center(M_v))
    V_b2 = V_b2 - (np.sum(U_b2 * V_b2) / np.sum(U_b2 ** 2)) * U_b2
    U_b2 /= np.linalg.norm(U_b2); V_b2 /= np.linalg.norm(V_b2)
    eps_b2 = 1e-3
    KA_b2 = K0_b2 / np.linalg.norm(K0_b2) * math.sqrt(1.0 - eps_b2 ** 2) + eps_b2 * U_b2
    b2_res = {}
    for t_val in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        Wt = t_val * U_b2 + math.sqrt(max(0.0, 1.0 - t_val ** 2)) * V_b2
        KB_b2 = KA_b2 + eps_b2 * (Wt - U_b2)
        b2_res[f"t={t_val}"] = {
            "min_ev_perp": float(np.sort(np.linalg.eigvalsh(KB_b2))[1]),
            "frob_err": abs(float(np.linalg.norm(KB_b2 - KA_b2)) - eps_b2 * math.sqrt(2.0 * (1.0 - t_val))),
            "cka_err": abs(cka_biased(KA_b2, KB_b2) - (1.0 - (1.0 - t_val) * eps_b2 ** 2)),
            "ucka_err": abs(ucka(KA_b2, KB_b2) - t_val),
        }
    cert["part_B"]["instability_B2"] = b2_res

    # === PART C: Dual antipodal (-1) catastrophes ===
    metric_res = {}
    for n in [4, 5, 6, 10]:
        for eps in [1e-2, 1e-4]:
            xe = np.zeros(n); xe[0] = 1.0; xe[1] = -eps
            ye = np.zeros(n); ye[0] = 1.0; ye[1] = +eps
            Ke, Le = np.outer(xe, xe), np.outer(ye, ye)
            cka_num = cka_biased(Ke, Le)
            cka_thy = ((n - 1) ** 2 * (1 - eps ** 2) ** 2) / ((n - 1) ** 2 * (1 + eps ** 2) ** 2 - 4 * eps ** 2)
            nbs_num = nbs(Ke, Le)
            u_num = ucka(Ke, Le)
            metric_res[f"n={n}_eps={eps}"] = {
                "cka": cka_num,
                "cka_formula_err": abs(cka_num - cka_thy),
                "nbs_formula_err": abs(nbs_num - math.sqrt(cka_thy)),
                "ucka": u_num,
                "ucka_err": abs(u_num + 1.0),
            }
    cert["part_C"]["metric"] = metric_res

    ord_exact = {}
    ord_snow = {}
    for n in [4, 5, 6, 8, 10]:
        w = np.array([2.0 ** (i + 1) for i in range(n)])
        B = np.zeros((n, n))
        B[0, 3] = B[3, 0] = B[1, 2] = B[2, 1] = 1.0
        B[0, 1] = B[1, 0] = B[2, 3] = B[3, 2] = -1.0
        delta = 0.2
        KX = np.diag(w) - 0.5 * delta * B
        KY = np.diag(w) + 0.5 * delta * B
        DX = np.diag(KX)[:, None] + np.diag(KX)[None, :] - 2 * KX
        DY = np.diag(KY)[:, None] + np.diag(KY)[None, :] - 2 * KY
        iu = np.triu_indices(n, 1)
        same_ord = bool(np.array_equal(np.argsort(DX[iu]), np.argsort(DY[iu])))
        min_gap_X = float(np.min(np.diff(np.sort(DX[iu]))))
        min_gap_Y = float(np.min(np.diff(np.sort(DY[iu]))))
        u_val = ucka(KX, KY)
        ord_exact[f"n={n}"] = {
            "min_ev_X": float(np.linalg.eigvalsh(KX).min()),
            "min_ev_Y": float(np.linalg.eigvalsh(KY).min()),
            "same_strict_order": same_ord,
            "min_gap_X": min_gap_X,
            "min_gap_Y": min_gap_Y,
            "cka_biased": cka_biased(KX, KY),
            "ucka": u_val,
            "ucka_err": abs(u_val + 1.0),
        }

        # Schoenberg snowflake
        D0 = w[:, None] + w[None, :]
        np.fill_diagonal(D0, 0.0)
        mask = ~np.eye(n, dtype=bool)
        L0 = np.zeros((n, n))
        L0[mask] = 0.5 * np.log(D0[mask])
        _, _, P2L0 = proj_isotypic(center(L0))
        eps_s = 1e-4
        alpha_s = 1e-4
        KXs = np.diag(w) + 0.5 * eps_s * P2L0
        DXs = np.diag(KXs)[:, None] + np.diag(KXs)[None, :] - 2 * KXs
        DYs = np.zeros((n, n))
        DYs[mask] = DXs[mask] ** alpha_s
        KYs = -0.5 * center(DYs)
        same_ord_s = bool(np.array_equal(np.argsort(DXs[iu]), np.argsort(DYs[iu])))
        u_snow = ucka(KXs, KYs)
        ord_snow[f"n={n}"] = {
            "min_ev_X": float(np.linalg.eigvalsh(KXs).min()),
            "min_ev_Y_centered": float(np.linalg.eigvalsh(KYs).min()),
            "same_strict_order": same_ord_s,
            "min_gap_X": float(np.min(np.diff(np.sort(DXs[iu])))),
            "ucka": u_snow,
            "ucka_err_from_minus1": abs(u_snow + 1.0),
        }
    cert["part_C"]["ordinal_exact"] = ord_exact
    cert["part_C"]["ordinal_snowflake"] = ord_snow

    # === PUSH 1: CKA_0 variance-inflation law over S_6 & [n-1,1]-vs-[n-2,2] channel separation ===
    n = 6
    X = rng.normal(size=(n, 8)); Y = rng.normal(size=(n, 8))
    KA, KB = center(X @ X.T), center(Y @ Y.T)
    A0, A1, A2 = proj_isotypic(KA); B0, B1, B2 = proj_isotypic(KB)
    A_tl, B_tl = KA - A0, KB - B0
    nAtl, nBtl = float(np.linalg.norm(A_tl)), float(np.linalg.norm(B_tl))
    vals0 = []
    for p in itertools.permutations(range(n)):
        idx = list(p)
        vals0.append(float(np.sum(A_tl * B_tl[np.ix_(idx, idx)])) / (nAtl * nBtl))
    vals0 = np.array(vals0)
    tw1A = float(np.sum(A1 ** 2) / np.sum(A_tl ** 2))
    tw1B = float(np.sum(B1 ** 2) / np.sum(B_tl ** 2))
    tw2A = 1.0 - tw1A; tw2B = 1.0 - tw1B
    var0_thy = tw1A * tw1B / (n - 1) + 2.0 * tw2A * tw2B / (n * (n - 3))

    # Channel separation: shared norms w, orthogonal A2, B2 in Z_6
    w6 = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    M1 = rng.normal(size=(n, n)); M1 = M1 + M1.T
    M2 = rng.normal(size=(n, n)); M2 = M2 + M2.T
    _, _, Z1 = proj_isotypic(center(M1))
    _, _, Z2 = proj_isotypic(center(M2))
    Z2 = Z2 - (np.sum(Z1 * Z2) / np.sum(Z1 ** 2)) * Z1
    Z1 = Z1 / np.linalg.norm(Z1); Z2 = Z2 / np.linalg.norm(Z2)
    eps_sep = 1e-3
    GsepA = np.diag(w6) + eps_sep * Z1
    GsepB = np.diag(w6) + eps_sep * Z2
    KsepA, KsepB = center(GsepA), center(GsepB)
    sA0, _, _ = proj_isotypic(KsepA); sB0, _, _ = proj_isotypic(KsepB)
    cka0_sep = float(np.sum((KsepA - sA0) * (KsepB - sB0)) / (np.linalg.norm(KsepA - sA0) * np.linalg.norm(KsepB - sB0)))
    cert["push1"] = {
        "s6_cka0_mean_err": abs(float(vals0.mean())),
        "s6_cka0_var_err": abs(float(vals0.var()) - var0_thy),
        "sep_min_ev_A": float(np.linalg.eigvalsh(GsepA).min()),
        "sep_min_ev_B": float(np.linalg.eigvalsh(GsepB).min()),
        "sep_ucka": ucka(GsepA, GsepB),
        "sep_cka0": cka0_sep,
    }

    # === PUSH 2: All 8 injective 3-edge graph sums on Z_6 & exact 3rd moment for n=4..7 ===
    # Verify all 8 injective sums on a random A in Z_6
    M6 = rng.normal(size=(6, 6)); M6 = M6 + M6.T
    _, _, A6 = proj_isotypic(center(M6))
    E3 = float(np.sum(A6 ** 3))
    T3 = float(np.trace(A6 @ A6 @ A6))
    # Direct injective enumerations on n=6
    S_triple = sum(A6[i, j] ** 3 for i, j in itertools.permutations(range(6), 2))
    S_K3 = sum(A6[i, j] * A6[j, k] * A6[k, i] for i, j, k in itertools.permutations(range(6), 3))
    S_P3p = sum(A6[i, j] ** 2 * A6[j, k] for i, j, k in itertools.permutations(range(6), 3))
    S_K13 = sum(A6[i, j] * A6[i, k] * A6[i, l] for i, j, k, l in itertools.permutations(range(6), 4))
    S_P4 = sum(A6[i, j] * A6[j, k] * A6[k, l] for i, j, k, l in itertools.permutations(range(6), 4))
    S_K22K2 = sum(A6[i, j] ** 2 * A6[k, l] for i, j, k, l in itertools.permutations(range(6), 4))
    S_P3K2 = sum(A6[i, j] * A6[j, k] * A6[r, s] for i, j, k, r, s in itertools.permutations(range(6), 5))
    S_3K2 = sum(A6[i, j] * A6[k, l] * A6[r, s] for i, j, k, l, r, s in itertools.permutations(range(6), 6))
    graph_sum_errs = {
        "triple": abs(S_triple - E3),
        "K3": abs(S_K3 - T3),
        "P3plus": abs(S_P3p - (-E3)),
        "K13": abs(S_K13 - 2 * E3),
        "P4": abs(S_P4 - (E3 - T3)),
        "K22_K2": abs(S_K22K2 - 2 * E3),
        "P3_K2": abs(S_P3K2 - (-4 * E3 + 2 * T3)),
        "3K2": abs(S_3K2 - (16 * E3 - 8 * T3)),
    }

    def m3_formula(n, A, B):
        EA, TA = float(np.sum(A ** 3)), float(np.trace(A @ A @ A))
        EB, TB = float(np.sum(B ** 3)), float(np.trace(B @ B @ B))
        DA, DB = TA - 2 * EA, TB - 2 * EB
        d4 = n * (n - 1) * (n - 2) * (n - 3)
        cEE = 4 * (n ** 2 + 9 * n - 16) / d4
        cED = 8 * (2 * n - 3) / d4
        res = cEE * EA * EB + cED * (EA * DB + DA * EB)
        if n >= 6:
            d6 = d4 * (n - 4) * (n - 5)
            cDD = 8 * (n ** 3 - 9 * n ** 2 + 26 * n - 22) / d6
            res += cDD * DA * DB
        return res

    m3_checks = {}
    for n in [4, 5, 6, 7]:
        M1 = rng.normal(size=(n, n)); M1 = M1 + M1.T
        M2 = rng.normal(size=(n, n)); M2 = M2 + M2.T
        _, _, A = proj_isotypic(center(M1))
        _, _, B = proj_isotypic(center(M2))
        A = A / np.linalg.norm(A); B = B / np.linalg.norm(B)
        s_ab = 0.0; s_aa = 0.0; cnt = 0
        for p in itertools.permutations(range(n)):
            idx = list(p)
            s_ab += float(np.sum(A * B[np.ix_(idx, idx)])) ** 3
            s_aa += float(np.sum(A * A[np.ix_(idx, idx)])) ** 3
            cnt += 1
        emp_ab = s_ab / cnt; emp_aa = s_aa / cnt
        thy_ab = m3_formula(n, A, B); thy_aa = m3_formula(n, A, A)
        Delta_A = float(np.trace(A @ A @ A) - 2 * np.sum(A ** 3))
        m3_checks[f"n={n}"] = {
            "m3_AB_err": abs(emp_ab - thy_ab),
            "m3_AA_err": abs(emp_aa - thy_aa),
            "m3_AA_val": emp_aa,
            "Delta3_A": Delta_A,
        }
    cert["push2"] = {"graph_sum_errs_n6": graph_sum_errs, "m3_checks": m3_checks}

    # === PUSH 3: Spherical monotone positivity barrier + general-n tie-free negative CKA_cal ===
    # Test 60 random centered-spherical clouds (K = H + eps*B, B in Z_n) with monotone transforms
    min_sph_ucka = 1.0
    min_sph_cal = 1.0
    for n in [4, 5, 6, 8]:
        H = np.eye(n) - np.ones((n, n)) / n
        for _ in range(15):
            M = rng.normal(size=(n, n)); M = M + M.T
            _, _, B = proj_isotypic(center(M))
            B = B / (2.0 * np.linalg.norm(B, ord=2))
            KX = H - 0.5 * B  # spherical, PSD
            DX = np.diag(KX)[:, None] + np.diag(KX)[None, :] - 2 * KX
            mask = ~np.eye(n, dtype=bool)
            for alpha in [0.1, 0.5]:
                DY = np.zeros((n, n)); DY[mask] = DX[mask] ** alpha
                KY = -0.5 * center(DY)
                u = ucka(KX, KY)
                cka = cka_biased(KX, KY)
                rX = float(np.trace(KX) ** 2 / np.sum(KX ** 2))
                rY = float(np.trace(KY) ** 2 / np.sum(KY ** 2))
                cal = cka - math.sqrt(rX * rY) / (n - 1)
                min_sph_ucka = min(min_sph_ucka, u)
                min_sph_cal = min(min_sph_cal, cal)

    neg_cal = {}
    for n in [4, 5, 6, 8, 10]:
        H = np.eye(n) - np.ones((n, n)) / n
        # Exact limit matrices
        DX0 = np.ones((n, n)) - np.eye(n); DX0[0, 1] = DX0[1, 0] = 0.0
        DY0 = 0.5 * (np.ones((n, n)) - np.eye(n)); DY0[2, 3] = DY0[3, 2] = 1.0
        KX0, KY0 = -0.5 * H @ DX0 @ H, -0.5 * H @ DY0 @ H
        rX0 = float(np.trace(KX0) ** 2 / np.sum(KX0 ** 2))
        rY0 = float(np.trace(KY0) ** 2 / np.sum(KY0 ** 2))
        cal0 = cka_biased(KX0, KY0) - math.sqrt(rX0 * rY0) / (n - 1)
        cal_thy = -4.0 * (n - 2) / ((n - 1) * math.sqrt((n - 2) * (n ** 2 + 3 * n - 2) * (n + 2) * (n ** 2 - n + 2)))

        # Tie-free strictly PSD (on 1^perp) perturbation:
        # Build tie-breaker T with (0,1) smallest, (2,3) largest, all others strictly distinct
        iu = np.triu_indices(n, 1)
        pairs = list(zip(iu[0].tolist(), iu[1].tolist()))
        other_pairs = [p for p in pairs if p not in ((0, 1), (2, 3))]
        T = np.zeros((n, n))
        T[0, 1] = T[1, 0] = 0.0
        for rank_idx, (i, j) in enumerate(other_pairs, start=1):
            T[i, j] = T[j, i] = rank_idx / (len(other_pairs) + 1)
        T[2, 3] = T[3, 2] = 1.0
        eps_t = 1e-4
        # Add eta*(J-I) to DX0 to make KX strictly PD on 1^perp (since DX0 has 1 zero ev on e0-e1)
        eta = 1e-3
        DX_tf = DX0 + eta * (np.ones((n, n)) - np.eye(n)) + eps_t * T
        DY_tf = DY0 + eps_t * T
        KX_tf, KY_tf = -0.5 * H @ DX_tf @ H, -0.5 * H @ DY_tf @ H
        evX_perp = np.sort(np.linalg.eigvalsh(KX_tf))[1]
        evY_perp = np.sort(np.linalg.eigvalsh(KY_tf))[1]
        same_ord = bool(np.array_equal(np.argsort(DX_tf[iu]), np.argsort(DY_tf[iu])))
        min_gap_X = float(np.min(np.diff(np.sort(DX_tf[iu]))))
        min_gap_Y = float(np.min(np.diff(np.sort(DY_tf[iu]))))
        rXt = float(np.trace(KX_tf) ** 2 / np.sum(KX_tf ** 2))
        rYt = float(np.trace(KY_tf) ** 2 / np.sum(KY_tf ** 2))
        cal_tf = cka_biased(KX_tf, KY_tf) - math.sqrt(rXt * rYt) / (n - 1)
        neg_cal[f"n={n}"] = {
            "cal_limit": cal0,
            "cal_formula_err": abs(cal0 - cal_thy),
            "cal_tiefree": cal_tf,
            "evX_perp": float(evX_perp),
            "evY_perp": float(evY_perp),
            "same_strict_order": same_ord,
            "min_gap_X": min_gap_X,
            "min_gap_Y": min_gap_Y,
        }
    cert["push3"] = {
        "min_spherical_ucka": min_sph_ucka,
        "min_spherical_cal": min_sph_cal,
        "neg_cal_general_n": neg_cal,
    }
    return cert


def check_cert(path: str) -> None:
    with open(path, "r") as f:
        cert = json.load(f)

    # Check Part A
    for k, v in cert["part_A"].items():
        assert v["ortho_err"] < 1e-13, f"Part A ortho fail {k}: {v}"
        assert v["pearson_err"] < 1e-13, f"Part A pearson fail {k}: {v}"
        assert v["hsic_err"] < 1e-13, f"Part A hsic fail {k}: {v}"
        assert v["mean_err"] < 1e-13, f"Part A mean fail {k}: {v}"
        assert v["var_err"] < 1e-13, f"Part A var fail {k}: {v}"
        if k != "n=3":
            assert v["ucka_mean_err"] < 1e-13, f"Part A ucka mean fail {k}: {v}"
            assert v["ucka_var_err"] < 1e-13, f"Part A ucka var fail {k}: {v}"

    # Check Part B
    pb = cert["part_B"]
    assert pb["star_tree_P2_norm"] < 1e-14
    assert pb["obtuse_n4_min_ev"] > -1e-14
    assert pb["obtuse_n4_P2_norm"] < 1e-14
    assert pb["private_noise_diff"] < 1e-14
    for k, v in pb["tangent_spheres"].items():
        assert v["descartes_gap"] > 0 and v["min_ev_on_1perp"] > 0
        assert v["P2_dist_norm"] < 1e-13
    for k, v in pb["instability_B2"].items():
        assert v["min_ev_perp"] > 0
        assert v["frob_err"] < 1e-14
        assert v["cka_err"] < 1e-14
        assert v["ucka_err"] < 1e-9

    # Check Part C
    for k, v in cert["part_C"]["metric"].items():
        assert v["cka_formula_err"] < 1e-13
        assert v["nbs_formula_err"] < 1e-13
        assert v["ucka_err"] < 1e-13
    for k, v in cert["part_C"]["ordinal_exact"].items():
        assert v["min_ev_X"] > 0 and v["min_ev_Y"] > 0
        assert v["same_strict_order"] is True
        assert v["min_gap_X"] > 0 and v["min_gap_Y"] > 0
        assert v["ucka_err"] < 1e-13
    for k, v in cert["part_C"]["ordinal_snowflake"].items():
        assert v["min_ev_X"] > 0 and v["min_ev_Y_centered"] > -1e-12
        assert v["same_strict_order"] is True
        assert v["min_gap_X"] > 0
        assert v["ucka_err_from_minus1"] < 1e-6

    # Check Push 1
    p1 = cert["push1"]
    assert p1["s6_cka0_mean_err"] < 1e-14
    assert p1["s6_cka0_var_err"] < 1e-14
    assert p1["sep_min_ev_A"] > 0 and p1["sep_min_ev_B"] > 0
    assert abs(p1["sep_ucka"]) < 1e-12
    assert p1["sep_cka0"] > 0.9999

    # Check Push 2
    for g, err in cert["push2"]["graph_sum_errs_n6"].items():
        assert err < 1e-11, f"Graph sum {g} err={err}"
    for k, v in cert["push2"]["m3_checks"].items():
        assert v["m3_AB_err"] < 1e-13, f"m3 AB fail {k}: {v}"
        assert v["m3_AA_err"] < 1e-13, f"m3 AA fail {k}: {v}"
        assert v["m3_AA_val"] >= -1e-15, f"m3 AA negative {k}: {v}"
        if k in ("n=4", "n=5"):
            assert abs(v["Delta3_A"]) < 1e-13, f"Delta3 not zero at {k}: {v}"

    # Check Push 3
    p3 = cert["push3"]
    assert p3["min_spherical_ucka"] >= -1e-14
    assert p3["min_spherical_cal"] >= -1e-14
    for k, v in p3["neg_cal_general_n"].items():
        assert v["cal_formula_err"] < 1e-14
        assert v["cal_tiefree"] < 0
        assert v["evX_perp"] > 0 and v["evY_perp"] > 0
        assert v["same_strict_order"] is True
        assert v["min_gap_X"] > 0 and v["min_gap_Y"] > 0

    print("ALL CHECKS PASSED")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--check", type=str, default=None)
    args = ap.parse_args()
    if args.check:
        check_cert(args.check)
    else:
        cert = run_all(args.seed)
        print(json.dumps(cert, indent=2))


if __name__ == "__main__":
    main()
