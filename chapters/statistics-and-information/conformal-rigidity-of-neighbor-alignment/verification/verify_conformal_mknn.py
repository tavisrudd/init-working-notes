#!/usr/bin/env python3
"""Numerical verification and certificate checker for conformal rigidity of mKNN, EMST, and Mobius CKA.

Checks:
1. Exact mKNN anisotropy laws Phi_2(lam) = (4/pi) arctan(1/lam) and
   Phi_3(lam^2, lam^-1, lam^-1) = 1 - (lam^2 - 1)/sqrt(lam^4 + lam^2 + 1)
   against Monte Carlo evaluation of the spherical integral E[min(1, (u^T Sigma^2 u)^{-m/2})].
2. Dimension-free Cauchy stability upper bound Phi_m(Sigma) <= 1/2 + (2/pi) arctan(1/K)
   and slab bound Phi_m(Sigma) <= (2 omega_{m-1}/omega_m) sigma_1^{-1} in m = 2,3,4,5,10.
3. Exact 1-NN vs large-k mKNN first-order anisotropy slope ratio (8/pi^2 vs 2/pi in m=2).
4. Conformal invariance of mKNN and EMST overlap on S^2 under Mobius boost (r = 0.8)
   vs collapse of H_0 death-time rank correlation (Kendall tau / Spearman rho), and
   non-conformal EMST drop Psi_2(lam) < Phi_2(lam) < 1 on the interior square (0.15, 0.85)^2 of [0, 1]^2.
5. Stereographic L^2 phase transition for Mobius linear CKA on S^m:
   m = 2 -> 0 as sqrt(6)/(4 log(1/(1-r))), while m >= 3 -> (m-2)sqrt(m+1)/m^{3/2} > 0,
   and uncentered CKA / Procrustes -> 0 for all m >= 2.

Usage:
  uv run --with numpy --with scipy python3 verify_conformal_mknn.py --seed 20261229 --write-cert certificate.json
  uv run --with numpy --with scipy python3 verify_conformal_mknn.py --check certificate.json
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import cKDTree
from scipy.special import beta as beta_fn, gamma
from scipy.stats import kendalltau, spearmanr


def omega(m: int) -> float:
    return math.pi ** (m / 2.0) / gamma(m / 2.0 + 1.0)


def phi2_exact(lam: float) -> float:
    return (4.0 / math.pi) * math.atan(1.0 / lam)


def phi3_axisym_exact(lam: float) -> float:
    return 1.0 - (lam**2 - 1.0) / math.sqrt(lam**4 + lam**2 + 1.0)


def cauchy_upper_bound(K: float) -> float:
    return 0.5 + (2.0 / math.pi) * math.atan(1.0 / K)


def mobius_cka_limit(m: int) -> float:
    return (m - 2.0) * math.sqrt(m + 1.0) / (m**1.5)


def mc_phi_m(sigmas: np.ndarray, n_samples: int, rng: np.random.Generator) -> float:
    m = len(sigmas)
    u = rng.normal(size=(n_samples, m))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    quad = np.sum((u * sigmas[None, :]) ** 2, axis=1)
    # Exact spherical formula: E[min(1, (u^T Sigma^2 u)^{-m/2})]
    vals = np.minimum(1.0, quad ** (-m / 2.0))
    return float(np.mean(vals))


def mobius_boost(X: np.ndarray, r: float) -> np.ndarray:
    x1 = X[:, 0:1]
    D = 1.0 + 2.0 * r * x1 + r**2
    Y = (1.0 - r**2) * X / D
    Y[:, 0:1] += 2.0 * (1.0 + r * x1) * r / D
    return Y


def exact_mobius_cka_quad(m: int, r: float):
    """Exact 1D quadrature of centered CKA, uncentered CKA, and Procrustes corr for M_{r e_1} on Unif(S^m)."""
    # t = (1 - x_1)/2 ~ Beta(m/2, m/2), x_1 = 1 - 2t, 1 - x_1^2 = 4t(1-t), D = (1-r)^2 + 4r(1-t)
    B = beta_fn(m / 2.0, m / 2.0)
    eps = 1.0 - r

    def density(t):
        return (t * (1.0 - t)) ** (m / 2.0 - 1.0) / B

    def E(f):
        val, _ = quad(lambda t: f(t) * density(t), 0.0, 1.0, limit=200, epsabs=1e-12, epsrel=1e-11)
        return val

    def D(t):
        return eps**2 + 4.0 * r * (1.0 - t)

    e_1mY1 = E(lambda t: (eps**2 * 2.0 * t) / D(t))
    e_1mY1_sq = E(lambda t: ((eps**2 * 2.0 * t) / D(t)) ** 2)
    e_X1_1mY1 = E(lambda t: (1.0 - 2.0 * t) * (eps**2 * 2.0 * t) / D(t))
    e_Xperp_Yperp = E(lambda t: ((1.0 - r**2) * 4.0 * t * (1.0 - t)) / D(t))
    e_Yperp_sq = E(lambda t: (((1.0 - r**2) ** 2) * 4.0 * t * (1.0 - t)) / (D(t) ** 2))

    c1 = -e_X1_1mY1
    cperp = e_Xperp_Yperp / m
    v1 = max(0.0, e_1mY1_sq - e_1mY1**2)
    vperp = e_Yperp_sq / m
    cka_centered = (c1**2 + m * cperp**2) / (math.sqrt(1.0 / (m + 1.0)) * math.sqrt(v1**2 + m * vperp**2))

    e_Y1_sq = 1.0 - 2.0 * e_1mY1 + e_1mY1_sq
    cka_uncentered = (c1**2 + m * cperp**2) / (math.sqrt(1.0 / (m + 1.0)) * math.sqrt(e_Y1_sq**2 + m * vperp**2))
    proc_corr = abs(c1) + m * abs(cperp)
    return cka_centered, cka_uncentered, proc_corr


def mst_and_mknn_overlap(P1: np.ndarray, P2: np.ndarray, k_mknn: int = 20, k_mst: int = 35):
    n = len(P1)
    t1 = cKDTree(P1)
    t2 = cKDTree(P2)
    d1, idx1 = t1.query(P1, k=k_mst + 1)
    d2, idx2 = t2.query(P2, k=k_mst + 1)

    # mKNN overlap
    overlaps = [
        len(set(idx1[i, 1 : k_mknn + 1]).intersection(idx2[i, 1 : k_mknn + 1])) / k_mknn
        for i in range(n)
    ]
    mknn = float(np.mean(overlaps))

    # Sparse MST on k_mst-NN graph (verify connectivity)
    rows = np.repeat(np.arange(n), k_mst)
    g1 = csr_matrix((d1[:, 1:].ravel(), (rows, idx1[:, 1:].ravel())), shape=(n, n))
    g2 = csr_matrix((d2[:, 1:].ravel(), (rows, idx2[:, 1:].ravel())), shape=(n, n))
    m1 = minimum_spanning_tree(g1).tocoo()
    m2 = minimum_spanning_tree(g2).tocoo()
    assert m1.nnz == n - 1 and m2.nnz == n - 1, "MST disconnected; increase k_mst"

    e1 = {(min(int(i), int(j)), max(int(i), int(j))): float(w) for i, j, w in zip(m1.row, m1.col, m1.data)}
    e2 = {(min(int(i), int(j)), max(int(i), int(j))): float(w) for i, j, w in zip(m2.row, m2.col, m2.data)}
    common = sorted(set(e1.keys()) & set(e2.keys()))
    mst_ov = len(common) / (n - 1)
    w1 = [e1[e] for e in common]
    w2 = [e2[e] for e in common]
    ktau = float(kendalltau(w1, w2).statistic)
    srho = float(spearmanr(w1, w2).statistic)
    return mknn, mst_ov, ktau, srho


def run_all(seed: int) -> dict:
    rng = np.random.default_rng(seed)
    cert = {"seed": seed}

    # 1. Phi_2 and Phi_3 exact formulas vs MC
    phi2_rows = []
    for lam in [1.0, 1.2, 1.5, 2.0, 3.0, 5.0]:
        mc = mc_phi_m(np.array([lam, 1.0 / lam]), 200000, rng)
        ex = phi2_exact(lam)
        phi2_rows.append({"lam": lam, "exact": ex, "mc": mc, "abs_err": abs(mc - ex)})
    cert["phi2_mc"] = phi2_rows

    phi3_rows = []
    for lam in [1.0, 1.2, 1.5, 2.0, 3.0]:
        mc = mc_phi_m(np.array([lam**2, 1.0 / lam, 1.0 / lam]), 200000, rng)
        ex = phi3_axisym_exact(lam)
        phi3_rows.append({"lam": lam, "exact": ex, "mc": mc, "abs_err": abs(mc - ex)})
    cert["phi3_mc"] = phi3_rows

    # 2. Dimension-free Cauchy stability bound + slab bound across dimensions
    bound_rows = []
    for m in [2, 3, 4, 5, 10]:
        for trial in range(3):
            log_s = rng.normal(0, 0.5, size=m)
            log_s -= log_s.mean()
            sigmas = np.sort(np.exp(log_s))[::-1]
            K = float(sigmas[0] / sigmas[-1])
            mc = mc_phi_m(sigmas, 100000, rng)
            ub_cauchy = cauchy_upper_bound(K)
            ub_slab = (2.0 * omega(m - 1) / omega(m)) / float(sigmas[0])
            bound_rows.append({
                "m": m,
                "K": K,
                "sigma1": float(sigmas[0]),
                "mc": mc,
                "ub_cauchy": ub_cauchy,
                "ub_slab": ub_slab,
                "margin_cauchy": ub_cauchy - mc,
                "margin_slab": ub_slab - mc,
            })
    cert["stability_bounds"] = bound_rows

    # 3. 1-NN vs large-k mKNN first-order slope ratio in m=2 (exact 8/pi^2 vs 2/pi)
    lam_small = 1.05
    # Exact 1-NN Poisson overlap via deterministic 400x400 quadrature grid on [0, 2pi)^2
    thetas = np.linspace(0, 2 * math.pi, 400, endpoint=False)
    phis = np.linspace(0, 2 * math.pi, 400, endpoint=False)
    q_th = lam_small**2 * np.cos(thetas) ** 2 + lam_small ** (-2) * np.sin(thetas) ** 2
    q_ph = lam_small**2 * np.cos(phis) ** 2 + lam_small ** (-2) * np.sin(phis) ** 2
    # V(u) = E_v[max(1, q(u)/q(v))]
    V_u = np.mean(np.maximum(1.0, q_th[:, None] / q_ph[None, :]), axis=1)
    phi2_k1_exact = float(np.mean(1.0 / V_u))
    phi2_inf_val = phi2_exact(lam_small)
    slope_k1 = (1.0 - phi2_k1_exact) / math.log(lam_small)
    slope_inf = (1.0 - phi2_inf_val) / math.log(lam_small)
    cert["slope_ratio_m2"] = {
        "lam": lam_small,
        "phi2_k1": phi2_k1_exact,
        "phi2_inf": phi2_inf_val,
        "slope_k1": slope_k1,
        "slope_k1_theory": 8.0 / (math.pi**2),
        "slope_inf": slope_inf,
        "slope_inf_theory": 2.0 / math.pi,
        "ratio": slope_k1 / slope_inf,
        "ratio_theory": 4.0 / math.pi,
    }

    # 4. Conformal invariance on S^2 (Mobius r=0.8) as n grows
    s2_rows = []
    r_boost = 0.8
    for n in [250, 500, 1000, 2000]:
        X = rng.normal(size=(n, 3))
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        Y = mobius_boost(X, r_boost)
        k_mknn = max(5, int(round(n ** 0.35)))
        mknn, mst_ov, ktau, srho = mst_and_mknn_overlap(X, Y, k_mknn=k_mknn, k_mst=40)
        s2_rows.append({
            "n": n,
            "k": k_mknn,
            "mknn": mknn,
            "mst": mst_ov,
            "death_kendall": ktau,
            "death_spearman": srho,
        })
    cert["s2_mobius_scaling"] = s2_rows

    # 5. Non-conformal EMST vs mKNN on [0,1]^2 interior
    aniso_rows = []
    n_sq = 2500
    pts = rng.uniform(0, 1, size=(n_sq, 2))
    mask = (pts[:, 0] > 0.15) & (pts[:, 0] < 0.85) & (pts[:, 1] > 0.15) & (pts[:, 1] < 0.85)
    for lam in [1.2, 1.5, 2.0, 3.0]:
        pts2 = np.column_stack([pts[:, 0] * lam, pts[:, 1] / lam])
        t1 = cKDTree(pts)
        t2 = cKDTree(pts2)
        d1, idx1 = t1.query(pts, k=36)
        d2, idx2 = t2.query(pts2, k=36)
        k_m = 25
        mknn = float(np.mean([
            len(set(idx1[i, 1 : k_m + 1]).intersection(idx2[i, 1 : k_m + 1])) / k_m
            for i in np.where(mask)[0]
        ]))
        rows = np.repeat(np.arange(n_sq), 35)
        g1 = csr_matrix((d1[:, 1:].ravel(), (rows, idx1[:, 1:].ravel())), shape=(n_sq, n_sq))
        g2 = csr_matrix((d2[:, 1:].ravel(), (rows, idx2[:, 1:].ravel())), shape=(n_sq, n_sq))
        m1 = minimum_spanning_tree(g1).tocoo()
        m2 = minimum_spanning_tree(g2).tocoo()
        assert m1.nnz == n_sq - 1 and m2.nnz == n_sq - 1, "MST disconnected; increase k_mst"
        e1 = {(min(int(i), int(j)), max(int(i), int(j))) for i, j in zip(m1.row, m1.col) if mask[i] and mask[j]}
        e2 = {(min(int(i), int(j)), max(int(i), int(j))) for i, j in zip(m2.row, m2.col) if mask[i] and mask[j]}
        psi = len(e1 & e2) / len(e1)
        aniso_rows.append({
            "lam": lam,
            "phi2_exact": phi2_exact(lam),
            "mknn_emp": mknn,
            "psi2_emp": psi,
        })
    cert["aniso_2d"] = aniso_rows

    # 6. Stereographic L^2 phase transition for Mobius CKA on S^m (exact 1D quadrature)
    cka_rows = []
    for m in [2, 3, 4, 5, 10]:
        cka_99, _, _ = exact_mobius_cka_quad(m, 0.99)
        cka_999, u999, p999 = exact_mobius_cka_quad(m, 0.999)
        cka_9999, u9999, p9999 = exact_mobius_cka_quad(m, 0.9999)
        cka_rows.append({
            "m": m,
            "cka_r99": cka_99,
            "cka_r999": cka_999,
            "cka_r9999": cka_9999,
            "cka_limit_theory": mobius_cka_limit(m),
            "cka_unc_r9999": u9999,
            "procrustes_corr_r9999": p9999,
        })
    cert["mobius_cka_phase"] = cka_rows

    return cert


def check_cert(path: Path) -> int:
    cert = json.loads(path.read_text())
    errors = []

    for row in cert["phi2_mc"]:
        ex = phi2_exact(row["lam"])
        if abs(ex - row["exact"]) > 1e-12 or abs(row["mc"] - ex) > 0.005:
            errors.append(f"phi2_mc mismatch at lam={row['lam']}")

    for row in cert["phi3_mc"]:
        ex = phi3_axisym_exact(row["lam"])
        if abs(ex - row["exact"]) > 1e-12 or abs(row["mc"] - ex) > 0.005:
            errors.append(f"phi3_mc mismatch at lam={row['lam']}")

    for row in cert["stability_bounds"]:
        if row["mc"] > row["ub_cauchy"] + 0.005:
            errors.append(f"cauchy bound violated at m={row['m']}, K={row['K']}")
        if row["mc"] > row["ub_slab"] + 0.005:
            errors.append(f"slab bound violated at m={row['m']}, sigma1={row['sigma1']}")

    sr = cert["slope_ratio_m2"]
    if abs(sr["ratio"] - 4.0 / math.pi) > 0.05:
        errors.append(f"slope ratio mismatch: {sr['ratio']} vs {4.0/math.pi}")

    s2 = cert["s2_mobius_scaling"]
    if not (s2[-1]["mknn"] > 0.92 and s2[-1]["mst"] > 0.95 and s2[-1]["death_kendall"] < 0.5):
        errors.append(f"s2_mobius_scaling failed at n={s2[-1]['n']}")

    for row in cert["aniso_2d"]:
        if not (row["psi2_emp"] < row["phi2_exact"] - 0.01):
            errors.append(f"psi2 < phi2 failed at lam={row['lam']}")

    for row in cert["mobius_cka_phase"]:
        m = row["m"]
        lim = mobius_cka_limit(m)
        if abs(lim - row["cka_limit_theory"]) > 1e-12:
            errors.append(f"cka_limit_theory mismatch at m={m}")
        if m == 2:
            asymp = math.sqrt(6.0) / (4.0 * math.log(1.0 / 1e-4))
            if not (row["cka_r9999"] < 0.08 and abs(row["cka_r9999"] - asymp) < 0.015):
                errors.append(f"m=2 CKA mismatch: {row['cka_r9999']} vs asymp {asymp}")
        else:
            if abs(row["cka_r9999"] - lim) > 0.005:
                errors.append(f"m={m} CKA mismatch: {row['cka_r9999']} vs {lim}")
        if row["cka_unc_r9999"] > 1e-5 or row["procrustes_corr_r9999"] > 1e-3:
            errors.append(f"uncentered CKA/Procrustes did not collapse at m={m}")

    if errors:
        print("CERTIFICATE CHECK FAILED:")
        for e in errors:
            print("  -", e)
        return 1
    print(f"CERTIFICATE CHECK PASSED ({path.name}): all 6 verification blocks within tolerances.")
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=20261229)
    parser.add_argument("--write-cert", type=Path, default=None)
    parser.add_argument("--check", type=Path, default=None)
    args = parser.parse_args()

    if args.check is not None:
        sys.exit(check_cert(args.check))

    cert = run_all(args.seed)
    if args.write_cert is not None:
        args.write_cert.write_text(json.dumps(cert, indent=2) + "\n")

    print("=== 1. Phi_2 and Phi_3 exact formulas vs MC ===")
    for r in cert["phi2_mc"]:
        print(f"  m=2 lam={r['lam']:.1f}: exact={r['exact']:.5f}, mc={r['mc']:.5f}, err={r['abs_err']:.5f}")
    for r in cert["phi3_mc"]:
        print(f"  m=3 lam={r['lam']:.1f}: exact={r['exact']:.5f}, mc={r['mc']:.5f}, err={r['abs_err']:.5f}")

    print("=== 2. Cauchy & slab upper bounds (min margins) ===")
    min_c = min(r["margin_cauchy"] for r in cert["stability_bounds"])
    min_s = min(r["margin_slab"] for r in cert["stability_bounds"])
    print(f"  15 random spectra across m in {{2,3,4,5,10}}: min Cauchy margin={min_c:+.5f}, min slab margin={min_s:+.5f}")

    sr = cert["slope_ratio_m2"]
    print("=== 3. First-order slope ratio (k=1 vs k->inf) in m=2 ===")
    print(f"  lam={sr['lam']}: slope_k1={sr['slope_k1']:.5f} (theory 8/pi^2={sr['slope_k1_theory']:.5f}), "
          f"slope_inf={sr['slope_inf']:.5f} (theory 2/pi={sr['slope_inf_theory']:.5f}), "
          f"ratio={sr['ratio']:.5f} (theory 4/pi={sr['ratio_theory']:.5f})")

    print("=== 4. S^2 Mobius boost (r=0.8) scaling ===")
    for r in cert["s2_mobius_scaling"]:
        print(f"  n={r['n']:4d} (k={r['k']:2d}): mKNN={r['mknn']:.4f}, MST={r['mst']:.4f}, "
              f"death_Kendall={r['death_kendall']:.4f}, death_Spearman={r['death_spearman']:.4f}")

    print("=== 5. Non-conformal 2D EMST vs mKNN ===")
    for r in cert["aniso_2d"]:
        print(f"  lam={r['lam']:.1f}: Phi_2={r['phi2_exact']:.4f}, mKNN={r['mknn_emp']:.4f}, Psi_2(MST)={r['psi2_emp']:.4f}")

    print("=== 6. Mobius CKA stereographic phase transition on S^m (exact 1D quadrature) ===")
    for r in cert["mobius_cka_phase"]:
        print(f"  m={r['m']:2d}: CKA(0.99)={r['cka_r99']:.5f}, CKA(0.999)={r['cka_r999']:.5f}, CKA(0.9999)={r['cka_r9999']:.5f}, "
              f"theory_lim={r['cka_limit_theory']:.5f} | unc_CKA={r['cka_unc_r9999']:.2e}, Proc_corr={r['procrustes_corr_r9999']:.2e}")

    if args.write_cert is not None:
        sys.exit(check_cert(args.write_cert))


if __name__ == "__main__":
    main()
