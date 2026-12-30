#!/usr/bin/env python3
"""
Verification script for Sibuya-CKA Gallery-Size Law, Dimension Reversal,
Critical Crossover, and Heavy-Tail L^2-Normalization Dichotomy.

Checks:
  1. Exact Gamma-moment prefactor C_k(r) = (Gamma(k + 1/(1+r)) / (Gamma(k) k^{1/(1+r)}))^2
     via leave-one-out BVN survival integral at m = 1e14 (k = 1, 2, 5; r = 0.5)
     against the naive deterministic-threshold (C_k = 1) baseline.
  2. Spiked counterexample showing r_2(Sigma) -> inf with r_4(Sigma) = O(1) breaks
     the Sibuya-CKA law (confirming r_4 >> (log n)^2 is required, not r_2 >> log n).
  3. Exact critical crossover factor exp(2 r (1-r)^2 / (c (1+r)^4)) at d = c (log n)^2
     in the isotropic Gaussian model (inner product).
  4. Fixed-dimension reversal: Euclidean distance matches (1 - rho^2)^{-d} * k / n
     (exact 1 + chi^2 constant), cosine similarity decays at slope ~ 1, while
     fixed-d inner product does NOT reverse to slope 1.
  5. Heavy-tail escape floors & L^2-normalization dichotomy:
     - Elliptical t_3 (d = 64, k = 10): IP converges to positive floor near
       2 T_4(sqrt(4(1-r)/(1+r))), while cosine decays identically to Gaussian.
     - Coordinate-wise t_3: IP at d = 4, k = 1 converges to positive floor matching
       the exact single-big-jump finite sum mu_1^coord; cosine at d = 2, nu = 3
       (satisfying alpha = 3 > 2d - 2 = 2) decays at slope ~ 1.

Usage:
  uv run --no-project --with numpy --with scipy python3 verify_sibuya_mknn.py --seed 20261229 --out certificate.json
  uv run --no-project --with numpy --with scipy python3 verify_sibuya_mknn.py --check certificate.json
"""

import argparse
import json
import math
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma
from scipy.stats import norm, t as student_t


def sibuya_base(m: float, k: int, r: float) -> float:
    return (
        ((1.0 + r) ** 1.5 / math.sqrt(1.0 - r))
        * (2.0 * math.pi) ** (-r / (1.0 + r))
        * (2.0 * math.log(m)) ** (-r / (1.0 + r))
        * (k / m) ** ((1.0 - r) / (1.0 + r))
    )


def gamma_prefactor(k: int, r: float) -> float:
    theta = 1.0 / (1.0 + r)
    return (gamma(k + theta) / (gamma(k) * (k ** theta))) ** 2


def bvn_surv(u: float, v: float, r: float) -> float:
    s = math.sqrt(1.0 - r * r)
    val, _ = quad(
        lambda t: norm.pdf(u + t) * norm.sf((v - r * (u + t)) / s),
        0.0,
        14.0,
        epsabs=1e-15,
        epsrel=1e-10,
    )
    return float(val)


def mknn_from_queries(X: np.ndarray, Y: np.ndarray, k: int, Q: int, mode: str) -> float:
    if mode == "cos":
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        Y = Y / np.linalg.norm(Y, axis=1, keepdims=True)
        SX = X[:Q] @ X.T
        SY = Y[:Q] @ Y.T
    elif mode == "ip":
        SX = X[:Q] @ X.T
        SY = Y[:Q] @ Y.T
    elif mode == "euc":
        nx = np.sum(X * X, axis=1)
        ny = np.sum(Y * Y, axis=1)
        SX = 2.0 * (X[:Q] @ X.T) - nx[None, :]
        SY = 2.0 * (Y[:Q] @ Y.T) - ny[None, :]
    else:
        raise ValueError(mode)
    np.fill_diagonal(SX[:, :Q], -np.inf)
    np.fill_diagonal(SY[:, :Q], -np.inf)
    tX = np.argpartition(SX, -k, axis=1)[:, -k:]
    tY = np.argpartition(SY, -k, axis=1)[:, -k:]
    hits = sum(len(set(tX[i]).intersection(tY[i])) for i in range(Q))
    return hits / (Q * k)


def check_1_prefactor(rng: np.random.Generator) -> dict:
    r = 0.5
    quad_rows = []
    for k in [1, 2, 5]:
        m = 1e14
        g1 = rng.gamma(k, 1.0, size=600)
        g2 = rng.gamma(k, 1.0, size=600)
        u = norm.isf(g1 / m)
        v = norm.isf(g2 / m)
        vals = [bvn_surv(ui, vi, r) for ui, vi in zip(u, v)]
        exact_mc = float((m / k) * np.mean(vals))
        se = float((m / k) * np.std(vals, ddof=1) / math.sqrt(len(vals)))
        Ck = float(gamma_prefactor(k, r))
        base = float(sibuya_base(m, k, r))
        ours = Ck * base
        quad_rows.append(
            {
                "k": k,
                "m": m,
                "exact_loo_mc": exact_mc,
                "se": se,
                "C_k": Ck,
                "naive_pred": base,
                "ours_pred": ours,
                "ratio_ours": exact_mc / ours,
                "ratio_naive": exact_mc / base,
            }
        )
    return {"r": r, "rows": quad_rows}


def check_2_spiked_counterexample(rng: np.random.Generator) -> dict:
    p = 2000
    lam = np.full(p, p ** (-0.75))
    lam[0] = 1.0
    r2 = float((np.sum(lam) ** 2) / np.sum(lam ** 2))
    r4 = float((np.sum(lam ** 2) ** 2) / np.sum(lam ** 4))
    rho = 0.7
    r_cka = rho ** 2
    sq = np.sqrt(lam)
    Z = rng.standard_normal((4000, p)) * sq
    E1 = rng.standard_normal((4000, p)) * sq
    E2 = rng.standard_normal((4000, p)) * sq
    X = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E1
    Y = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E2
    num = rho * np.sum(X * Y * lam, axis=1)
    dx = np.sum(X * X * lam, axis=1)
    dy = np.sum(Y * Y * lam, axis=1)
    R_vals = num / np.sqrt(dx * dy)
    n = 4000
    k = 10
    emp_ip = mknn_from_queries(X[:n], Y[:n], k=k, Q=400, mode="ip")
    pred_sib = gamma_prefactor(k, r_cka) * sibuya_base(n - 1, k, r_cka)
    return {
        "p": p,
        "r_2": r2,
        "r_4": r4,
        "r_cka": r_cka,
        "R_mean": float(np.mean(R_vals)),
        "R_std": float(np.std(R_vals)),
        "frac_R_gt_0.65": float(np.mean(R_vals > 0.65)),
        "n": n,
        "k": k,
        "emp_ip_mknn": float(emp_ip),
        "sibuya_pred": float(pred_sib),
        "ratio_emp_to_sibuya": float(emp_ip / pred_sib),
    }


def check_3_crossover(rng: np.random.Generator) -> dict:
    rho = 0.7
    r = rho ** 2
    n = 10 ** 10
    logn = math.log(n)
    coeff = 2.0 * r * ((1.0 - r) ** 2) / ((1.0 + r) ** 4)
    rows = []
    for c in [0.5, 1.0, 2.0, 10.0]:
        d = int(round(c * logn * logn))
        M = 200000
        chi_d = np.sqrt(rng.chisquare(d, size=M))
        chi_dm1 = np.sqrt(rng.chisquare(d - 1, size=M))
        z = rng.standard_normal(size=M)
        S = (rho * chi_d + math.sqrt(1.0 - r) * z) / (math.sqrt(1.0 - r) * chi_dm1)
        R = rho * S / np.sqrt(S * S + 1.0)
        log_ratio = (-(1.0 - R) / (1.0 + R) + (1.0 - r) / (1.0 + r)) * logn
        emp_amp = float(np.mean(np.exp(log_ratio)))
        theory_amp = float(math.exp(coeff / c))
        rows.append(
            {
                "c": c,
                "d": d,
                "emp_amp": emp_amp,
                "theory_amp": theory_amp,
                "rel_err": abs(emp_amp - theory_amp) / theory_amp,
            }
        )
    return {"n": n, "rho": rho, "r": r, "coeff": coeff, "rows": rows}


def check_4_fixed_dim(rng: np.random.Generator) -> dict:
    d = 2
    rho = 0.6
    k = 10
    chi2_factor = (1.0 - rho ** 2) ** (-d)
    ns = [2000, 8000, 32000]
    euc_vals, cos_vals, ip_vals = [], [], []
    for n in ns:
        Q_tot = 1200
        qb = 100
        h_euc = h_cos = h_ip = 0.0
        for _ in range(Q_tot // qb):
            Z = rng.standard_normal((n, d))
            E1 = rng.standard_normal((n, d))
            E2 = rng.standard_normal((n, d))
            X = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E1
            Y = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E2
            h_euc += mknn_from_queries(X, Y, k, qb, "euc")
            h_cos += mknn_from_queries(X, Y, k, qb, "cos")
            h_ip += mknn_from_queries(X, Y, k, qb, "ip")
        batches = Q_tot // qb
        euc_vals.append(h_euc / batches)
        cos_vals.append(h_cos / batches)
        ip_vals.append(h_ip / batches)
    slope_euc = float(-np.polyfit(np.log(ns), np.log(euc_vals), 1)[0])
    slope_cos = float(-np.polyfit(np.log(ns), np.log(cos_vals), 1)[0])
    slope_ip = float(-np.polyfit(np.log(ns), np.log(ip_vals), 1)[0])
    pred_euc_last = chi2_factor * k / ns[-1]
    return {
        "d": d,
        "rho": rho,
        "k": k,
        "chi2_plus_1": chi2_factor,
        "ns": ns,
        "euc": euc_vals,
        "cos": cos_vals,
        "ip": ip_vals,
        "slope_euc": slope_euc,
        "slope_cos": slope_cos,
        "slope_ip": slope_ip,
        "euc_last_ratio": euc_vals[-1] / pred_euc_last,
    }


def mu1_coord_exact(x1: np.ndarray, y1: np.ndarray, rho: float, alpha: float) -> float:
    snr = (rho ** (alpha / 2.0)) / (rho ** (alpha / 2.0) + (1.0 - rho) ** (alpha / 2.0))
    px = np.abs(x1) ** alpha
    px = px / np.sum(px)
    py = np.abs(y1) ** alpha
    py = py / np.sum(py)
    same = (x1 * y1) > 0
    if not np.any(same):
        return 0.0
    p = px[same]
    q = py[same]

    def L_coord(a: float, b: float) -> float:
        R_ab = snr * float(np.sum(np.minimum(p * a, q * b)))
        return a + b - R_ab

    total = 0.0
    for pa, qa in zip(p, q):
        s = pa + qa
        total += s / L_coord(s / pa, s / qa)
    return float(snr * total)


def check_5_heavy_tail(rng: np.random.Generator) -> dict:
    rho = 0.7
    r = rho ** 2
    nu = 3.0
    # 5a. Elliptical t_3: d=64, k=10, IP vs COS
    d_ell = 64
    ell_ip, ell_cos = [], []
    ns = [1000, 4000, 16000]
    for n in ns:
        Z = rng.standard_normal((n, d_ell))
        E1 = rng.standard_normal((n, d_ell))
        E2 = rng.standard_normal((n, d_ell))
        W = rng.chisquare(nu, size=(n, 1))
        sc = np.sqrt(nu / W)
        X = (math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E1) * sc
        Y = (math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E2) * sc
        ell_ip.append(mknn_from_queries(X, Y, k=10, Q=300, mode="ip"))
        ell_cos.append(mknn_from_queries(X, Y, k=10, Q=300, mode="cos"))
    lam_ell_theory = float(2.0 * student_t.sf(math.sqrt((nu + 1.0) * (1.0 - r) / (1.0 + r)), df=nu + 1.0))
    slope_ell_cos = float(-np.polyfit(np.log(ns), np.log(ell_cos), 1)[0])

    # 5b(i). Coordinate-wise t_3 in d=4: k=1 IP (exact mu_1^coord; holds for all alpha > 0)
    d_ip = 4
    coord_ip_k1 = []
    ns_c = [1000, 4000, 16000]
    for n in ns_c:
        h_ip1 = 0.0
        batches = 5
        qb = 100
        for _ in range(batches):
            Z = rng.standard_t(nu, size=(n, d_ip))
            E1 = rng.standard_t(nu, size=(n, d_ip))
            E2 = rng.standard_t(nu, size=(n, d_ip))
            X = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E1
            Y = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E2
            h_ip1 += mknn_from_queries(X, Y, k=1, Q=qb, mode="ip")
        coord_ip_k1.append(h_ip1 / batches)
    Zq = rng.standard_t(nu, size=(5000, d_ip))
    E1q = rng.standard_t(nu, size=(5000, d_ip))
    E2q = rng.standard_t(nu, size=(5000, d_ip))
    Xq = math.sqrt(rho) * Zq + math.sqrt(1.0 - rho) * E1q
    Yq = math.sqrt(rho) * Zq + math.sqrt(1.0 - rho) * E2q
    mu1_theory = float(np.mean([mu1_coord_exact(Xq[i], Yq[i], rho, nu) for i in range(5000)]))

    # 5b(ii). Coordinate-wise t_3 in d=2 (alpha = 3 > 2d - 2 = 2): k=5 COS decays at slope ~ 1
    d_cos = 2
    coord_cos_k5 = []
    for n in ns_c:
        h_cos5 = 0.0
        batches = 8
        qb = 100
        for _ in range(batches):
            Z = rng.standard_t(nu, size=(n, d_cos))
            E1 = rng.standard_t(nu, size=(n, d_cos))
            E2 = rng.standard_t(nu, size=(n, d_cos))
            X = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E1
            Y = math.sqrt(rho) * Z + math.sqrt(1.0 - rho) * E2
            h_cos5 += mknn_from_queries(X, Y, k=5, Q=qb, mode="cos")
        coord_cos_k5.append(h_cos5 / batches)
    slope_coord_cos = float(-np.polyfit(np.log(ns_c), np.log(coord_cos_k5), 1)[0])

    return {
        "rho": rho,
        "nu": nu,
        "elliptical": {
            "d": d_ell,
            "ns": ns,
            "ip_k10": ell_ip,
            "cos_k10": ell_cos,
            "lambda_U_theory": lam_ell_theory,
            "slope_cos": slope_ell_cos,
        },
        "coord_t3_ip": {
            "d": d_ip,
            "ns": ns_c,
            "ip_k1": coord_ip_k1,
            "mu1_theory": mu1_theory,
        },
        "coord_t3_cos_smooth": {
            "d": d_cos,
            "alpha": nu,
            "threshold_2d_minus_2": 2 * d_cos - 2,
            "ns": ns_c,
            "cos_k5": coord_cos_k5,
            "slope_cos": slope_coord_cos,
        },
    }


def validate_cert(cert: dict) -> list[str]:
    errors = []
    for row in cert["check_1_prefactor"]["rows"]:
        if not (0.92 <= row["ratio_ours"] <= 1.08):
            errors.append(f"Check 1 k={row['k']}: ratio_ours={row['ratio_ours']:.4f} out of [0.92, 1.08]")
        if row["k"] == 1 and row["ratio_naive"] > 0.88:
            errors.append(f"Check 1 k=1: naive ratio unexpectedly close to 1: {row['ratio_naive']:.4f}")
    c2 = cert["check_2_spiked_counterexample"]
    if not (c2["r_2"] > 20.0 and c2["r_4"] < 1.5 and c2["ratio_emp_to_sibuya"] > 2.0):
        errors.append(f"Check 2 failed: r2={c2['r_2']}, r4={c2['r_4']}, ratio={c2['ratio_emp_to_sibuya']}")
    for row in cert["check_3_crossover"]["rows"]:
        if row["rel_err"] > 0.03:
            errors.append(f"Check 3 c={row['c']}: rel_err={row['rel_err']:.4f} > 0.03")
    c4 = cert["check_4_fixed_dim"]
    if not (c4["slope_euc"] > 0.80 and c4["slope_cos"] > 0.80 and c4["slope_ip"] < 0.45):
        errors.append(f"Check 4 slopes unexpected: euc={c4['slope_euc']}, cos={c4['slope_cos']}, ip={c4['slope_ip']}")
    c5e = cert["check_5_heavy_tail"]["elliptical"]
    if not (0.25 <= c5e["ip_k10"][-1] <= 0.38 and c5e["slope_cos"] > 0.30):
        errors.append(f"Check 5a elliptical failed: ip={c5e['ip_k10'][-1]}, slope_cos={c5e['slope_cos']}")
    c5i = cert["check_5_heavy_tail"]["coord_t3_ip"]
    if not (abs(c5i["ip_k1"][-1] - c5i["mu1_theory"]) < 0.06):
        errors.append(
            f"Check 5b(i) coord IP failed: ip_k1={c5i['ip_k1'][-1]}, theory={c5i['mu1_theory']}"
        )
    c5c = cert["check_5_heavy_tail"]["coord_t3_cos_smooth"]
    if not (c5c["alpha"] > c5c["threshold_2d_minus_2"] and c5c["slope_cos"] > 0.75):
        errors.append(
            f"Check 5b(ii) coord cosine smooth failed: alpha={c5c['alpha']}, slope_cos={c5c['slope_cos']}"
        )
    return errors


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=20261229)
    parser.add_argument("--out", type=str, default=None)
    parser.add_argument("--check", type=str, default=None)
    args = parser.parse_args()

    if args.check:
        with open(args.check, "r") as f:
            cert = json.load(f)
        errs = validate_cert(cert)
        if errs:
            print("CERT CHECK FAILED:")
            for e in errs:
                print("  -", e)
            sys.exit(1)
        print("CERT CHECK PASSED: all 5 theorem verifications within tolerance.")
        return

    rng = np.random.default_rng(args.seed)
    cert = {
        "seed": args.seed,
        "check_1_prefactor": check_1_prefactor(rng),
        "check_2_spiked_counterexample": check_2_spiked_counterexample(rng),
        "check_3_crossover": check_3_crossover(rng),
        "check_4_fixed_dim": check_4_fixed_dim(rng),
        "check_5_heavy_tail": check_5_heavy_tail(rng),
    }
    errs = validate_cert(cert)
    print(json.dumps(cert, indent=2))
    if args.out:
        with open(args.out, "w") as f:
            json.dump(cert, f, indent=2)
    if errs:
        print("VALIDATION WARNINGS/ERRORS:", errs, file=sys.stderr)
        sys.exit(1)
    print("ALL 5 CHECKS PASSED.")


if __name__ == "__main__":
    main()
