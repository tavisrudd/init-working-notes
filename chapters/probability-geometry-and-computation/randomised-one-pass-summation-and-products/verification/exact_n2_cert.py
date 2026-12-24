#!/usr/bin/env python3
"""
Exact minimax additive error delta*(2, W) for N = 2 deterministic one-pass
summation with width W in {2, 3, 4, 5}, with primal and dual LP certificates.

Usage:
  Generate certificate:
    uv run --with numpy --with scipy python exact_n2_cert.py
  Verify certificate (fast, no LP solve):
    uv run --with numpy python exact_n2_cert.py --check exact_n2_cert.out
"""

import json
import sys
import numpy as np


def build_lp_n2(W: int, LR):
    """
    Variables x = [d_0..d_{W-1}, c_0..c_{W-1}, delta] in R^{2W+1}.
    Constraints:
      sum d_k = 1, d_k >= 0, delta >= 0
      c_j - c_{j+1} <= 0                     (j = 0..W-2)
      c_{Lk} - delta - sum_{i<k} d_i <= 0    (k = 0..W-1)
      -c_{Rk} - delta + sum_{i<=k} d_i <= -1 (k = 0..W-1)
      c_{j+1} - c_j + d_k - 2*delta <= 0     (k = 0..W-1, j = Lk..Rk-1)
    Minimize obj^T x = delta.
    """
    nvar = 2 * W + 1
    obj = np.zeros(nvar)
    obj[-1] = 1.0
    A_eq = np.zeros((1, nvar))
    A_eq[0, :W] = 1.0
    b_eq = np.array([1.0])

    rows, rhs = [], []
    for j in range(W - 1):
        r = np.zeros(nvar)
        r[W + j] = 1.0
        r[W + j + 1] = -1.0
        rows.append(r)
        rhs.append(0.0)
    for k in range(W):
        Lk, Rk = LR[k]
        r1 = np.zeros(nvar)
        r1[W + Lk] = 1.0
        r1[-1] = -1.0
        r1[:k] = -1.0
        rows.append(r1)
        rhs.append(0.0)

        r2 = np.zeros(nvar)
        r2[W + Rk] = -1.0
        r2[-1] = -1.0
        r2[:k + 1] = 1.0
        rows.append(r2)
        rhs.append(-1.0)

        for j in range(Lk, Rk):
            r3 = np.zeros(nvar)
            r3[W + j + 1] = 1.0
            r3[W + j] = -1.0
            r3[k] = 1.0
            r3[-1] = -2.0
            rows.append(r3)
            rhs.append(0.0)

    return obj, np.array(rows), np.array(rhs), A_eq, b_eq


def enum_monotone_LR(W: int):
    patterns = []

    def gen(k, prev_L, prev_R, cur):
        if k == W:
            if cur[-1][1] == W - 1:
                patterns.append(list(cur))
            return
        L_lo = 0 if k == 0 else prev_L
        L_hi = 0 if k == 0 else W - 1
        for Lk in range(L_lo, L_hi + 1):
            R_lo = max(Lk, prev_R)
            for Rk in range(R_lo, W):
                cur.append((Lk, Rk))
                gen(k + 1, Lk, Rk, cur)
                cur.pop()

    gen(0, 0, 0, [])
    return patterns


def generate():
    from scipy.optimize import linprog

    cert = {"N": 2, "cases": []}
    for W in [2, 3, 4, 5]:
        du = (3 * W - 1) / (2 * W * W)
        patterns = enum_monotone_LR(W)
        # Primal witness (uniform machine)
        d_primal = [1.0 / W] * W
        c_primal = list(np.linspace(du, 2.0 - du, W))

        dual_entries = []
        min_opt = 1e9
        for LR in patterns:
            obj, A_ub, b_ub, A_eq, b_eq = build_lp_n2(W, LR)
            bounds = [(0, None)] * W + [(None, None)] * W + [(0, None)]
            res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                          bounds=bounds, method="highs")
            assert res.success, f"LP failed for W={W}, LR={LR}: {res.message}"
            min_opt = min(min_opt, float(res.fun))
            # SciPy highs dual marginals:
            # For min c^T x s.t. A_ub x <= b_ub, A_eq x = b_eq, x_lb >= 0:
            # dual is max (y_ub^T b_ub + y_eq^T b_eq) with y_ub <= 0,
            # A_ub^T y_ub + A_eq^T y_eq <= c (on nonneg vars), == c (on free vars).
            y_ub = res.ineqlin.marginals
            y_eq = res.eqlin.marginals
            dual_entries.append({
                "LR": LR,
                "opt": float(res.fun),
                "y_ub": [float(v) for v in y_ub],
                "y_eq": [float(v) for v in y_eq],
            })

        cert["cases"].append({
            "W": W,
            "formula_delta": du,
            "min_lp_opt": min_opt,
            "num_patterns": len(patterns),
            "primal_d": d_primal,
            "primal_c": c_primal,
            "duals": dual_entries,
        })

    print(json.dumps(cert))


def check(path: str):
    with open(path, "r") as f:
        cert = json.load(f)

    tol = 1e-9
    for case in cert["cases"]:
        W = case["W"]
        du = (3 * W - 1) / (2 * W * W)
        assert abs(case["formula_delta"] - du) < tol

        # 1. Verify primal witness directly (covering [0, 1] for all k)
        d = np.array(case["primal_d"])
        c = np.array(case["primal_c"])
        assert abs(np.sum(d) - 1.0) < tol and np.all(d >= -tol)
        a = np.concatenate([[0.0], np.cumsum(d)[:-1]])
        b = np.cumsum(d)
        for k in range(W):
            segs = sorted([(c[j] - du - a[k], c[j] + du - b[k])
                           for j in range(W) if c[j] + du - b[k] >= c[j] - du - a[k] - tol])
            cur = 0.0
            for L, R in segs:
                assert L <= cur + tol, f"Primal gap at W={W}, k={k}: {L} > {cur}"
                cur = max(cur, R)
            assert cur >= 1.0 - tol, f"Primal uncovered at W={W}, k={k}: cur={cur}"

        # 2. Verify all monotone patterns are present and every dual certificate is valid
        expected_patterns = enum_monotone_LR(W)
        assert len(case["duals"]) == len(expected_patterns)
        seen = set()
        worst_dual = 1e9
        for entry in case["duals"]:
            LR = [tuple(p) for p in entry["LR"]]
            seen.add(tuple(LR))
            obj, A_ub, b_ub, A_eq, b_eq = build_lp_n2(W, LR)
            y_ub = np.array(entry["y_ub"])
            y_eq = np.array(entry["y_eq"])
            # Dual feasibility: y_ub <= 0,
            # reduced = obj - (A_ub^T y_ub + A_eq^T y_eq)
            # must be >= 0 on d_0..d_{W-1} and delta, and == 0 on free vars c_0..c_{W-1}.
            assert np.all(y_ub <= tol), f"Dual sign error at W={W}, LR={LR}"
            dual_vec = A_ub.T @ y_ub + A_eq.T @ y_eq
            diff = obj - dual_vec
            assert np.all(diff[:W] >= -tol), f"Dual d-feasibility error at W={W}, LR={LR}"
            assert np.all(np.abs(diff[W:2 * W]) <= tol), f"Dual c-feasibility error at W={W}, LR={LR}"
            assert diff[-1] >= -tol, f"Dual delta-feasibility error at W={W}, LR={LR}"
            dual_obj = float(y_ub @ b_ub + y_eq @ b_eq)
            worst_dual = min(worst_dual, dual_obj)
            assert dual_obj >= du - tol, f"Dual bound {dual_obj} < {du} at W={W}, LR={LR}"

        assert len(seen) == len(expected_patterns)
        print(f"VERIFIED W={W}: {len(seen)} patterns checked; primal={du:.10f}, min_dual={worst_dual:.10f}")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        check(sys.argv[2])
    else:
        generate()
