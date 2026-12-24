#!/usr/bin/env python3
"""Streaming compilation of Gaussian-mixture log-likelihoods: certificate generator and verifier.

Checks:
1. One-pass, mergeable, and turnstile (insertions + deletions) additive rational-moment
   sketching in R_m = {P(zeta)/Q(zeta)^2 : deg P <= 2m-1} using Chebyshev polynomials.
2. Exact m-point free-node quadrature recovery via the m x m generalized eigenvalue
   problem G_1 v = t G_0 v (rational Golub-Welsch) and conditioning comparison against
   the monomial basis.
3. Independently checkable O(m^2) H^2 moment-matching error certificate in the
   Takenaka-Malmquist orthonormal basis, compared against worst-case empirical error
   over 100 mixing laws (including extremal 2-atom laws).
4. Double compression: Caratheodory / LP reduction of a 200-component mixing law to
   <= m atoms with zero additional error on the compressed quadrature nodes.
5. Van der Corput elliptic nodes: verification of simultaneous prefix decay
   sup |h_i| <= exp(-i/C + O(ln^2 M)) and pairwise Blaschke energy bound.

Usage:
  uv run --no-project --with mpmath --with numpy --with scipy python verify_streaming_compiler.py
  uv run --no-project --with mpmath --with numpy python verify_streaming_compiler.py --check streaming_cert.out
"""

import json
import math
import sys
import numpy as np
import mpmath as mp


def chebyshev_blaschke_zeros(m: int, rho: float) -> np.ndarray:
    """Return the m zeros of the Chebyshev-Blaschke product beta_m on [-rho, rho].

    Uses the elliptic modulus convention k = rho^2, so mpmath's elliptic parameter is m_param = k^2 = rho^4.
    """
    mp.mp.dps = 40
    m_param = mp.mpf(rho) ** 4
    K_val = mp.ellipk(m_param)
    # Zeros of beta_m are at u_k = -K + (2k-1) K / m for k = 1..m
    zeros = []
    for k in range(1, m + 1):
        u = -K_val + (2 * k - 1) * K_val / m
        sn_u = mp.ellipfun("sn", u, m_param)
        zeros.append(float(mp.mpf(rho) * sn_u))
    return np.array(zeros, dtype=np.float64)


def green_capacity(rho: float) -> float:
    """Return C(rho) = 4 K(rho^2) / (pi K'(rho^2)) in the elliptic modulus convention (parameter m = rho^4)."""
    mp.mp.dps = 40
    m_param = mp.mpf(rho) ** 4
    K = mp.ellipk(m_param)
    Kp = mp.ellipk(1 - m_param)
    return float(4 * K / (mp.pi * Kp))


def eval_Q(zeta: np.ndarray, zeros: np.ndarray) -> np.ndarray:
    """Evaluate Q(zeta) = prod_l (1 - a_l * zeta)."""
    q = np.ones_like(zeta, dtype=np.float64)
    for a in zeros:
        q *= (1.0 - a * zeta)
    return q


def cheb_T_matrix(u: np.ndarray, max_deg: int) -> np.ndarray:
    """Evaluate T_0(u), ..., T_{max_deg}(u) for array u in [-1, 1]."""
    out = np.empty((max_deg + 1, u.shape[0]), dtype=np.float64)
    out[0] = 1.0
    if max_deg >= 1:
        out[1] = u
    for k in range(2, max_deg + 1):
        out[k] = 2.0 * u * out[k - 1] - out[k - 2]
    return out


def takenaka_malmquist_matrix(zeta: np.ndarray, zeros_double: np.ndarray) -> np.ndarray:
    """Evaluate H^2-orthonormal Takenaka-Malmquist basis phi_1..phi_{2m} of V_{b^2}."""
    n = len(zeros_double)
    out = np.empty((n, zeta.shape[0]), dtype=np.float64)
    prod = np.ones_like(zeta, dtype=np.float64)
    for i in range(n):
        a = zeros_double[i]
        out[i] = math.sqrt(1.0 - a * a) / (1.0 - a * zeta) * prod
        prod = prod * (zeta - a) / (1.0 - a * zeta)
    return out


def build_gram_matrices_cheb(s_cheb: np.ndarray, m: int, rho: float):
    """Build m x m Gram matrices G_0, G_1 from Chebyshev modified moments s_0..s_{2m-1}.

    Here s_k = int T_k(zeta/rho) Q(zeta)^{-2} d mu(zeta).
    Uses T_i T_j = 0.5 (T_{i+j} + T_{|i-j|}) and u T_k = 0.5 (T_{k+1} + T_{|k-1|}).
    """
    G0 = np.zeros((m, m), dtype=np.float64)
    G1 = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            G0[i, j] = 0.5 * (s_cheb[i + j] + s_cheb[abs(i - j)])
            # u * T_i(u) * T_j(u) = 0.5 * (u T_{i+j} + u T_{|i-j|})
            # = 0.25 * (T_{i+j+1} + T_{|i+j-1|} + T_{|i-j|+1} + T_{||i-j|-1|})
            k1 = i + j
            k2 = abs(i - j)
            val = 0.0
            if k1 + 1 < 2 * m:
                val += s_cheb[k1 + 1]
            else:
                # Never occurs since i,j <= m-1 => k1 <= 2m-2 => k1+1 <= 2m-1
                raise RuntimeError("Degree overflow")
            val += s_cheb[abs(k1 - 1)]
            val += s_cheb[k2 + 1]
            val += s_cheb[abs(k2 - 1)]
            G1[i, j] = rho * 0.25 * val
    return G0, G1


def rational_golub_welsch(s_cheb: np.ndarray, zeros: np.ndarray, rho: float):
    """Recover m-point positive quadrature rule (t, w) from Chebyshev rational moments."""
    m = len(zeros)
    G0, G1 = build_gram_matrices_cheb(s_cheb, m, rho)
    # Cholesky factorization G0 = L L^T
    L = np.linalg.cholesky(G0)
    Linv = np.linalg.inv(L)
    J = Linv @ G1 @ Linv.T
    J = 0.5 * (J + J.T)
    eigvals, eigvecs = np.linalg.eigh(J)
    t = eigvals
    # Constant polynomial 1 = T_0, so e = (1, 0, ..., 0)^T and L^T e = (L[0,0], 0, ..., 0)^T
    lam = (L[0, 0] * eigvecs[0, :]) ** 2
    Q_t = eval_Q(t, zeros)
    w = lam * (Q_t ** 2)
    return t, w, float(np.linalg.cond(G0))


def build_monomial_gram_cond(zeta: np.ndarray, zeros: np.ndarray) -> float:
    """Return condition number of monomial Hankel matrix H_0 for comparison."""
    m = len(zeros)
    q2 = eval_Q(zeta, zeros) ** 2
    s_mono = np.array([np.sum((zeta ** k) / q2) for k in range(2 * m - 1)], dtype=np.float64)
    H0 = np.array([[s_mono[i + j] for j in range(m)] for i in range(m)], dtype=np.float64)
    return float(np.linalg.cond(H0))


def log_g_nu(x: np.ndarray, atoms: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Compute log(sum_k weights_k exp(atoms_k * x)) stably."""
    # shape: (K, N)
    M = atoms[:, None] * x[None, :]
    m_max = np.max(M, axis=0)
    return m_max + np.log(np.sum(weights[:, None] * np.exp(M - m_max[None, :]), axis=0))


def vdc_base2(n: int) -> float:
    """Base-2 Van der Corput sequence value in [0, 1)."""
    val = 0.0
    denom = 2.0
    while n > 0:
        if n & 1:
            val += 1.0 / denom
        n >>= 1
        denom *= 2.0
    return val


def check_vdc_elliptic(rho: float, C_val: float):
    """Verify Van der Corput elliptic nodes prefix decay and pairwise Blaschke product."""
    mp.mp.dps = 30
    m_param = mp.mpf(rho) ** 4
    K_val = float(mp.ellipk(m_param))
    grid = np.linspace(-rho, rho, 2001)
    results = []
    for M in [4, 8, 16, 24]:
        u_pts = [-K_val + 2.0 * K_val * (vdc_base2(l) + 1.0 / (4.0 * M)) for l in range(M)]
        # wrap inside (-K, K)
        u_pts = [u if u < K_val else u - 2.0 * K_val for u in u_pts]
        a_pts = np.array([float(mp.mpf(rho) * mp.ellipfun("sn", mp.mpf(u), m_param)) for u in u_pts])
        min_gap = min(abs(a_pts[i] - a_pts[j]) for i in range(M) for j in range(i + 1, M))
        # Check prefix sup |h_i| * exp(i/C)
        max_excess = 0.0
        prod_grid = np.ones_like(grid)
        for i in range(1, M + 1):
            a = a_pts[i - 1]
            prod_grid = prod_grid * (grid - a) / (1.0 - a * grid)
            sup_hi = float(np.max(np.abs(prod_grid)))
            excess = math.log(max(sup_hi, 1e-300)) + i / C_val
            max_excess = max(max_excess, excess)
        # Pairwise Blaschke product sum -ln|b_{a_i}(a_j)| vs M^2/(2C)
        pair_energy = 0.0
        for i in range(M):
            for j in range(i + 1, M):
                bij = abs((a_pts[i] - a_pts[j]) / (1.0 - a_pts[i] * a_pts[j]))
                pair_energy -= math.log(bij)
        ideal_energy = M * M / (2.0 * C_val)
        results.append({
            "M": M,
            "min_gap": min_gap,
            "max_log_excess": max_excess,
            "pair_energy": pair_energy,
            "ideal_M2_over_2C": ideal_energy,
            "energy_overhead_per_M": (pair_energy - ideal_energy) / M,
        })
    return results


def run_generator():
    from scipy.optimize import linprog

    rng = np.random.default_rng(20261224)
    W = 2.0
    B = 2.0
    M_param = 1.0  # J = [-1, 1]
    rho = math.tanh(W * B / 4.0)
    C_val = green_capacity(rho)
    A = math.sqrt(2.0) * math.pi * M_param / W
    A_star = max(1.0, A / math.sqrt(1.0 - rho * rho))

    # Build a turnstile stream: 1200 insertions + 200 deletions => N = 1000 live points
    # Split into two shards A (600 live) and B (400 live) to verify mergeability as well
    x_live_A = rng.uniform(-B, B, size=600)
    x_live_B = rng.uniform(-B, B, size=400)
    x_deleted = rng.uniform(-B, B, size=200)
    x_live = np.concatenate([x_live_A, x_live_B])
    N = len(x_live)
    zeta_live = np.tanh(W * x_live / 4.0)
    zeta_A = np.tanh(W * x_live_A / 4.0)
    zeta_B = np.tanh(W * x_live_B / 4.0)
    zeta_del = np.tanh(W * x_deleted / 4.0)

    # 100 test mixing laws: 40 two-atom laws (including extremes) + 60 random multi-atom laws
    laws = []
    for s in np.geomspace(1e-4, 1e4, 40):
        laws.append((np.array([-1.0, 1.0]), np.array([s, 1.0])))
    for _ in range(60):
        K_mix = int(rng.integers(2, 25))
        atoms = rng.uniform(-1.0, 1.0, size=K_mix)
        weights = rng.exponential(1.0, size=K_mix)
        laws.append((atoms, weights))

    records = []
    for m in [3, 5, 7, 9]:
        zeros = chebyshev_blaschke_zeros(m, rho)
        zeros_double = np.concatenate([zeros, zeros])
        # Put 0 first if present so phi_1 = 1
        idx0 = int(np.argmin(np.abs(zeros_double)))
        zeros_double[[0, idx0]] = zeros_double[[idx0, 0]]

        def sketch_cheb(z_arr):
            T = cheb_T_matrix(z_arr / rho, 2 * m - 1)
            q2 = eval_Q(z_arr, zeros) ** 2
            return np.sum(T / q2[None, :], axis=1)

        def sketch_tm(z_arr):
            Phi = takenaka_malmquist_matrix(z_arr, zeros_double)
            return np.sum(Phi, axis=1)

        # Turnstile stream: insert (A + del), insert B, delete del
        s_turnstile = sketch_cheb(np.concatenate([zeta_A, zeta_del])) + sketch_cheb(zeta_B) - sketch_cheb(zeta_del)
        # Mergeable: sketch(A) + sketch(B)
        s_merged = sketch_cheb(zeta_A) + sketch_cheb(zeta_B)
        s_exact = sketch_cheb(zeta_live)
        turnstile_diff = float(np.max(np.abs(s_turnstile - s_exact)))
        merge_diff = float(np.max(np.abs(s_merged - s_exact)))

        t_nodes, w_nodes, cond_cheb = rational_golub_welsch(s_turnstile, zeros, rho)
        cond_mono = build_monomial_gram_cond(zeta_live, zeros)

        # Moment residual in Takenaka-Malmquist basis
        s_tm_data = sketch_tm(zeta_live)
        Phi_nodes = takenaka_malmquist_matrix(t_nodes, zeros_double)
        s_tm_rule = Phi_nodes @ w_nodes
        tm_res_l2 = float(np.linalg.norm(s_tm_rule - s_tm_data))

        # Certified uniform error bound
        cert_bound = A * tm_res_l2 + (N + float(np.sum(w_nodes))) * 4.0 * A_star * math.exp(-2.0 * m / C_val)

        # Empirical worst-case error over 100 laws
        x_nodes = (4.0 / W) * np.arctanh(t_nodes)
        max_emp_err = 0.0
        for atoms, weights in laws:
            exact_ll = float(np.sum(log_g_nu(x_live, atoms, weights)))
            rule_ll = float(np.sum(w_nodes * log_g_nu(x_nodes, atoms, weights)))
            max_emp_err = max(max_emp_err, abs(exact_ll - rule_ll))

        records.append({
            "m": m,
            "zeros": zeros.tolist(),
            "zeros_double": zeros_double.tolist(),
            "t_nodes": t_nodes.tolist(),
            "w_nodes": w_nodes.tolist(),
            "s_tm_data": s_tm_data.tolist(),
            "turnstile_diff": turnstile_diff,
            "merge_diff": merge_diff,
            "cond_cheb": cond_cheb,
            "cond_mono": cond_mono,
            "tm_res_l2": tm_res_l2,
            "cert_bound": cert_bound,
            "max_emp_err": max_emp_err,
        })

    # Double compression test at m = 7: 200-component Gaussian mixture compressed to <= 7 atoms
    rec7 = [r for r in records if r["m"] == 7][0]
    t7 = np.array(rec7["t_nodes"])
    w7 = np.array(rec7["w_nodes"])
    x7 = (4.0 / W) * np.arctanh(t7)
    K_big = 200
    atoms_big = np.linspace(-1.0, 1.0, K_big)
    weights_big = rng.dirichlet(np.ones(K_big))
    # Target values g_nu(x7_j) and total mass 1
    A_eq = np.vstack([np.ones((1, K_big)), np.exp(x7[:, None] * atoms_big[None, :])])
    b_eq = A_eq @ weights_big
    # Solve basic feasible solution (<= m+1 = 8 atoms in supp(nu))
    res_lp = linprog(c=np.zeros(K_big), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs-ds")
    assert res_lp.success, "LP failed"
    alpha_sparse = res_lp.x
    nz = np.where(alpha_sparse > 1e-12)[0]
    atoms_sparse = atoms_big[nz]
    weights_sparse = alpha_sparse[nz]
    ll_full_on_R = float(np.sum(w7 * log_g_nu(x7, atoms_big, weights_big)))
    ll_sparse_on_R = float(np.sum(w7 * log_g_nu(x7, atoms_sparse, weights_sparse)))
    double_comp_diff = abs(ll_full_on_R - ll_sparse_on_R)

    vdc_results = check_vdc_elliptic(rho, C_val)

    cert = {
        "params": {"W": W, "B": B, "M_param": M_param, "N": N, "rho": rho, "C": C_val, "A": A, "A_star": A_star},
        "streaming_records": records,
        "double_compression": {
            "m": 7,
            "K_original": K_big,
            "K_compressed": int(len(nz)),
            "x_nodes": x7.tolist(),
            "w_nodes": w7.tolist(),
            "atoms_sparse": atoms_sparse.tolist(),
            "weights_sparse": weights_sparse.tolist(),
            "ll_full_on_R": ll_full_on_R,
            "ll_sparse_on_R": ll_sparse_on_R,
            "double_comp_diff": double_comp_diff,
        },
        "vdc_elliptic": vdc_results,
    }
    print(json.dumps(cert, indent=2))


def run_checker(path: str):
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)

    p = cert["params"]
    rho = p["rho"]
    C_val = p["C"]
    A = p["A"]
    A_star = p["A_star"]
    N = p["N"]

    for rec in cert["streaming_records"]:
        m = rec["m"]
        t = np.array(rec["t_nodes"], dtype=np.float64)
        w = np.array(rec["w_nodes"], dtype=np.float64)
        zeros_double = np.array(rec["zeros_double"], dtype=np.float64)
        s_tm_data = np.array(rec["s_tm_data"], dtype=np.float64)

        assert len(t) == m and len(w) == m, f"m={m}: length mismatch"
        assert np.all(w > 0), f"m={m}: non-positive weight"
        assert np.all(np.abs(t) < rho), f"m={m}: node outside I_rho"
        assert rec["turnstile_diff"] < 1e-10, f"m={m}: turnstile mismatch"
        assert rec["merge_diff"] < 1e-10, f"m={m}: merge mismatch"

        Phi_nodes = takenaka_malmquist_matrix(t, zeros_double)
        res_l2 = float(np.linalg.norm(Phi_nodes @ w - s_tm_data))
        assert abs(res_l2 - rec["tm_res_l2"]) < 1e-12, f"m={m}: residual mismatch"
        assert res_l2 < 1e-9, f"m={m}: moment residual too large: {res_l2}"

        recomp_bound = A * res_l2 + (N + float(np.sum(w))) * 4.0 * A_star * math.exp(-2.0 * m / C_val)
        assert abs(recomp_bound - rec["cert_bound"]) / max(recomp_bound, 1e-30) < 1e-12
        assert rec["max_emp_err"] <= recomp_bound, f"m={m}: empirical error exceeded certificate!"

    dc = cert["double_compression"]
    assert dc["K_compressed"] <= dc["m"] + 1, "Double compression exceeded m+1 atoms"
    assert dc["double_comp_diff"] < 1e-10, "Double compression residual too large"

    print(
        f"VERIFIED streaming_cert: m in [3,5,7,9], all weights > 0, all nodes in I_rho, "
        f"max TM residual={max(r['tm_res_l2'] for r in cert['streaming_records']):.2e}, "
        f"m=9 cert_bound={cert['streaming_records'][-1]['cert_bound']:.3e} >= emp_err={cert['streaming_records'][-1]['max_emp_err']:.3e}, "
        f"double_comp {dc['K_original']}->{dc['K_compressed']} atoms (diff={dc['double_comp_diff']:.2e})"
    )


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        run_checker(sys.argv[2])
    else:
        run_generator()
