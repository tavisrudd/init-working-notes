"""
Deterministic floating-point verification script for Conic Realizability of Centered Kernel Alignment and the Odd-Cycle Horn Hierarchy:
  1. Deterministic floating-point check of the n=3 1D centered representation witness for F_5(C) = 5*sqrt(5)/4.
  2. Deterministic floating-point check of the unbiased HSIC projection identity and elliptope surjectivity witness.
  3. Deterministic floating-point check of the C_5-supported 4-line SOS identity.
  4. Deterministic floating-point check of Z_m Fourier self-duality (E_m <-> (2/sqrt(m)) L_m for m=5,7,9).
  5. Deterministic floating-point check of odd-cycle DNN_{2k+1} primal + dual certificates and CP_{2k+1} path witness (m=5,7,9,11).
  6. Multi-rank L-BFGS-B numerical check of F_5(C) over real (r=2..8) and complex (r=2..5) PSD factors.

Usage:
  Run full verification (reproduces horn_cka_cert.txt):
    uv run --with numpy --with scipy python3 horn_cka_cert.py --run
  Fast certificate check (<1s, no optimization):
    uv run --with numpy python3 horn_cka_cert.py --check horn_cka_cert.txt
"""
import argparse
import json
import sys
import numpy as np

PHI = (1.0 + np.sqrt(5.0)) / 2.0
TARGET_F5 = 5.0 * np.sqrt(5.0) / 4.0


def verify_exact_witnesses():
    """Fast (<0.5s) deterministic floating-point verification of all proved witnesses and dual certificates."""
    results = {}

    # 1. Explicit n=3 1D centered representations achieving F_5(C) = 5*sqrt(5)/4
    # Orthonormal basis Q of 1_3^perp in R^3:
    q1 = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)
    q2 = np.array([1.0, 1.0, -2.0]) / np.sqrt(6.0)
    Q = np.column_stack([q1, q2])  # 3 x 2, Q^T Q = I_2, 1^T Q = 0
    assert np.max(np.abs(Q.T @ Q - np.eye(2))) < 1e-15
    assert np.max(np.abs(np.ones(3) @ Q)) < 1e-15

    Xs = [Q @ np.array([np.cos(k * np.pi / 5.0), np.sin(k * np.pi / 5.0)]) for k in range(5)]
    Ks = [np.outer(x, x) for x in Xs]  # already centered since 1^T x = 0
    H3 = np.eye(3) - np.ones((3, 3)) / 3.0
    for K in Ks:
        assert np.max(np.abs(H3 @ K @ H3 - K)) < 1e-15
        assert abs(np.linalg.norm(K, 'fro') - 1.0) < 1e-15
    C5 = np.array([[np.sum(Ks[i] * Ks[j]) for j in range(5)] for i in range(5)])
    F5_val = float(sum(C5[i, (i + 1) % 5] - C5[i, (i + 2) % 5] for i in range(5)))
    assert abs(F5_val - TARGET_F5) < 1e-14
    results["n3_pentagon_F5"] = F5_val
    results["n3_pentagon_err"] = abs(F5_val - TARGET_F5)

    # 2. Unbiased HSIC projection identity & elliptope surjectivity
    def hsic_unbiased(K, L):
        n = K.shape[0]
        Kt = K.copy()
        Lt = L.copy()
        np.fill_diagonal(Kt, 0.0)
        np.fill_diagonal(Lt, 0.0)
        ones = np.ones(n)
        t1 = np.sum(Kt * Lt)
        t2 = (ones @ Kt @ ones) * (ones @ Lt @ ones) / ((n - 1) * (n - 2))
        t3 = 2.0 * (ones @ Kt @ Lt @ ones) / (n - 2)
        return (t1 + t2 - t3) / (n * (n - 3))

    def proj_Zn(K):
        n = K.shape[0]
        Kt = K.copy()
        np.fill_diagonal(Kt, 0.0)
        ones = np.ones(n)
        s = Kt @ ones
        a = (s - (ones @ s) / (2.0 * (n - 1)) * ones) / (n - 2)
        P = Kt - np.add.outer(a, a)
        np.fill_diagonal(P, 0.0)
        return P

    rng = np.random.default_rng(2026)
    max_proj_err = 0.0
    for n in [4, 5, 6, 8]:
        for _ in range(10):
            X = rng.standard_normal((n, n))
            Y = rng.standard_normal((n, n))
            K, L = X @ X.T, Y @ Y.T
            h1 = hsic_unbiased(K, L)
            h2 = np.sum(proj_Zn(K) * proj_Zn(L)) / (n * (n - 3))
            max_proj_err = max(max_proj_err, abs(h1 - h2))
    assert max_proj_err < 1e-13
    results["unbiased_hsic_proj_err"] = float(max_proj_err)

    # Explicit elliptope surjectivity witness: realize C_neg = circ(1, -1/4, -1/4, -1/4, -1/4) in E_5 \ DNN_5
    # on n=5 samples (dim Z_5 = 5*(5-3)/2 = 5 >= rank(C_neg) = 4).
    C_neg = 1.25 * np.eye(5) - 0.25 * np.ones((5, 5))
    evals_neg, evecs_neg = np.linalg.eigh(C_neg)
    V = (evecs_neg[:, 1:] * np.sqrt(evals_neg[1:])).T  # 4 x 5, V^T V = C_neg
    # Build orthonormal basis of Z_5 (dim 5)
    basis_mats = []
    for i in range(5):
        for j in range(i + 1, 5):
            E = np.zeros((5, 5))
            E[i, j] = E[j, i] = 1.0
            P = proj_Zn(E)
            for B in basis_mats:
                P = P - np.sum(P * B) * B
            nrm = np.linalg.norm(P, 'fro')
            if nrm > 1e-10:
                basis_mats.append(P / nrm)
    assert len(basis_mats) == 5
    Ks_ell = []
    for i in range(5):
        Ai = sum(V[a, i] * basis_mats[a] for a in range(4))
        lam_min = np.linalg.eigvalsh(Ai)[0]
        Ki = Ai + abs(lam_min) * np.eye(5)
        assert np.linalg.eigvalsh(Ki)[0] >= -1e-14
        Ks_ell.append(Ki)
    C_ell_rec = np.array([
        [hsic_unbiased(Ks_ell[i], Ks_ell[j]) / np.sqrt(hsic_unbiased(Ks_ell[i], Ks_ell[i]) * hsic_unbiased(Ks_ell[j], Ks_ell[j]))
         for j in range(5)] for i in range(5)
    ])
    ell_err = float(np.max(np.abs(C_ell_rec - C_neg)))
    assert ell_err < 1e-13
    results["unbiased_elliptope_err"] = ell_err

    # 3. C_5-supported 4-line SOS identity check
    # Construct C_5-supported PSD matrices A_0..A_4 with A_i A_{i+2} = 0 on R^6
    # A_0 lives on coords {0,1}, A_2 on {2,3}, A_3 on {4,5}; A_1 on {0,1,2,3} (perp A_3);
    # A_4 on {0,1,4,5} (perp A_2); further enforce A_1 A_4 = 0 by splitting {0,1} into {0} for A_1 and {1} for A_4!
    # Wait: even better, take A_0 = B0 B0^T on {0,1}, A_1 = u1 u1^T on {0,1,2,3}, A_4 = u4 u4^T on {0,1,4,5} with <u1, u4> = 0!
    max_sos_err = 0.0
    for _ in range(20):
        B0 = rng.standard_normal((2, 2))
        A0 = np.zeros((6, 6)); A0[:2, :2] = B0 @ B0.T
        B2 = rng.standard_normal((2, 2))
        A2 = np.zeros((6, 6)); A2[2:4, 2:4] = B2 @ B2.T
        B3 = rng.standard_normal((2, 2))
        A3 = np.zeros((6, 6)); A3[4:6, 4:6] = B3 @ B3.T
        u1 = np.zeros(6); u1[:4] = rng.standard_normal(4)
        # Choose u4 on {0,1,4,5} orthogonal to u1 on {0,1}
        u4 = np.zeros(6)
        u4[0], u4[1] = -u1[1], u1[0]
        u4[4:6] = rng.standard_normal(2)
        A1 = np.outer(u1, u1)
        A4 = np.outer(u4, u4)
        As = [A0, A1, A2, A3, A4]
        for i in range(5):
            assert abs(np.sum(As[i] * As[(i + 2) % 5])) < 1e-13
        lhs = sum(np.sum(As[i] * As[i]) - 2.0 * np.sum(As[i] * As[(i + 1) % 5]) for i in range(5))
        # Decompose into V_0 = {0,1} and V_0^perp = {2,3,4,5}
        X0, X1, X4 = A0[:2, :2], A1[:2, :2], A4[:2, :2]
        Y1, Y2, Y3, Y4 = A1[2:, 2:], A2[2:, 2:], A3[2:, 2:], A4[2:, 2:]
        Z1, Z4 = A1[:2, 2:], A4[:2, 2:]
        rhs = (np.sum((X0 - X1 - X4)**2) + np.sum((Y1 - Y2 + Y3 - Y4)**2)
               + 2.0 * np.sum((Z1 + Z4)**2) + 4.0 * np.sum(Y1 * Y4))
        max_sos_err = max(max_sos_err, abs(lhs - rhs))
        assert lhs >= -1e-13
    assert max_sos_err < 1e-12
    results["c5_sos_identity_err"] = float(max_sos_err)

    # 4. Z_m Fourier involution T_m^2 = I and E_m <-> L_m for m = 5, 7, 9
    fourier_errs = {}
    for m in [5, 7, 9]:
        k = m // 2
        # Build (k+1) x (k+1) cosine Fourier matrix on symmetric circulants
        T = np.zeros((k + 1, k + 1))
        for d in range(k + 1):
            T[d, 0] = 1.0 / np.sqrt(m)
            for j in range(1, k + 1):
                T[d, j] = 2.0 * np.cos(2.0 * np.pi * d * j / m) / np.sqrt(m)
        inv_err = float(np.max(np.abs(T @ T - np.eye(k + 1))))
        e_vec = np.zeros(k + 1); e_vec[0] = 1.0; e_vec[1] = 0.5
        l_hat = T @ e_vec
        scale_err = float(abs(l_hat[0] - 2.0 / np.sqrt(m)))
        assert scale_err < 1e-14
        l_hat /= l_hat[0]
        l_exact = np.array([np.cos(np.pi * d / m)**2 for d in range(k + 1)])
        map_err = float(np.max(np.abs(l_hat - l_exact)))
        assert inv_err < 1e-14 and map_err < 1e-14
        fourier_errs[str(m)] = {"involution_err": inv_err, "scale_err": scale_err, "Em_to_Lm_err": map_err}
    results["fourier_duality"] = fourier_errs

    # 5. Odd-cycle DNN_{2k+1} primal + dual certificates and CP_{2k+1} path witness (m=5,7,9,11)
    odd_cycle = {}
    for m in [5, 7, 9, 11]:
        k = m // 2
        c = np.cos(np.pi / m)
        t = 2.0 * c - 1.0
        # Primal DNN witness C*
        C_star = np.array([[(np.cos(2.0 * np.pi * (i - j) / m) + c) / (1.0 + c)
                            for j in range(m)] for i in range(m)])
        ev_C = np.linalg.eigvalsh(C_star)
        assert ev_C[0] >= -1e-14 and np.min(C_star) >= -1e-14
        F_primal = float(sum(C_star[i, (i + 1) % m] - C_star[i, (i + k) % m] for i in range(m)))
        # Dual certificate: S = t*I - (1/2)A_m + (1/2 - beta)B_m >> 0, beta = c - 1/2 > 0
        beta = c - 0.5
        assert beta > 0
        A_m = np.zeros((m, m))
        B_m = np.zeros((m, m))
        for i in range(m):
            A_m[i, (i + 1) % m] = A_m[i, (i - 1) % m] = 1.0
            B_m[i, (i + k) % m] = B_m[i, (i - k) % m] = 1.0
        S = t * np.eye(m) - 0.5 * A_m + (0.5 - beta) * B_m
        ev_S = np.linalg.eigvalsh(S)
        assert ev_S[0] >= -1e-14
        # Check strong duality: <S + beta*B_m, C*> == 0
        gap = float(np.sum((S + beta * B_m) * C_star))
        assert abs(gap) < 1e-13
        # CP_m path witness
        x = np.zeros(m)
        for i in range(k):
            x[i] = np.sqrt(2.0 / (k + 1)) * np.sin(np.pi * (i + 1) / (k + 1))
        C_cp = sum(np.outer(np.roll(x, s), np.roll(x, s)) for s in range(m))
        F_cp = float(sum(C_cp[i, (i + 1) % m] - C_cp[i, (i + k) % m] for i in range(m)))
        cp_exact = m * np.cos(np.pi / (k + 1))
        assert abs(F_cp - cp_exact) < 1e-13
        # 2D m-gon witness
        F_2d = m * (np.cos(np.pi / m)**2 - np.cos(k * np.pi / m)**2)
        odd_cycle[str(m)] = {
            "CP_path": F_cp,
            "CS_2D_gon": float(F_2d),
            "DNN_exact": F_primal,
            "DNN_duality_gap": abs(gap),
            "DNN_S_min_eval": float(ev_S[0]),
            "relative_pos": float((F_2d - F_cp) / (F_primal - F_cp)),
        }
    results["odd_cycles"] = odd_cycle
    return results


def run_numerical_attacks():
    """Multi-rank L-BFGS-B refutation/exploration of F_5 <= 5*sqrt(5)/4 and a - phi*b <= 1/2."""
    from scipy.optimize import minimize

    def opt_real(r, ca, cb, n_restarts, seed):
        rng = np.random.default_rng(seed)
        best = -1e9
        def fg(x):
            Bs = x.reshape(5, r, r)
            As = [B @ B.T for B in Bs]
            norms = [np.linalg.norm(A, 'fro') for A in As]
            An = [A / n for A, n in zip(As, norms)]
            val = sum(ca * np.sum(An[i] * An[(i + 1) % 5]) + cb * np.sum(An[i] * An[(i + 2) % 5]) for i in range(5))
            grad = np.zeros_like(Bs)
            for i in range(5):
                Gi = ca * (An[(i + 1) % 5] + An[(i - 1) % 5]) + cb * (An[(i + 2) % 5] + An[(i - 2) % 5])
                dA = (Gi - np.sum(Gi * An[i]) * An[i]) / norms[i]
                grad[i] = 2.0 * (dA @ Bs[i])
            return -val, -grad.ravel()
        for _ in range(n_restarts):
            x0 = rng.standard_normal(5 * r * r)
            res = minimize(fg, x0, jac=True, method='L-BFGS-B',
                           options={'maxiter': 2000, 'ftol': 1e-15, 'gtol': 1e-12})
            if -res.fun > best:
                best = -res.fun
        return float(best)

    def opt_complex(r, n_restarts, seed):
        rng = np.random.default_rng(seed)
        best = -1e9
        ne = 5 * r * r
        def fg(x):
            Bs = x[:ne].reshape(5, r, r) + 1j * x[ne:].reshape(5, r, r)
            As = [B @ B.conj().T for B in Bs]
            norms = [np.linalg.norm(A, 'fro') for A in As]
            An = [A / n for A, n in zip(As, norms)]
            val = sum(np.real(np.sum(An[i] * An[(i + 1) % 5].conj()))
                      - np.real(np.sum(An[i] * An[(i + 2) % 5].conj())) for i in range(5))
            gre = np.zeros((5, r, r))
            gim = np.zeros((5, r, r))
            for i in range(5):
                Gi = An[(i + 1) % 5] + An[(i - 1) % 5] - An[(i + 2) % 5] - An[(i - 2) % 5]
                dA = (Gi - np.real(np.sum(Gi * An[i].conj())) * An[i]) / norms[i]
                dB = 2.0 * (dA @ Bs[i])
                gre[i] = np.real(dB)
                gim[i] = np.imag(dB)
            return -val, -np.concatenate([gre.ravel(), gim.ravel()])
        for _ in range(n_restarts):
            x0 = rng.standard_normal(2 * ne)
            res = minimize(fg, x0, jac=True, method='L-BFGS-B',
                           options={'maxiter': 2000, 'ftol': 1e-15, 'gtol': 1e-12})
            if -res.fun > best:
                best = -res.fun
        return float(best)

    attacks = {"F5_real": {}, "F5_complex": {}}
    for r in [2, 3, 4, 5, 6, 8]:
        nr = 25 if r <= 6 else 15
        v = opt_real(r, 1.0, -1.0, nr, seed=42 + r)
        attacks["F5_real"][str(r)] = {"max_F5": v, "diff": v - TARGET_F5}
    for r in [2, 3, 4, 5]:
        v = opt_complex(r, 15, seed=200 + r)
        attacks["F5_complex"][str(r)] = {"max_F5": v, "diff": v - TARGET_F5}
    return attacks


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", action="store_true", help="Run full verification + numerical attacks")
    parser.add_argument("--check", type=str, default=None, help="Fast certificate check on stored output file")
    args = parser.parse_args()

    if args.check:
        exact = verify_exact_witnesses()
        with open(args.check, "r") as f:
            text = f.read()
        marker = "CERTIFICATE_JSON:"
        idx = text.find(marker)
        if idx < 0:
            print("FAIL: CERTIFICATE_JSON marker not found", file=sys.stderr)
            sys.exit(1)
        data = json.loads(text[idx + len(marker):].strip())
        # Verify stored numerical attacks are consistent with conjectured bounds
        for r, entry in data["attacks"]["F5_real"].items():
            assert entry["diff"] < 1e-9, f"Real r={r} exceeded bound: {entry}"
            assert entry["diff"] > -1e-6, f"Real r={r} missed pentagon: {entry}"
        for r, entry in data["attacks"]["F5_complex"].items():
            assert entry["diff"] < 1e-9, f"Complex r={r} exceeded bound: {entry}"
            assert entry["diff"] > -1e-6, f"Complex r={r} missed pentagon: {entry}"
        print("CHECK PASSED: all witnesses, dual certificates, and stored numerical records verified.")
        print(f"  n=3 pentagon F_5 err   : {exact['n3_pentagon_err']:.2e}")
        print(f"  unbiased HSIC proj err : {exact['unbiased_hsic_proj_err']:.2e}")
        print(f"  unbiased elliptope err : {exact['unbiased_elliptope_err']:.2e}")
        print(f"  C_5 SOS identity err   : {exact['c5_sos_identity_err']:.2e}")
        for m, oc in exact["odd_cycles"].items():
            print(f"  m={m:>2s}: CP={oc['CP_path']:.6f}, CS_2D={oc['CS_2D_gon']:.6f}, DNN={oc['DNN_exact']:.6f} (gap={oc['DNN_duality_gap']:.1e}, rel={oc['relative_pos']:.4f})")
        sys.exit(0)

    exact = verify_exact_witnesses()
    attacks = run_numerical_attacks()
    payload = {"exact": exact, "attacks": attacks}
    print("Horn-CKA Verification Run")
    print("CERTIFICATE_JSON:")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
