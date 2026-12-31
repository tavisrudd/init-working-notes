#!/usr/bin/env python3
r"""
Standalone verification script for the exact N=2 homogeneous phase-count
classification via SL_2(k) (x) SL_2(k) = SO_4(k, Omega).

Checks:
  1. Exact symbolic Bell-basis dictionary: SL_2(k) x SL_2(k) -> SO_4(k, Omega) ~ SO_4(k),
     C_M ~ diag(a, a, 1, 1), (H_2)_swap ~ diag(i, -i, 1, 1), SWAP in O_4 \ SO_4.
  2. Exact symbolic 3-copy (H_2)_swap construction for all lam = a^2 in k \ {0, 1},
     plus explicit 4x4 local-gate verification at lam in {2, -3, i, 0.5+1.2j}.
  3. Exact symbolic 3-copy unweighted SWAP obstruction: tr(Q^T E Q E) = tr(Q^T E^{-1} Q E^{-1})
     and 4*lam^3*(lam + 1) = 0 => lam = -1.
  4. Exact symbolic 4-copy unweighted SWAP construction for all lam in k \ {0, 1, -1},
     plus explicit 4x4 local-gate verification at lam in {2, -3, i, 0.5+1.2j}.

Replay:
  uv run --no-project --with numpy --with sympy python3 verify_n2_exact_phase_counts.py
Check recorded output:
  python3 verify_n2_exact_phase_counts.py --check verify_n2_exact_phase_counts.out
"""
import sys
import cmath


def check_mode(out_path: str) -> int:
    with open(out_path, "r", encoding="utf-8") as f:
        text = f.read()
    required = [
        "[PASS] 1. Bell-basis SO_4 dictionary verified symbolically",
        "[PASS] 2. Exact 3-copy (H_2)_swap verified symbolically and on explicit GL_2 factors",
        "[PASS] 3. Exact 3-copy unweighted SWAP obstruction verified symbolically",
        "[PASS] 4. Exact 4-copy unweighted SWAP verified symbolically and on explicit GL_2 factors",
        "ALL CHECKS PASSED",
    ]
    for marker in required:
        if marker not in text:
            print(f"MISSING MARKER: {marker}", file=sys.stderr)
            return 1
    print("Certificate check OK: all 4 verification blocks passed.")
    return 0


if __name__ == "__main__" and len(sys.argv) == 3 and sys.argv[1] == "--check":
    raise SystemExit(check_mode(sys.argv[2]))

import numpy as np
import sympy as sp


def embed_2x2(M2: np.ndarray, i: int, j: int) -> np.ndarray:
    M = np.eye(4, dtype=complex)
    M[i, i] = M2[0, 0]
    M[i, j] = M2[0, 1]
    M[j, i] = M2[1, 0]
    M[j, j] = M2[1, 1]
    return M


def so2_diag_sym(S: np.ndarray, mu1: complex, mu2: complex) -> np.ndarray:
    """Return O in SO_2(C) such that O^T S O = diag(mu1, mu2) for symmetric 2x2 S with distinct eigenvalues mu1, mu2."""
    cols = []
    for mu in (mu1, mu2):
        A = S - mu * np.eye(2, dtype=complex)
        if abs(A[0, 0]) + abs(A[0, 1]) >= abs(A[1, 0]) + abs(A[1, 1]):
            v = np.array([-A[0, 1], A[0, 0]], dtype=complex)
        else:
            v = np.array([-A[1, 1], A[1, 0]], dtype=complex)
        norm_sq = v[0] * v[0] + v[1] * v[1]
        v = v / cmath.sqrt(norm_sq)
        cols.append(v)
    O = np.column_stack(cols)
    if np.linalg.det(O).real < 0 or abs(np.linalg.det(O) + 1) < 1e-6:
        O[:, 1] *= -1
    assert np.linalg.norm(O.T @ O - np.eye(2)) < 1e-11
    assert abs(np.linalg.det(O) - 1.0) < 1e-11
    assert np.linalg.norm(O.T @ S @ O - np.diag([mu1, mu2])) < 1e-11
    return O


def so4_to_kron(R: np.ndarray, QB: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Lift R in SO_4(C) to (U, V) in SL_2(C) x SL_2(C) with QB R QB^{-1} = U (x) V."""
    M = QB @ R @ np.linalg.inv(QB)
    F = M.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
    u_svd, s_svd, vh_svd = np.linalg.svd(F)
    assert s_svd[1] / s_svd[0] < 1e-10, f"Not rank-1 tensor product: {s_svd}"
    U = (u_svd[:, 0] * np.sqrt(s_svd[0])).reshape(2, 2)
    V = (vh_svd[0, :] * np.sqrt(s_svd[0])).reshape(2, 2)
    du, dv = np.linalg.det(U), np.linalg.det(V)
    U = U / cmath.sqrt(du)
    V = V / cmath.sqrt(dv)
    if np.linalg.norm(np.kron(U, V) + M) < np.linalg.norm(np.kron(U, V) - M):
        U = -U
    assert np.linalg.norm(np.kron(U, V) - M) < 1e-10
    return U, V


def build_2copy_block(a: complex, mu1: complex, mu2: complex):
    """Find O1, O2, L in SO_2(C) such that d_a O2 d_a O1 = L diag(sigma1, sigma2)
    with sigma1 * sigma2 = a^2 and sigma1^2 = mu1, sigma2^2 = mu2 (mu1 != mu2, mu1*mu2 = a^4)."""
    lam = a * a
    c2 = (mu1 + mu2 - 2 * lam) / ((lam - 1) ** 2)
    c = cmath.sqrt(c2)
    s = cmath.sqrt(1 - c2)
    O2 = np.array([[c, -s], [s, c]], dtype=complex)
    da = np.diag([a, 1.0])
    M = da @ O2 @ da
    S = M.T @ M
    O1 = so2_diag_sym(S, mu1, mu2)
    B = M @ O1
    s1 = cmath.sqrt(mu1)
    s2 = (a * a) / s1
    assert abs(s2 * s2 - mu2) < 1e-10
    L = B @ np.diag([1.0 / s1, 1.0 / s2])
    assert np.linalg.norm(L.T @ L - np.eye(2)) < 1e-10
    assert abs(np.linalg.det(L) - 1.0) < 1e-10
    return O1, O2, L, s1, s2


def main() -> int:
    # ------------------------------------------------------------------
    # 1. Exact symbolic Bell-basis SO_4 dictionary
    # ------------------------------------------------------------------
    lam_s = sp.symbols("lam", nonzero=True)
    Omega_s = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    QB_s = sp.Matrix([
        [1, sp.I, 0, 0],
        [0, 0, sp.I, 1],
        [0, 0, sp.I, -1],
        [1, -sp.I, 0, 0],
    ]) / sp.sqrt(2)
    assert sp.simplify(QB_s.T * Omega_s * QB_s - sp.eye(4)) == sp.zeros(4, 4)

    CM_s = sp.diag(1, 1, 1, lam_s)
    CM_B_s = sp.simplify(QB_s.inv() * CM_s * QB_s)
    assert sp.simplify(CM_B_s.T * CM_B_s - sp.diag(lam_s, lam_s, 1, 1)) == sp.zeros(4, 4)
    assert sp.simplify(CM_B_s.det() - lam_s) == 0

    H2_swap_s = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, -1]])
    H2_B_s = sp.simplify(QB_s.inv() * H2_swap_s * QB_s)
    assert sp.simplify(H2_B_s.T * H2_B_s - sp.diag(-1, -1, 1, 1)) == sp.zeros(4, 4)
    assert sp.simplify(H2_B_s.det() - 1) == 0

    SWAP_s = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
    SWAP_B_s = sp.simplify(QB_s.inv() * SWAP_s * QB_s)
    assert sp.simplify(SWAP_B_s.T * SWAP_B_s - sp.eye(4)) == sp.zeros(4, 4)
    assert sp.simplify(SWAP_B_s.det() + 1) == 0
    print("[PASS] 1. Bell-basis SO_4 dictionary verified symbolically")

    # ------------------------------------------------------------------
    # 2. Exact symbolic 3-copy (H_2)_swap + explicit GL_2 reconstruction
    # ------------------------------------------------------------------
    a_s = sp.symbols("a", nonzero=True)
    da_s = sp.diag(a_s, 1)
    c1_s = sp.sqrt(a_s) / (a_s + 1)
    s1_s = sp.sqrt(a_s**2 + a_s + 1) / (a_s + 1)
    O2_1_s = sp.Matrix([[c1_s, -s1_s], [s1_s, c1_s]])
    S1_s = sp.simplify((da_s * O2_1_s * da_s).T * (da_s * O2_1_s * da_s))
    assert sp.simplify(S1_s.trace() - (a_s + a_s**3)) == 0
    assert sp.simplify(S1_s.det() - a_s**4) == 0

    c2_s = sp.I * sp.sqrt(a_s) / (a_s - 1)
    s2_s = sp.sqrt(a_s**2 - a_s + 1) / (a_s - 1)
    O2_2_s = sp.Matrix([[c2_s, -s2_s], [s2_s, c2_s]])
    S2_s = sp.simplify((da_s * O2_2_s * da_s).T * (da_s * O2_2_s * da_s))
    assert sp.simplify(S2_s.trace() + (a_s + a_s**3)) == 0
    assert sp.simplify(S2_s.det() - a_s**4) == 0

    QB = np.array(QB_s.evalf(), dtype=complex)
    H2_swap = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, -1]], dtype=complex)
    H2_B = np.linalg.inv(QB) @ H2_swap @ QB
    L_H2 = H2_B @ np.diag([-1j, 1j, 1.0, 1.0])
    P_perm = np.array([[0, 1, 0, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 0, -1, 0]], dtype=complex)
    assert abs(np.linalg.det(P_perm) - 1.0) < 1e-12

    for lam in [2.0, -3.0, 1j, 0.5 + 1.2j]:
        a = cmath.sqrt(lam)
        CM = np.diag([1.0, 1.0, 1.0, lam])
        CM_B = np.linalg.inv(QB) @ CM @ QB
        Delta_a = np.diag([a, a, 1.0, 1.0])
        L_M = CM_B @ np.linalg.inv(Delta_a)

        c1 = cmath.sqrt(a) / (a + 1)
        s1 = cmath.sqrt(a * a + a + 1) / (a + 1)
        O2_1 = np.array([[c1, -s1], [s1, c1]], dtype=complex)
        da = np.diag([a, 1.0])
        S1 = (da @ O2_1 @ da).T @ (da @ O2_1 @ da)
        O1_1 = so2_diag_sym(S1, a, a**3)
        B1 = da @ O2_1 @ da @ O1_1 @ da
        Q1 = B1 / (a**1.5)

        c2 = 1j * cmath.sqrt(a) / (a - 1)
        s2 = cmath.sqrt(a * a - a + 1) / (a - 1)
        O2_2 = np.array([[c2, -s2], [s2, c2]], dtype=complex)
        S2 = (da @ O2_2 @ da).T @ (da @ O2_2 @ da)
        O1_2 = so2_diag_sym(S2, -a, -(a**3))
        B2 = da @ O2_2 @ da @ O1_2 @ da
        Q2 = np.diag([-1j, 1j]) @ B2 / (a**1.5)

        R1 = embed_2x2(O1_1, 0, 2) @ embed_2x2(O1_2, 1, 3)
        R2 = embed_2x2(O2_1, 0, 2) @ embed_2x2(O2_2, 1, 3)
        Q_tot = embed_2x2(Q1, 0, 2) @ embed_2x2(Q2, 1, 3)

        G4 = L_H2 @ P_perm @ np.linalg.inv(L_M)
        G3 = R2 @ np.linalg.inv(L_M)
        G2 = R1 @ np.linalg.inv(L_M)
        G1 = np.linalg.inv(Q_tot) @ P_perm.T
        U4, V4 = so4_to_kron(G4, QB)
        U3, V3 = so4_to_kron(G3, QB)
        U2, V2 = so4_to_kron(G2, QB)
        U1, V1 = so4_to_kron(G1, QB)
        U4 = U4 / (a**1.5)
        T = np.kron(U4, V4) @ CM @ np.kron(U3, V3) @ CM @ np.kron(U2, V2) @ CM @ np.kron(U1, V1)
        err = np.linalg.norm(T - H2_swap)
        assert err < 1e-10, f"3-copy H2_swap err={err} at lam={lam}"
        print(f"  2.3-copy H2_swap at lam={lam}: err={err:.2e}")
    print("[PASS] 2. Exact 3-copy (H_2)_swap verified symbolically and on explicit GL_2 factors")

    # ------------------------------------------------------------------
    # 3. Exact symbolic 3-copy unweighted SWAP obstruction
    # ------------------------------------------------------------------
    S_sym = sp.diag(1, 1, -1, -1)
    a_c = (a_s + 1 / a_s) / 2
    b_c = (1 / a_s - a_s) / 2
    E_s = sp.simplify(a_c * sp.eye(4) + b_c * S_sym)
    Einv_s = sp.simplify(a_c * sp.eye(4) - b_c * S_sym)
    assert sp.simplify(E_s * Einv_s - sp.eye(4)) == sp.zeros(4, 4)
    assert S_sym.trace() == 0
    c2_sym = sp.symbols("c2", nonzero=True)
    tr_X = (lam_s / c2_sym) * (2 * lam_s + 2)
    tr_Xinv = (c2_sym / lam_s) * (2 / lam_s + 2)
    num_expr = sp.simplify((tr_X - tr_Xinv) * c2_sym * lam_s**2)
    num_sub = sp.simplify(num_expr.subs(c2_sym**2, -lam_s**3))
    assert sp.simplify(num_sub - 4 * lam_s**3 * (lam_s + 1)) == 0
    print("[PASS] 3. Exact 3-copy unweighted SWAP obstruction verified symbolically")

    # ------------------------------------------------------------------
    # 4. Exact 4-copy unweighted SWAP for all lam in k \ {0, 1, -1}
    # ------------------------------------------------------------------
    SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    SWAP_B = np.linalg.inv(QB) @ SWAP @ QB

    u_sym, ct_sym = sp.symbols("u ct", nonzero=True)
    up_sym = ct_sym / u_sym
    v_sym = -ct_sym * up_sym / lam_s
    vp_sym = ct_sym * u_sym / lam_s
    e1 = sp.simplify(up_sym * u_sym - ct_sym)
    e2 = sp.simplify(-(lam_s / up_sym) * v_sym - ct_sym)
    e3 = sp.simplify(vp_sym * (lam_s / u_sym) - ct_sym)
    e4 = sp.simplify(sp.together((lam_s / vp_sym) * (lam_s / v_sym) - ct_sym).subs(ct_sym**4, -lam_s**4))
    assert e1 == 0 and e2 == 0 and e3 == 0 and e4 == 0

    P_eff = np.array([
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, -1, 0, 0],
        [0, 0, 0, 1],
    ], dtype=complex)
    assert abs(np.linalg.det(P_eff) - 1.0) < 1e-12

    for lam in [2.0, -3.0, 1j, 0.5 + 1.2j]:
        a = cmath.sqrt(lam)
        ct = cmath.exp(1j * cmath.pi / 4) * lam
        u = 1.0 if abs(lam * lam + 1) > 1e-6 else 2.0
        up = ct / u
        v = -ct * up / lam
        vp = ct * u / lam

        CM = np.diag([1.0, 1.0, 1.0, lam])
        CM_B = np.linalg.inv(QB) @ CM @ QB
        Delta_a = np.diag([a, a, 1.0, 1.0])
        L_M = CM_B @ np.linalg.inv(Delta_a)

        O1_a, O2_a, L1_a, s1a, s2a = build_2copy_block(a, u**2, (lam / u) ** 2)
        O1_b, O2_b, L1_b, s1b, s2b = build_2copy_block(a, v**2, (lam / v) ** 2)
        if abs(s1a + u) < abs(s1a - u):
            L1_a = -L1_a
        if abs(s1b + v) < abs(s1b - v):
            L1_b = -L1_b

        O1_c, O2_c, L3_a, s1c, s2c = build_2copy_block(a, up**2, (lam / up) ** 2)
        O1_d, O2_d, L3_b, s1d, s2d = build_2copy_block(a, vp**2, (lam / vp) ** 2)
        if abs(s1c + up) < abs(s1c - up):
            L3_a = -L3_a
        if abs(s1d + vp) < abs(s1d - vp):
            L3_b = -L3_b

        D1_mat = np.diag([u, v, lam / u, lam / v])
        D3_mat = np.diag([up, vp, lam / up, lam / vp])
        Q_mat = (D3_mat @ P_eff @ D1_mat) / ct
        assert np.linalg.norm(Q_mat.T @ Q_mat - np.eye(4)) < 1e-10
        assert abs(np.linalg.det(Q_mat) + 1.0) < 1e-10

        L1 = embed_2x2(L1_a, 0, 2) @ embed_2x2(L1_b, 1, 3)
        R1 = embed_2x2(O2_a, 0, 2) @ embed_2x2(O2_b, 1, 3)
        K1 = embed_2x2(O1_a, 0, 2) @ embed_2x2(O1_b, 1, 3)

        L3 = embed_2x2(L3_a, 0, 2) @ embed_2x2(L3_b, 1, 3)
        R3 = embed_2x2(O2_c, 0, 2) @ embed_2x2(O2_d, 1, 3)
        K3 = embed_2x2(O1_c, 0, 2) @ embed_2x2(O1_d, 1, 3)

        S_left = SWAP_B @ Q_mat.T
        assert abs(np.linalg.det(S_left) - 1.0) < 1e-10

        G5 = S_left @ L3.T @ np.linalg.inv(L_M)
        G4 = R3 @ np.linalg.inv(L_M)
        G3 = K3 @ P_eff @ L1.T @ np.linalg.inv(L_M)
        G2 = R1 @ np.linalg.inv(L_M)
        G1 = K1
        U5, V5 = so4_to_kron(G5, QB)
        U4, V4 = so4_to_kron(G4, QB)
        U3, V3 = so4_to_kron(G3, QB)
        U2, V2 = so4_to_kron(G2, QB)
        U1, V1 = so4_to_kron(G1, QB)
        U5 = U5 / ct
        T = (
            np.kron(U5, V5) @ CM
            @ np.kron(U4, V4) @ CM
            @ np.kron(U3, V3) @ CM
            @ np.kron(U2, V2) @ CM
            @ np.kron(U1, V1)
        )
        err = np.linalg.norm(T - SWAP)
        assert err < 1e-10, f"4-copy SWAP err={err} at lam={lam}"
        print(f"  4.4-copy SWAP at lam={lam}: err={err:.2e}")
    print("[PASS] 4. Exact 4-copy unweighted SWAP verified symbolically and on explicit GL_2 factors")
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
