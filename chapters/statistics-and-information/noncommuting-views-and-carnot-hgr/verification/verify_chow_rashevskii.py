#!/usr/bin/env python3
"""
Verification suite for Chow-Rashevskii Collapse of Nonlinear Partial Views
and Step-2 Carnot HGR Spectra.

Checks:
  1. Correlated-Gaussian Heisenberg-circle singular values sigma_k(alpha, rho)
     and exact phase-transition curve eps_crit(rho) (Gauss-Hermite quadrature).
  2. Multi-dimensional non-isotropic bilinear-twist spectrum on R^{2+2} x T^2
     via 2D Gauss-Hermite quadrature vs tensor-product SVD formula.
  3. Diophantine compact-torus phase transition on R^2 x T^2 (A1=1, A2=sqrt(2))
     via Pell convergents.
  4. Compact SO(3) benchmark (pi_1(g)=g e_1, pi_2(g)=g e_2): Legendre eigenvalues
     P_l(0)^2 and rho_max = 1/2.
  5. Non-compact Cauchy obstruction on R^3: deterministic Gauss-Hermite evaluation
     of P(A_M Delta B_M) / Var(1_{A_M}) -> 0 as M -> inf.
  6. Symbolic Lie-bracket rank checks (SymPy) for 3D Heisenberg, 4D Engel, and
     3-view 4D pairwise-nontrivial / jointly-collapsing submersions.

Usage:
  uv run --no-project --with numpy --with scipy --with sympy python3 -B verify_chow_rashevskii.py --check
"""
import argparse
import math
import sys
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import eval_legendre
import sympy as sp


def sigma_k_corr(alpha: float, rho: float, k_arr: np.ndarray) -> np.ndarray:
    """Exact singular values of K_{alpha, rho} on L^2(N(0, 1))."""
    s2 = 1.0 - rho * rho
    delta = math.sqrt((1.0 + rho * rho) ** 2 + 4.0 * alpha * alpha * s2 * s2)
    lam0 = 2.0 / (s2 + delta)
    q = lam0 * math.sqrt(rho * rho + alpha * alpha * s2 * s2)
    return math.sqrt(lam0) * (q ** k_arr)


def check_1_correlated_heisenberg() -> None:
    N = 90
    x, w = hermgauss(N)
    z = np.sqrt(2.0) * x
    p = w / np.sqrt(np.pi)
    sqp = np.sqrt(p)

    max_err = 0.0
    for rho in [0.0, 0.3, -0.5, 0.7]:
        s2 = 1.0 - rho * rho
        for alpha in [0.25, 0.5, 1.0, 2.0]:
            K = (1.0 / math.sqrt(s2)) * np.exp(
                1j * alpha * np.outer(z, z)
                - (rho * rho / (2.0 * s2)) * (z[:, None] ** 2 + z[None, :] ** 2)
                + (rho / s2) * np.outer(z, z)
            )
            A = (sqp[:, None] * K) * sqp[None, :]
            sv = np.linalg.svd(A, compute_uv=False)
            pred = sigma_k_corr(alpha, rho, np.arange(6))
            err = float(np.max(np.abs(sv[:6] - pred)))
            max_err = max(max_err, err)

    # Check golden ratio identity at rho=0, alpha=1
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    sv_gold = sigma_k_corr(1.0, 0.0, np.arange(6))
    gold_err = float(np.max(np.abs(sv_gold - phi ** (-(np.arange(6) + 0.5)))))

    # Check exact phase-transition curve |rho| = sigma_0(eps_crit(rho), rho)
    pt_err = 0.0
    for rho in [0.2, 0.5, 0.7, 0.9]:
        eps_crit = math.sqrt((1.0 + rho**4) / (rho**4 * (1.0 - rho**2)))
        s0 = float(sigma_k_corr(eps_crit, rho, np.array([0]))[0])
        pt_err = max(pt_err, abs(s0 - abs(rho)))

    assert max_err < 1e-10, f"Check 1 failed: max_err={max_err}"
    assert gold_err < 1e-15, f"Golden ratio identity failed: {gold_err}"
    assert pt_err < 1e-15, f"Phase transition curve failed: {pt_err}"
    print(f"[PASS] Check 1 (Correlated Heisenberg): max_err={max_err:.2e}, gold_err={gold_err:.2e}, pt_err={pt_err:.2e}")


def check_2_multidim_carnot() -> None:
    Sigma1 = np.array([[1.5, 0.4], [0.4, 0.8]])
    Sigma2 = np.array([[1.2, -0.3], [-0.3, 1.7]])
    A1 = np.array([[0.35, -0.10], [0.15, 0.25]])
    A2 = np.array([[0.05, 0.30], [-0.20, 0.10]])

    def sym_sqrt(M):
        vals, vecs = np.linalg.eigh(M)
        return (vecs * np.sqrt(vals)) @ vecs.T

    S1h = sym_sqrt(Sigma1)
    S2h = sym_sqrt(Sigma2)

    n1 = 30
    x, w = hermgauss(n1)
    z = np.sqrt(2.0) * x
    p = w / np.sqrt(np.pi)
    Z1, Z2 = np.meshgrid(z, z, indexing="ij")
    pts = np.column_stack([Z1.ravel(), Z2.ravel()])
    wt = (p[:, None] * p[None, :]).ravel()
    sqw = np.sqrt(wt)

    max_err = 0.0
    for nvec in [(1, 0), (0, 1), (1, -1)]:
        Atilde = S1h @ (nvec[0] * A1 + nvec[1] * A2) @ S2h
        K = np.exp(1j * (pts @ Atilde @ pts.T))
        M = (sqw[:, None] * K) * sqw[None, :]
        sv_num = np.linalg.svd(M, compute_uv=False)

        alphas = np.linalg.svd(Atilde, compute_uv=False)
        s_a = sigma_k_corr(float(alphas[0]), 0.0, np.arange(8))
        s_b = sigma_k_corr(float(alphas[1]), 0.0, np.arange(8))
        prod = np.sort(np.outer(s_a, s_b).ravel())[::-1]
        err = float(np.max(np.abs(sv_num[:10] - prod[:10])))
        max_err = max(max_err, err)

    assert max_err < 1e-9, f"Check 2 failed: max_err={max_err}"
    print(f"[PASS] Check 2 (Multi-dim non-isotropic Carnot R^(2+2)xT^2): max_err_top10={max_err:.2e}")


def check_3_diophantine_torus() -> None:
    p_prev, q_prev = 1, 1
    p_curr, q_curr = 3, 2
    sigmas = []
    for _ in range(16):
        alpha = abs(p_curr - q_curr * math.sqrt(2.0))
        s0 = float(sigma_k_corr(alpha, 0.0, np.array([0]))[0])
        assert 0.0 < s0 < 1.0
        sigmas.append(s0)
        p_prev, q_prev, p_curr, q_curr = p_curr, q_curr, 2 * p_curr + p_prev, 2 * q_curr + q_prev
    assert sigmas[-1] > 1.0 - 1e-12, f"Diophantine convergence too slow: {sigmas[-1]}"
    print(f"[PASS] Check 3 (Diophantine torus R^2 x T^2): sigma_0 along Pell convergents reaches {sigmas[-1]:.15f} < 1")


def check_4_so3_benchmark() -> None:
    n_th, n_ph = 40, 80
    u, wu = np.polynomial.legendre.leggauss(n_th)
    ph = np.linspace(0, 2 * np.pi, n_ph, endpoint=False)
    sin_th = np.sqrt(1.0 - u * u)
    X = np.outer(sin_th, np.cos(ph))
    Y = np.outer(sin_th, np.sin(ph))
    W = np.outer(wu / 2.0, np.full(n_ph, 1.0 / n_ph))

    max_err = 0.0
    for l in range(7):
        fx = math.sqrt(2 * l + 1) * eval_legendre(l, X)
        fy = math.sqrt(2 * l + 1) * eval_legendre(l, Y)
        inner = float(np.sum(W * fx * fy))
        pred = float(eval_legendre(l, 0.0))
        max_err = max(max_err, abs(inner - pred))

    assert max_err < 1e-14, f"Check 4 failed: max_err={max_err}"
    print(f"[PASS] Check 4 (Compact SO(3) Peter-Weyl): max_err={max_err:.2e}, rho_max=|P_2(0)|=0.5")


def check_5_cauchy_obstruction() -> None:
    x, w = hermgauss(40)
    z = np.sqrt(2.0) * x
    p = w / np.sqrt(np.pi)
    R = np.outer(z, z).ravel()
    W = np.outer(p, p).ravel()

    ratios = []
    for M in [10.0, 100.0, 1000.0, 10000.0]:
        pM = 0.5 - math.atan(M) / math.pi
        varM = pM * (1.0 - pM)
        diff_prob = np.abs(np.arctan(M + R) - math.atan(M)) / math.pi
        sym_diff = float(np.sum(W * diff_prob))
        ratios.append((M, sym_diff / varM))
    assert ratios[-1][1] < 1e-3 and ratios[-1][1] < ratios[0][1] * 1e-2
    print(f"[PASS] Check 5 (Cauchy non-compact obstruction): ratio(M=10)={ratios[0][1]:.4e} -> ratio(M=1e4)={ratios[-1][1]:.4e}")


def check_6_symbolic_brackets() -> None:
    z1, z2, z3, z4, eps = sp.symbols("z1 z2 z3 z4 eps", real=True)
    coords3 = (z1, z2, z3)
    coords4 = (z1, z2, z3, z4)

    def bracket(X, Y, coords):
        return sp.Matrix([
            sum(X[i] * sp.diff(Y[j], coords[i]) - Y[i] * sp.diff(X[j], coords[i]) for i in range(len(coords)))
            for j in range(len(coords))
        ])

    # (a) 3D Heisenberg: D1 = <d/dz2>, D2 = <d/dz1 + eps*z2 d/dz3>
    X1 = sp.Matrix([0, 1, 0])
    X2 = sp.Matrix([1, 0, eps * z2])
    B12 = bracket(X1, X2, coords3)
    M3 = sp.Matrix.hstack(X1, X2, B12)
    assert sp.simplify(M3.det() - (-eps)) == 0 or sp.simplify(M3.det() - eps) == 0

    # (b) 4D Engel: pi1=(z2,z3,z4), pi2=(z1, z3-z1*z2, z4-z1^2*z2/2)
    E1 = sp.Matrix([1, 0, 0, 0])
    E2 = sp.Matrix([0, 1, z1, z1**2 / 2])
    E12 = bracket(E1, E2, coords4)
    E112 = bracket(E1, E12, coords4)
    M4 = sp.Matrix.hstack(E1, E2, E12, E112)
    assert sp.simplify(M4.det()) == 1

    # (c) 3-view 4D: D1=<d/dz1>, D2=<d/dz2 + z1 d/dz4>, D3=<d/dz3>
    V1 = sp.Matrix([1, 0, 0, 0])
    V2 = sp.Matrix([0, 1, 0, z1])
    V3 = sp.Matrix([0, 0, 1, 0])
    V12 = bracket(V1, V2, coords4)
    V13 = bracket(V1, V3, coords4)
    V23 = bracket(V2, V3, coords4)
    assert V13 == sp.zeros(4, 1) and V23 == sp.zeros(4, 1)
    assert sp.Matrix.hstack(V1, V2, V12).rank() == 3
    assert sp.Matrix.hstack(V1, V2, V3, V12).det() == 1

    print("[PASS] Check 6 (Symbolic Lie brackets): 3D Heisenberg det=+-eps, 4D Engel det=1, 3-view 4D pairwise<=3 / joint=4")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Chow-Rashevskii collapse and step-2 Carnot HGR results.")
    parser.add_argument("--check", action="store_true", help="Run all fast verification checks.")
    args = parser.parse_args()
    check_1_correlated_heisenberg()
    check_2_multidim_carnot()
    check_3_diophantine_torus()
    check_4_so3_benchmark()
    check_5_cauchy_obstruction()
    check_6_symbolic_brackets()
    print("ALL 6 CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
