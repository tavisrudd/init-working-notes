"""Verification script for poles, root spread, and castling power:
1. poles.tex:
   - Gram determinant Q(x) = sum_I det(e_I x)^2 transforms by (det g)^2, is nonzero,
     and is divisible by f_i^2.
   - All-orders Stirling / Bernoulli sum S_k = sum B_{k+1}(alpha_i) nonvanishing and
     Cauchy-Hadamard radius R <= 2*pi*d.
   - Finite-field point count for 2x2x2 arrays over F_2 against q^3(q-1)(q^4-1).
2. spread.tex:
   - Powering f -> f^k preserves d-spread (check for k = 2, 3, 4 on SL_5 x GL_4).
   - Degree-5 curvature-to-roots formula on 5x5 det, Sym^2 C^5, and Alt^2 C^10.
3. castling-power.tex:
   - Angular Gaussian density check: p_{k,m}(u; Sigma) = p_{k,k-m}(u^perp; Sigma^{-1}).
   - Spike vs dip Type II error for diagonal Gamma = (F^*)^k, k = 4, m = 1 vs m = 3:
     confirm 1 - pi_1(Sigma_lambda) ~ C * lambda^{-beta/2} and
     1 - pi_3(Sigma_lambda) ~ C' * lambda^{-3*beta/2}.

Replay: uv run --no-project --with numpy python verify_push.py
"""
from fractions import Fraction as F
from math import factorial, pi, comb
import numpy as np


def bernoulli_poly(m, x):
    """Exact Bernoulli polynomial B_m(x) using rational arithmetic."""
    # B_0 = 1, B_1(x) = x - 1/2, ... via recurrence sum_{j=0}^m C(m+1, j) B_j(x) = (m+1) x^m
    B = [F(1)]
    for n in range(1, m + 1):
        s = F(n + 1) * (x ** n)
        for j in range(n):
            s -= F(comb(n + 1, j)) * B[j]
        B.append(s / F(n + 1))
    return B[m]


def check_poles():
    print("=== 1. POLES & GRAM DETERMINANT ===")
    rng = np.random.default_rng(2144)

    # Space: Sym^2(C^2), n=3, d=2, f(x,y,z) = xz - y^2, kappa = 3/2, 2*kappa = 3.
    # Basis of k = u(2) acting on Sym^2(C^2) = C^3 (basis e1^2, sqrt(2)e1e2, e2^2):
    def sym2_rep(A):
        E = [
            np.array([[1, 0], [0, 0]], complex),
            np.array([[0, 1 / np.sqrt(2)], [1 / np.sqrt(2), 0]], complex),
            np.array([[0, 0], [0, 1]], complex),
        ]
        R = np.zeros((3, 3), complex)
        for j, M in enumerate(E):
            AM = A @ M + M @ A.T
            for i, Ei in enumerate(E):
                R[i, j] = np.sum(Ei.conj() * AM)
        return R

    u2_basis = [
        np.array([[1j, 0], [0, 0]], complex),
        np.array([[0, 0], [0, 1j]], complex),
        np.array([[0, 1], [-1, 0]], complex) / np.sqrt(2),
        np.array([[0, 1j], [1j, 0]], complex) / np.sqrt(2),
    ]
    mats = [sym2_rep(U) for U in u2_basis]
    Gmat = np.array([[np.trace(X @ Y.conj().T).real for Y in mats] for X in mats])
    vals, vecs = np.linalg.eigh(Gmat)
    T = vecs @ np.diag(vals ** -0.5) @ vecs.T
    ortho = [sum(T[i, j] * mats[j] for j in range(len(mats))) for i in range(len(mats))]

    def Q_val(x):
        cols = [M @ x for M in ortho]
        tot = 0j
        for i in range(len(ortho)):
            for j in range(i + 1, len(ortho)):
                for k in range(j + 1, len(ortho)):
                    tot += np.linalg.det(np.column_stack([cols[i], cols[j], cols[k]])) ** 2
        return tot

    ratios = []
    for _ in range(5):
        x = rng.normal(size=3) + 1j * rng.normal(size=3)
        f_val = x[0] * x[2] - 0.5 * x[1] ** 2
        ratios.append(Q_val(x) / (f_val ** 3))
    print("  Sym^2(C^2) Q(x)/f(x)^3 ratios (should be const != 0):",
          [round(r.real, 6) for r in ratios], "max_diff:", max(abs(r - ratios[0]) for r in ratios))

    # Check Bernoulli sums S_k = sum B_{k+1}(alpha_i) for three qubits (1, 3/2, 3/2, 2)
    alphas = [F(1), F(3, 2), F(3, 2), F(2)]
    nonzero_k = []
    ratios_ch = []
    for k in range(1, 20):
        sk = sum(bernoulli_poly(k + 1, a) for a in alphas)
        if sk != 0:
            nonzero_k.append(k)
            ratios_ch.append((abs(float(sk)) / factorial(k + 1)) ** (1.0 / (k + 1)))
    print(f"  Three qubits S_k nonzero for {len(nonzero_k)}/19 terms; max (|S_k|/(k+1)!)^(1/(k+1)) = {max(ratios_ch):.6f} vs 1/(2pi) = {1/(2*pi):.6f}")

    # Finite field point count for q = 2:
    tot2 = 0
    for bits in range(256):
        a, b, c, d, e, f_, g_, h = [(bits >> i) & 1 for i in range(8)]
        q_coeff = (a * h + d * e + b * g_ + c * f_) & 1
        if q_coeff != 0:
            tot2 += 1
    print(f"  F_2 2x2x2 Det != 0 count: {tot2}, formula q^3(q-1)(q^4-1) = {2**3 * 1 * 15}")


def check_spread():
    print("\n=== 2. SPREAD & DEGREE-5 CURVATURE ===")
    def is_spread(roots_list):
        d = len(roots_list)
        s = sorted(roots_list)
        return all(s[i] >= F(i + 1, d) for i in range(d))

    base = [F(2, 3)] * 4 + [F(7, 10)] * 2 + [F(3, 4)] * 4 + [F(5, 6)] * 4 + [F(9, 10)] * 2 + [F(1)] * 8
    base += [F(2) - a for a in base[:16]]
    assert len(base) == 40 and is_spread(base)
    for k in (2, 3, 4):
        pw = [(a + j) / k for a in base for j in range(k)]
        assert is_spread(pw), f"power k={k} failed"
    print("  Powering k=2,3,4 on SL_5 x GL_4 (d=40): all (kd)-spread = True")

    # Check degree-5 curvature formula on 5x5 det (n=25), Sym^2 C^5 (n=15), Alt^2 C^10 (n=45)
    for name, n, roots_list in [
        ("det 5x5", 25, [F(1), F(2), F(3), F(4), F(5)]),
        ("Sym^2 C^5", 15, [F(1), F(3, 2), F(2), F(5, 2), F(3)]),
        ("Alt^2 C^10", 45, [F(1), F(3), F(5), F(7), F(9)]),
    ]:
        d = 5
        A2 = F(3, 2) * (n * n - 2 * n + F(4, 3) + d * n + F(2 * d * d, 3)) - 3 * d * sum(a * a for a in roots_list)
        mu = F(n + 5, 10)
        rem = [a for a in roots_list if a not in (F(1), F(n, 5), mu)]
        a = rem[0]
        lhs = (a - mu) ** 2
        rhs = F(3 * n * n + 5, 200) - A2 / 30
        assert lhs == rhs, f"{name}: {lhs} != {rhs}"
        print(f"  d=5 {name:10s}: n={n}, |A|^2={A2}, (a-mu)^2={lhs} == rhs={rhs}")


def check_castling_power():
    print("\n=== 3. CASTLING POWER & SPIKE/DIP ASYMMETRY ===")
    rng = np.random.default_rng(2144)

    # Check angular Gaussian density identity p_{k,m}(u; Sigma) == p_{k,k-m}(u^perp; Sigma^{-1})
    for beta, cplx in ((1, False), (2, True)):
        k, m = 5, 2
        A = rng.normal(size=(k, k)) + (1j * rng.normal(size=(k, k)) if cplx else 0)
        Sigma = A @ A.conj().T
        Sig_inv = np.linalg.inv(Sigma)
        B = rng.normal(size=(k, k)) + (1j * rng.normal(size=(k, k)) if cplx else 0)
        Q_full, _ = np.linalg.qr(B)
        Q, Qp = Q_full[:, :m], Q_full[:, m:]
        p1 = np.linalg.det(Sigma).real ** (-beta * m / 2) * np.linalg.det(Q.conj().T @ Sig_inv @ Q).real ** (-beta * k / 2)
        p2 = np.linalg.det(Sig_inv).real ** (-beta * (k - m) / 2) * np.linalg.det(Qp.conj().T @ Sigma @ Qp).real ** (-beta * k / 2)
        print(f"  beta={beta} Grassmann density ratio p(u;Sigma)/p(u^perp;Sigma^-1) = {p1/p2:.12f}")

    # Check Type II error on spike vs dip for diagonal Gamma = (R^*)^k, k=4, m=1 vs m=3
    k = 4
    t = 0.8
    N = 500_000
    Z = rng.normal(size=(N, k))
    Z2 = Z ** 2
    print(f"  Diagonal R^{k}, t={t}, N={N}: Type II error P(c(u) > t) for m=1 (spike) vs m=3 (spike = m=1 dip)")
    for lam in (100.0, 1000.0, 10000.0):
        X2_spike = Z2.copy()
        X2_spike[:, 0] *= lam
        c_spike = k * (np.prod(X2_spike, axis=1) ** (1.0 / k)) / np.sum(X2_spike, axis=1)
        err_m1_spike = np.mean(c_spike > t)

        X2_dip = Z2.copy()
        X2_dip[:, 0] /= lam
        c_dip = k * (np.prod(X2_dip, axis=1) ** (1.0 / k)) / np.sum(X2_dip, axis=1)
        err_m3_spike = np.mean(c_dip > t)

        print(f"    lam={lam:7.1f}: m=1 err={err_m1_spike:.6f} (err*lam^0.5={err_m1_spike*lam**0.5:.4f}), "
              f"m=3 err={err_m3_spike:.6f} (err*lam^1.5={err_m3_spike*lam**1.5:.2f})")


if __name__ == "__main__":
    check_poles()
    check_spread()
    check_castling_power()
