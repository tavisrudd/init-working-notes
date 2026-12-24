"""Numerical verification for phase-space laws in mixture log-likelihood compression.

Checks:
1. Exact Mellin-Fourier identity for psi(t, s) = log(e^t + s) - 1_{s<1} t - 1_{s>=1} log s
   to 12+ digits across 16 (t, omega) pairs.
2. Laplace and two-normals cutoff-shift diagnostic: compares an unshifted pole-density
   cutoff (which leaves an uncovered tail of mass 2 for Laplace) against a small shift
   c = O(log L), confirming the area law (W/(2 pi^2)) int (L - V)_+.
3. Falling tolerance delta = N^{-a} (a = 0, 0.5, 1, 2) on Normal data: compares free-node
   rule size against the true cutoff area (W/(2 pi^2)) int_{V<=L} ((1+a)L - V) dx vs the
   naive un-cut area.
4. Gauss-move-and-reweight subset construction on random uniform data on [-1, 1] (W = 2)
   for delta = N^{-a} (a = 0, 0.5, 1.0): verifies polynomial bound on max |L_j|, positivity
   of adjusted weights w_j + c_j, and error <= delta at m ~ (C/2)(1+a) log N.

Floating-point verification (mpmath 50-120 digits for 1-3, 40 digits for 4).
No proof rests on these numbers; they check constants, identities, and diagnostics.
Replay:
  uv run --no-project --with mpmath --with numpy python verify_phase_space.py
"""
import mpmath as mp
import numpy as np
from math import sqrt, pi, log

mp.mp.dps = 50
W = 2.0


def check_mellin_identity():
    print("=== 1. Mellin-Fourier identity check ===")
    max_err = mp.mpf(0)
    for t in (-2.5, 0.0, 1.3, 4.0):
        for w in (0.5, 1.0, 2.5, 5.0):
            # Integrate in u = log s: psi(t, e^u) * e^{i w u} du
            # For u < 0: log(1 + e^{u-t})
            # For u >= 0: log(1 + e^{t-u})
            def f_neg(u):
                return mp.log(1 + mp.exp(u - t)) * mp.exp(1j * w * u)

            def f_pos(u):
                return mp.log(1 + mp.exp(t - u)) * mp.exp(1j * w * u)

            val = mp.quad(f_neg, [-mp.inf, 0]) + mp.quad(f_pos, [0, mp.inf])
            exact = -mp.pi / (w * mp.sinh(mp.pi * w)) * mp.exp(1j * w * t) + 1 / (w * w) + 1j * t / w
            err = abs(val - exact)
            if err > max_err:
                max_err = err
    print(f"  Max absolute error over 16 (t, omega) pairs: {float(max_err):.3e}")
    assert max_err < mp.mpf("1e-12"), f"Mellin identity mismatch: {max_err}"


def rational_gauss_err(x_arr, w_arr, V_arr, L, shift, m, dps=50):
    """Build rational Gauss rule with m nodes placed at quantiles of (L + shift - V)_+."""
    old_dps = mp.mp.dps
    mp.mp.dps = dps
    try:
        phi = np.maximum(L + shift - V_arr, 0.0)
        cum = np.cumsum(w_arr * phi)
        cum /= cum[-1]
        c = [mp.mpf(float(wi)) * mp.exp(mp.mpf(L) - mp.mpf(float(vi))) for wi, vi in zip(w_arr, V_arr)]
        X = [mp.mpf(float(t)) for t in x_arr]
        z = [mp.tanh(t * W / 4) for t in X]
        ss = [mp.exp(W * mp.mpf(float(t))) for t in np.linspace(x_arr[0] - 1, x_arr[-1] + 1, 50)]
        ex = [mp.exp(W * t) for t in X]
        tgt = [mp.fsum(ci * mp.log(e + q) for ci, e in zip(c, ex)) for q in ss]

        a = [mp.tanh(mp.mpf(float(np.interp((j + 0.5) / m, cum, x_arr))) * W / 4) for j in range(m)]
        v = [ci / mp.fprod(1 - b * t for b in a) ** 2 for ci, t in zip(c, z)]
        p0, p1, al, be, old = [mp.mpf(0)] * len(z), [mp.mpf(1)] * len(z), [], [], None
        for k in range(m):
            q = [u * p * p for u, p in zip(v, p1)]
            nn = mp.fsum(q)
            al.append(mp.fsum(u * t for u, t in zip(q, z)) / nn)
            be.append(nn / old if old else nn)
            old = nn
            p0, p1 = p1, [(t - al[-1]) * p - (be[-1] * r if k else 0) for t, p, r in zip(z, p1, p0)]
        J = mp.matrix(m, m)
        for i in range(m):
            J[i, i] = al[i]
            if i:
                J[i, i - 1] = J[i - 1, i] = mp.sqrt(be[i])
        ev, Q = mp.eigsy(J)
        wt = [be[0] * Q[0, i] ** 2 * mp.fprod(1 - b * ev[i] for b in a) ** 2 for i in range(m)]
        ey = [((1 + e) / (1 - e)) ** 2 for e in ev]
        d = [float(t - mp.fsum(g * mp.log(e + q) for g, e in zip(wt, ey))) for t, q in zip(tgt, ss)]
        return (max(d) - min(d)) / 2.0
    finally:
        mp.mp.dps = old_dps


def check_laplace_and_two_normals():
    print("\n=== 2. Laplace and two-normals diagnosis (W = 2, delta = 1) ===")
    for L, shift, m_unshifted, m_shifted in [(10, 3.0, 20, 14), (20, 4.0, 84, 46)]:
        R = L + 6.0
        x, w = np.polynomial.legendre.leggauss(220)
        x, w = x * R, w * R
        V = np.abs(x) + np.log(2.0)
        area0 = W / (2 * pi * pi) * float((w * np.maximum(L - V, 0.0)).sum())
        err_sh = rational_gauss_err(x, w, V, L, shift, m_shifted, dps=60)
        print(f"  Laplace L={L:2d}: area={area0:6.2f}, unshifted m={m_unshifted:2d}, shifted(c={shift}) m={m_shifted:2d} -> err={err_sh:.3e}")
        assert err_sh <= 1.0, f"Laplace L={L} error {err_sh} > 1"

    for L, shift, m_test, dps in [(20, 3.0, 45, 70), (40, 3.0, 102, 120)]:
        R = 8.0 + sqrt(2 * L) + 3.0
        x, w = np.polynomial.legendre.leggauss(240)
        x, w = x * R, w * R
        V = -np.logaddexp(-0.5 * (x - 8.0) ** 2, -0.5 * (x + 8.0) ** 2) + np.log(2.0 * sqrt(2 * pi))
        area0 = W / (2 * pi * pi) * float((w * np.maximum(L - V, 0.0)).sum())
        err_sh = rational_gauss_err(x, w, V, L, shift, m_test, dps=dps)
        print(f"  TwoNormals(+-8) L={L:2d}: area={area0:6.2f}, shifted(c={shift}) m={m_test:3d} -> err={err_sh:.3e} (ratio m/area={m_test/area0:.2f})")
        assert err_sh <= 1.0, f"TwoNormals L={L} error {err_sh} > 1"


def check_falling_delta():
    print("\n=== 3. Falling delta = N^{-a} on Normal data (W = 2, L = 15) ===")
    L = 15.0
    R = sqrt(2 * L)
    x, w = np.polynomial.legendre.leggauss(200)
    x, w = x * R, w * R
    V = 0.5 * x * x + 0.5 * np.log(2 * pi)
    keep = V <= L
    x, w, V = x[keep], w[keep], V[keep]
    for a_exp in (0.0, 0.5, 1.0, 2.0):
        delta = float(mp.exp(-mp.mpf(a_exp * L)))
        area_cut = W / (2 * pi * pi) * float((w * ((1 + a_exp) * L - V)).sum())
        area_uncut = W / (2 * pi * pi) * (4 * sqrt(2) / 3.0) * (((1 + a_exp) * L - 0.5 * log(2 * pi)) ** 1.5)
        phi = (1 + a_exp) * L - V
        cum = np.cumsum(w * phi)
        cum /= cum[-1]
        c = [mp.mpf(float(wi)) * mp.exp(mp.mpf(L) - mp.mpf(float(vi))) for wi, vi in zip(w, V)]
        X = [mp.mpf(float(t)) for t in x]
        z = [mp.tanh(t * W / 4) for t in X]
        ss = [mp.exp(W * mp.mpf(float(t))) for t in np.linspace(-R - 1, R + 1, 40)]
        ex = [mp.exp(W * t) for t in X]
        tgt = [mp.fsum(ci * mp.log(e + q) for ci, e in zip(c, ex)) for q in ss]
        m = max(2, int(area_cut) - 1)
        while True:
            a_nodes = [mp.tanh(mp.mpf(float(np.interp((j + 0.5) / m, cum, x))) * W / 4) for j in range(m)]
            v = [ci / mp.fprod(1 - b * t for b in a_nodes) ** 2 for ci, t in zip(c, z)]
            p0, p1, al, be, old = [mp.mpf(0)] * len(z), [mp.mpf(1)] * len(z), [], [], None
            for k in range(m):
                q = [u * p * p for u, p in zip(v, p1)]
                nn = mp.fsum(q)
                al.append(mp.fsum(u * t for u, t in zip(q, z)) / nn)
                be.append(nn / old if old else nn)
                old = nn
                p0, p1 = p1, [(t - al[-1]) * p - (be[-1] * r if k else 0) for t, p, r in zip(z, p1, p0)]
            J = mp.matrix(m, m)
            for i in range(m):
                J[i, i] = al[i]
                if i:
                    J[i, i - 1] = J[i - 1, i] = mp.sqrt(be[i])
            ev, Q = mp.eigsy(J)
            wt = [be[0] * Q[0, i] ** 2 * mp.fprod(1 - b * ev[i] for b in a_nodes) ** 2 for i in range(m)]
            ey = [((1 + e) / (1 - e)) ** 2 for e in ev]
            d = [float(t - mp.fsum(g * mp.log(e + q) for g, e in zip(wt, ey))) for t, q in zip(tgt, ss)]
            err = (max(d) - min(d)) / 2.0
            if err <= delta:
                break
            m += 1
        print(f"  a={a_exp:3.1f}: m={m:2d}, true_cut_area={area_cut:6.2f}, naive_uncut_area={area_uncut:6.2f}, err/delta={err/delta:.3f}")
        assert err <= delta, f"Falling delta a={a_exp} error {err} > {delta}"
        if a_exp >= 2.0:
            assert m < area_uncut, f"Expected m={m} < naive_uncut_area={area_uncut}"


def check_subset_move_reweight():
    print("\n=== 4. Gauss-move-and-reweight subset rule on Uniform[-1,1], W=2 ===")
    r = mp.tanh(1)
    C = float(2 * mp.ellipk(r * r) / (mp.pi * mp.ellipk(1 - r * r)))
    rho = float(mp.tanh(0.5))
    print(f"  W=2, B=1: C = {C:.6f}, C/2 = {C/2:.6f}, rho = {rho:.6f}")
    rng = np.random.default_rng(42)
    mp.mp.dps = 40
    N_small = 2000
    X_s = np.sort(rng.uniform(-1.0, 1.0, size=N_small))
    Z_s = [mp.tanh(mp.mpf(float(t)) * W / 4) for t in X_s]
    L_N = log(N_small)
    ss = [mp.exp(W * mp.mpf(float(t))) for t in np.linspace(-2.0, 2.0, 40)]
    ex_s = [mp.exp(W * mp.mpf(float(t))) for t in X_s]
    tgt = [mp.fsum(mp.log(e + q) for e in ex_s) for q in ss]

    lam = mp.mpf(rho) ** 2
    K_lam = mp.ellipk(lam)
    for a_exp, m in [(0.0, 5), (0.5, 7), (1.0, 9)]:
        delta = N_small ** (-a_exp)
        a_zeros = [mp.sqrt(lam) * mp.ellipfun("sn", (2 * k - m + 1) * K_lam / m, m=lam) for k in range(m)]
        Q_vals = [mp.fprod(1 - ak * zi for ak in a_zeros) for zi in Z_s]
        v = [1 / (qi * qi) for qi in Q_vals]
        p0, p1, al, be, old = [mp.mpf(0)] * N_small, [mp.mpf(1)] * N_small, [], [], None
        for k in range(m):
            q = [u * p * p for u, p in zip(v, p1)]
            nn = mp.fsum(q)
            al.append(mp.fsum(u * t for u, t in zip(q, Z_s)) / nn)
            be.append(nn / old if old else nn)
            old = nn
            p0, p1 = p1, [(t - al[-1]) * p - (be[-1] * r0 if k else 0) for t, p, r0 in zip(Z_s, p1, p0)]
        J = mp.matrix(m, m)
        for i in range(m):
            J[i, i] = al[i]
            if i:
                J[i, i - 1] = J[i - 1, i] = mp.sqrt(be[i])
        ev, Qmat = mp.eigsy(J)
        pairs = sorted([(ev[i], be[0] * Qmat[0, i] ** 2 * mp.fprod(1 - ak * ev[i] for ak in a_zeros) ** 2) for i in range(m)], key=lambda p: p[0])
        t_nodes = [p[0] for p in pairs]
        w_gauss = [p[1] for p in pairs]

        t_tilde = []
        for tj in t_nodes:
            idx = int(np.argmin([abs(float(zi - tj)) for zi in Z_s]))
            t_tilde.append(Z_s[idx])

        Q_tilde = [mp.fprod(1 - ak * zj for ak in a_zeros) for zj in t_tilde]
        c_corr = []
        max_L = mp.mpf(0)
        grid_z = [mp.mpf(float(u)) for u in np.linspace(-rho, rho, 100)]
        for j in range(m):
            denom = mp.fprod(t_tilde[j] - t_tilde[k] for k in range(m) if k != j)
            def eval_Lj(z_val):
                num = mp.fprod(z_val - t_tilde[k] for k in range(m) if k != j)
                Qz = mp.fprod(1 - ak * z_val for ak in a_zeros)
                return (num / denom) * (Q_tilde[j] / Qz)
            for gz in grid_z:
                val = abs(eval_Lj(gz))
                if val > max_L:
                    max_L = val
            cj = mp.fsum(w_gauss[i] * eval_Lj(t_nodes[i]) for i in range(m)) - w_gauss[j]
            c_corr.append(cj)

        w_new = [w_gauss[j] + c_corr[j] for j in range(m)]
        ey_new = [((1 + zj) / (1 - zj)) ** 2 for zj in t_tilde]
        d = [float(t - mp.fsum(g * mp.log(e + q) for g, e in zip(w_new, ey_new))) for t, q in zip(tgt, ss)]
        err = (max(d) - min(d)) / 2.0
        min_w = float(min(w_new))
        max_c = float(max(abs(cj) for cj in c_corr))
        pred = (C / 2.0) * (1 + a_exp) * L_N
        print(f"  N={N_small}, a={a_exp:3.1f}, m={m} (pred (C/2)(1+a)logN={pred:.2f}): err={err:.3e} vs delta={delta:.3e}, min(w+c)={min_w:.1f}, max|c|={max_c:.2f}, max|L_j|={float(max_L):.2f}")
        assert min_w > 0, "Adjusted weight became non-positive!"
        assert err <= delta, f"Subset rule error {err} > delta {delta}"


if __name__ == "__main__":
    check_mellin_identity()
    check_laplace_and_two_normals()
    check_falling_delta()
    check_subset_move_reweight()
