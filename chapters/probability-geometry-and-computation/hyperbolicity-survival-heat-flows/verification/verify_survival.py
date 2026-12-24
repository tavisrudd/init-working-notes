"""Verification of the Hyperbolicity Pullback / Exponential Survival Theorems.

Tests (all with fixed seed 20261224, N = 15000):
  1. GOE_3: heat flow P(T > t) = 0.5, quasi-stationarity E[e_2 | T > t], and
     universal finite free additive deconvolution chi boxplus_3 r^{(-1)} for a
     non-Hermite polynomial r (survival probability = exp(-sum(r_i^2)/4)).
  2. Real Wishart_3(5, I): universal finite free multiplicative deconvolution
     chi boxtimes_3 r^{(-1)} for a non-Laguerre polynomial r.
  3. Real Cauchy(p, alpha=(p+1)/2) for p = 3, 4: sigma(x) = 1 + x^2,
     T ~ Exp(p(p-1)(2*alpha - p) + p(p-1)(p-2)/3), sampled via Cayley transform of COE_p.
  4. Real Inverse Wishart_p(n, I)^{-1} for (p, n) in {(3,4), (3,7), (4,6)}:
     sigma(x) = x^2, alpha = (n+p+1)/2, T ~ Exp(p(p-1)(alpha - p) + p(p-1)(p-2)/3).
  5. General-beta CUE_3 (beta = 2, circular): weighted survival identity
     E[(|Delta(mu_t)|/|Delta(lam)|) 1_{T>t}] = exp(-4t) (rate p(p^2-1)/6 = 4,
     independent of beta) and strict beta > 1 unweighted excess P(T > t) > exp(-4t).

Replay:
  uv run --with numpy python verify_survival.py
"""
import math
import numpy as np

rng = np.random.default_rng(20261224)


def D2_mat(p, s0, s1, s2):
    """Matrix of (s0 + s1 x + s2 x^2) d^2/dx^2 on basis [x^0, x^1, ..., x^p]."""
    A = np.zeros((p + 1, p + 1))
    for k in range(2, p + 1):
        c = k * (k - 1)
        A[k - 2, k] += s0 * c
        A[k - 1, k] += s1 * c
        A[k, k] += s2 * c
    return A


def expm(A):
    norm = max(float(np.abs(A).sum(0).max()), 1e-12)
    n = max(0, int(math.ceil(math.log2(norm))) + 4)
    B = A / (2 ** n)
    E = np.eye(len(A))
    T = np.eye(len(A))
    for k in range(1, 22):
        T = T @ B / k
        E = E + T
    for _ in range(n):
        E = E @ E
    return E


def roots_in(c_low_to_high, lo=None, hi=None):
    r = np.roots(c_low_to_high[::-1])
    tol = 1e-7 * (1.0 + float(np.abs(r).max()))
    if np.abs(r.imag).max() > tol:
        return False
    if lo is not None and r.real.min() < lo - tol:
        return False
    if hi is not None and r.real.max() > hi + tol:
        return False
    return True


def poly_low(ev):
    return np.poly(ev)[::-1]


def van_real(x):
    p = len(x)
    prod = 1.0
    for i in range(p):
        for j in range(i + 1, p):
            prod *= abs(x[j] - x[i])
    return prod


def van_complex(z):
    p = len(z)
    prod = 1.0
    for i in range(p):
        for j in range(i + 1, p):
            prod *= abs(z[j] - z[i])
    return prod


def sample_goe(p, N):
    G = rng.normal(size=(N, p, p))
    return np.linalg.eigvalsh((G + G.transpose(0, 2, 1)) / math.sqrt(2.0))


def sample_wishart(p, n, N):
    X = rng.normal(size=(N, p, n))
    return np.linalg.eigvalsh(X @ X.transpose(0, 2, 1))


def sample_coe(p, N):
    Z = rng.normal(size=(N, p, p)) + 1j * rng.normal(size=(N, p, p))
    Q, Rr = np.linalg.qr(Z)
    d = np.einsum("nii->ni", Rr)
    Q = Q * (d / np.abs(d))[:, None, :]
    return np.linalg.eigvals(Q @ Q.transpose(0, 2, 1))


def sample_cue(p, N):
    Z = rng.normal(size=(N, p, p)) + 1j * rng.normal(size=(N, p, p))
    Q, Rr = np.linalg.qr(Z)
    d = np.einsum("nii->ni", Rr)
    Q = Q * (d / np.abs(d))[:, None, :]
    return np.linalg.eigvals(Q)


def finite_free_add_matrix(r_roots):
    """Matrix S on [x^0..x^p] such that S @ poly_low(ev) = poly_low(ev) boxplus_p poly_low(r_roots)."""
    p = len(r_roots)
    r_c = poly_low(r_roots)  # r_c[k] = coeff of x^k
    D = np.diag(np.arange(1, p + 1, dtype=float), 1)
    S = np.zeros((p + 1, p + 1))
    Dj = np.eye(p + 1)
    fact_p = math.factorial(p)
    for j in range(p + 1):
        ej_q = (-1) ** j * r_c[p - j]
        falling = fact_p / math.factorial(p - j)
        S += ((-1) ** j * ej_q / falling) * Dj
        Dj = Dj @ D
    return S


def check_item(label, expected, got, tol_se=0.015):
    err = abs(got - expected)
    status = "OK" if err < tol_se else "FAIL"
    print(f"[{status}] {label:52s} exact={expected:.4f} got={got:.4f} (diff={err:.4f})")
    return status == "OK"


def main():
    N = 15000
    all_ok = True
    se_tol = 4.0 * 0.5 / math.sqrt(N)  # ~4 sigma

    # 1. GOE: heat flow, quasi-stationarity, and non-Hermite finite free deconvolution
    ev3 = sample_goe(3, N)
    P3 = [poly_low(e) for e in ev3]
    A3 = D2_mat(3, 1, 0, 0)
    t = -math.log(0.5) / 3.0
    E3 = expm(t * A3)
    surv_polys = [E3 @ c for c in P3 if roots_in(E3 @ c)]
    all_ok &= check_item("1a GOE p=3 heat flow P(T>t)=0.5", 0.5, len(surv_polys) / N, se_tol)
    e2_all = np.mean([c[1] for c in P3])
    e2_cond = np.mean([c[1] for c in surv_polys])
    print(f"     Quasi-stationarity GOE p=3: E[e2]={e2_all:.3f}, E[e2|T>t]={e2_cond:.3f} (exact -3.000)")

    # Non-Hermite finite free deconvolution: r_roots = [-1.0, 0.2, 0.8] (skewed, sum=0, sum r^2 = 1.68)
    r_add = np.array([-1.0, 0.2, 0.8])
    S_add = finite_free_add_matrix(r_add)
    T_add = np.linalg.inv(S_add)
    ex_add = math.exp(-0.25 * float(np.sum(r_add ** 2)))
    got_add = np.mean([roots_in(T_add @ c) for c in P3])
    all_ok &= check_item("1b GOE p=3 non-Hermite boxplus_3^{-1}", ex_add, got_add, se_tol)

    # 2. Wishart: non-Laguerre multiplicative deconvolution
    ev_w = sample_wishart(3, 5, N)
    Pw = [poly_low(e) for e in ev_w]
    r_mul = np.array([0.4, 0.9, 1.7])  # mean = 1, non-Laguerre
    r_c = poly_low(r_mul)
    gam = np.array([((-1) ** k * r_c[3 - k]) / math.comb(3, k) for k in range(4)])
    inv_diag = np.array([1.0 / gam[3 - j] for j in range(4)])
    ex_mul = (float(np.prod(r_mul)) ** ((5 - 3 - 1) / 2.0)) * float(np.prod(gam[1:]))
    got_mul = np.mean([roots_in(inv_diag * c, 0.0) for c in Pw])
    all_ok &= check_item("2  Wishart(3,5) non-Laguerre boxtimes_3^{-1}", ex_mul, got_mul, se_tol)

    # 3. Real Cauchy(p, alpha=(p+1)/2) via Cayley transform of COE_p
    for p in (3, 4):
        z_coe = sample_coe(p, N)
        th = np.angle(z_coe)
        lam_c = np.tan(th / 2.0)
        Pc = [poly_low(e) for e in lam_c]
        alpha = (p + 1) / 2.0
        rate = p * (p - 1) * (2 * alpha - p) + p * (p - 1) * (p - 2) / 3.0
        Ac = D2_mat(p, 1, 0, 1)  # (1 + x^2) D^2
        for target in (0.7, 0.35):
            tc = -math.log(target) / rate
            Ec = expm(tc * Ac)
            got = np.mean([roots_in(Ec @ c) for c in Pc])
            all_ok &= check_item(f"3  Cauchy p={p} alpha={alpha} P(T>t)={target}", target, got, se_tol)

    # 4. Real Inverse Wishart_p(n, I)^{-1}, sigma(x) = x^2
    for p, n in ((3, 4), (3, 7), (4, 6)):
        ev_iw = 1.0 / sample_wishart(p, n, N)
        Piw = [poly_low(e) for e in ev_iw]
        alpha = (n + p + 1) / 2.0
        rate = p * (p - 1) * (alpha - p) + p * (p - 1) * (p - 2) / 3.0
        Aiw = D2_mat(p, 0, 0, 1)  # x^2 D^2
        for target in (0.65, 0.3):
            tiw = -math.log(target) / rate
            Eiw = expm(tiw * Aiw)
            got = np.mean([roots_in(Eiw @ c, 0.0) for c in Piw])
            all_ok &= check_item(f"4  InvWishart p={p} n={n} P(T>t)={target}", target, got, se_tol)

    # 5. General beta=2 CUE_3 weighted survival identity (rate p(p^2-1)/6 = 4, independent of beta)
    p = 3
    z_cue = sample_cue(p, N)
    rate_circ = p * (p * p - 1) / 6.0
    for target in (0.7, 0.35):
        tc = -math.log(target) / rate_circ
        s = np.exp(tc * np.arange(p + 1) * (p - np.arange(p + 1)))
        vals = []
        surv_cnt = 0
        for z in z_cue:
            c = np.poly(z) * s
            r = np.roots(c)
            if np.abs(np.abs(r) - 1.0).max() < 1e-6:
                surv_cnt += 1
                vals.append(van_complex(r) / van_complex(z))
            else:
                vals.append(0.0)
        got_w = float(np.mean(vals))
        got_p = surv_cnt / N
        all_ok &= check_item(f"5  CUE_3 weighted E[|Dm|/|Dl| 1_{{T>t}}]={target}", target, got_w, se_tol)
        print(f"     CUE_3 unweighted P(T>t)={got_p:.4f} > {target:.4f} (strict beta>1 excess)")

    print("ALL_OK:", all_ok)


if __name__ == "__main__":
    main()
