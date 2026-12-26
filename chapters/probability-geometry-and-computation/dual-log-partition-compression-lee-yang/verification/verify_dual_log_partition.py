#!/usr/bin/env python3
"""Deterministic verification suite for dual log-partition compression.

Pure Python standard library only (single-threaded, no randomness, no timestamps).
Checks exact algebraic identities, 60-digit Decimal constants, edge cases,
constructive two-family winner-chain tilted Gauss runs, uniform-measure
Gauss-Legendre versus dyadic Gauss rules, multidimensional constants,
one-dimensional Ising Lee-Yang zeros, Zolotarev rational approximation,
the Cauchy-cut decomposition, dynamic-programming coreset collapse, and the
Curie-Weiss Yang-Lee edge expansion.

Usage:
  python3 -B verify_dual_log_partition.py           # print report
  python3 -B verify_dual_log_partition.py --check   # compare with .txt output
"""

from __future__ import annotations

import argparse
import cmath
from decimal import Decimal, getcontext
import math
from pathlib import Path
import sys

getcontext().prec = 60

OUT_PATH = Path(__file__).resolve().with_name("verify_dual_log_partition.txt")

# Fixed tangent point for the explicit one-dimensional upper bound.
ALPHA_OPT = Decimal("2.720")
C0_HALF = 11.0
ETA_DENOM = 14.0


def dec_pi() -> Decimal:
    a = Decimal(1)
    b = Decimal(1) / Decimal(2).sqrt()
    t = Decimal("0.25")
    p = Decimal(1)
    for _ in range(10):
        an = (a + b) / Decimal(2)
        bn = (a * b).sqrt()
        t -= p * (a - an) * (a - an)
        a, b, p = an, bn, p * Decimal(2)
    return (a + b) * (a + b) / (Decimal(4) * t)


def dec_asinh(x: Decimal) -> Decimal:
    return (x + (x * x + Decimal(1)).sqrt()).ln()


def dec_psi(a: Decimal) -> Decimal:
    return a * dec_asinh(a) - (a * a + Decimal(1)).sqrt()


def dec_atan(x: Decimal) -> Decimal:
    if x < 0:
        return -dec_atan(-x)
    if x > Decimal(1):
        return dec_pi() / Decimal(2) - dec_atan(Decimal(1) / x)
    k = 0
    y = x
    while y > Decimal("0.05"):
        y = y / (Decimal(1) + (Decimal(1) + y * y).sqrt())
        k += 1
    s = Decimal(0)
    term = y
    y2 = -y * y
    for n in range(60):
        s += term / Decimal(2 * n + 1)
        term *= y2
        if abs(term) < Decimal("1e-58"):
            break
    return s * (Decimal(2) ** k)


def lse(vals: list[float]) -> float:
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def lse_dec(vals: list[Decimal]) -> Decimal:
    m = max(vals)
    return m + sum((v - m).exp() for v in vals).ln()


def agm_K(k: float) -> float:
    if not (0.0 <= k < 1.0):
        raise ValueError(f"k out of range: {k}")
    a, b = 1.0, math.sqrt(max(0.0, 1.0 - k * k))
    for _ in range(100):
        an, bn = 0.5 * (a + b), math.sqrt(a * b)
        if abs(an - bn) <= 1e-15 * an:
            return math.pi / (2.0 * an)
        a, b = an, bn
    return math.pi / (2.0 * a)


def strip_capacity(wb: float) -> float:
    rp = 1.0 / math.cosh(0.5 * wb)
    if wb > 35.0:
        return 2.0 * math.log(4.0 / rp) / (math.pi * agm_K(rp))
    return 2.0 * agm_K(math.tanh(0.5 * wb)) / (math.pi * agm_K(rp))


def ising_slit_capacity(H: float, sin_r: float) -> float:
    sh = math.sinh(H)
    denom = math.hypot(sh, sin_r)
    k0 = sh / denom
    kp = sin_r / denom
    if kp < 1e-7:
        return 2.0 * math.log(4.0 / kp) / (math.pi * agm_K(kp))
    return 2.0 * agm_K(k0) / (math.pi * agm_K(kp))


def jacobi_ellip(u: float, m: float) -> tuple[float, float, float]:
    """Jacobi elliptic functions sn, cn, dn for parameter m = k^2 in [0, 1)."""
    a = [1.0]
    c = [math.sqrt(m)]
    b = [math.sqrt(1.0 - m)]
    while abs(c[-1]) > 1e-15:
        an, bn = 0.5 * (a[-1] + b[-1]), math.sqrt(a[-1] * b[-1])
        c.append(0.5 * (a[-1] - b[-1]))
        a.append(an)
        b.append(bn)
    n_steps = len(a) - 1
    phi = (2.0 ** n_steps) * a[-1] * u
    for n in range(n_steps, 0, -1):
        phi = 0.5 * (phi + math.asin(max(-1.0, min(1.0, (c[n] / a[n]) * math.sin(phi)))))
    sn = math.sin(phi)
    cn = math.cos(phi)
    dn = math.sqrt(max(0.0, 1.0 - m * sn * sn))
    return sn, cn, dn


def log_besseli_dec(n: int, x: Decimal) -> Decimal:
    if x == 0:
        return Decimal(0) if n == 0 else Decimal("-1e100")
    half = x / Decimal(2)
    k_peak = max(0, int((half * half + Decimal(n * n) / 4).sqrt() - Decimal(n) / 2))
    lt = Decimal(2 * k_peak + n) * half.ln()
    lt -= sum(Decimal(j).ln() for j in range(1, k_peak + 1))
    lt -= sum(Decimal(j).ln() for j in range(1, k_peak + n + 1))
    s = Decimal(1)
    cur = Decimal(1)
    for k in range(k_peak, k_peak + 2000):
        cur *= (half * half) / Decimal((k + 1) * (k + n + 1))
        s += cur
        if cur < Decimal("1e-35") * s:
            break
    cur = Decimal(1)
    for k in range(k_peak - 1, -1, -1):
        cur *= Decimal((k + 1) * (k + n + 1)) / (half * half)
        s += cur
        if cur < Decimal("1e-35") * s:
            break
    return lt + s.ln()


def besseli(n: int, x: float) -> float:
    if x == 0.0:
        return 1.0 if n == 0 else 0.0
    half = 0.5 * x
    log_half = math.log(half)
    total = 0.0
    for k in range(2000):
        lt = (2 * k + n) * log_half - math.lgamma(k + 1) - math.lgamma(k + n + 1)
        if lt < -700:
            if k > x:
                break
            continue
        t = math.exp(lt)
        total += t
        if k > x and t <= 1e-16 * total:
            break
    return total


def leggauss(n: int) -> tuple[list[float], list[float]]:
    xs: list[float] = []
    ws: list[float] = []
    for i in range(1, (n + 1) // 2 + 1):
        z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(80):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3, p2 = p2, p1
                p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        xs.append(-z)
        ws.append(w)
        if i != n + 1 - i:
            xs.append(z)
            ws.append(w)
    pairs = sorted(zip(xs, ws))
    return [p[0] for p in pairs], [p[1] for p in pairs]


def stieltjes_gauss(xs: list[float], ws: list[float], m: int) -> tuple[list[float], list[float]]:
    n = len(xs)
    if n == 0:
        return [], []
    total_w = sum(ws)
    if total_w <= 0.0:
        return [], []
    if n <= m:
        return list(xs), list(ws)
    w_norm = [w / total_w for w in ws]
    xmin, xmax = min(xs), max(xs)
    if xmax - xmin <= 1e-15:
        return [0.5 * (xmin + xmax)], [total_w]
    mid_x = 0.5 * (xmin + xmax)
    half_x = 0.5 * (xmax - xmin)
    us = [(x - mid_x) / half_x for x in xs]

    alphas: list[float] = []
    betas: list[float] = []
    q_prev = [0.0] * n
    q = [1.0] * n
    basis: list[list[float]] = []
    for j in range(m):
        uq = [u * qi for u, qi in zip(us, q)]
        a = sum(w * qi * uqi for w, qi, uqi in zip(w_norm, q, uq))
        alphas.append(a)
        b_prev = betas[-1] if betas else 0.0
        r = [uqi - a * qi - b_prev * qp for uqi, qi, qp in zip(uq, q, q_prev)]
        basis.append(q)
        for _ in range(2):
            for qk in basis:
                c = sum(w * ri * qki for w, ri, qki in zip(w_norm, r, qk))
                r = [ri - c * qki for ri, qki in zip(r, qk)]
        b = math.sqrt(max(0.0, sum(w * ri * ri for w, ri in zip(w_norm, r))))
        if j < m - 1:
            if b <= 1e-14:
                break
            betas.append(b)
            q_prev = q
            q = [ri / b for ri in r]

    k = len(alphas)
    if k == 1:
        return [mid_x + half_x * alphas[0]], [total_w]
    d = alphas[:]
    e = betas[:] + [0.0]
    z = [[1.0 if i == j else 0.0 for j in range(k)] for i in range(k)]
    for l in range(k):
        it = 0
        while True:
            mm = l
            while mm < k - 1:
                dd = abs(d[mm]) + abs(d[mm + 1])
                if abs(e[mm]) <= 1e-15 * dd:
                    break
                mm += 1
            if mm == l:
                break
            it += 1
            if it > 200:
                raise RuntimeError("tql2 did not converge")
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r_val = math.hypot(g, 1.0)
            g = d[mm] - d[l] + e[l] / (g + math.copysign(r_val, g))
            s = c = 1.0
            p = 0.0
            restarted = False
            for i in range(mm - 1, l - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r_val = math.hypot(f, g)
                e[i + 1] = r_val
                if r_val == 0.0:
                    d[i + 1] -= p
                    e[mm] = 0.0
                    restarted = True
                    break
                s = f / r_val
                c = g / r_val
                g = d[i + 1] - p
                r_val = (d[i] - g) * s + 2.0 * c * b
                p = s * r_val
                d[i + 1] = g + p
                g = c * r_val - b
                for kk in range(k):
                    f = z[kk][i + 1]
                    z[kk][i + 1] = s * z[kk][i] + c * f
                    z[kk][i] = c * z[kk][i] - s * f
            if restarted:
                continue
            d[l] -= p
            e[l] = g
            e[mm] = 0.0
    pairs = sorted((mid_x + half_x * d[j], total_w * z[0][j] * z[0][j]) for j in range(k))
    nodes = [min(xmax, max(xmin, p[0])) for p in pairs]
    weights = [p[1] for p in pairs]
    return nodes, weights


def solve_constants() -> dict[str, Decimal]:
    lo, hi = Decimal(2), Decimal(3)
    for _ in range(200):
        mid = (lo + hi) / Decimal(2)
        if dec_psi(mid) < Decimal(1):
            lo = mid
        else:
            hi = mid
    a_star = (lo + hi) / Decimal(2)
    b_star = Decimal(1) / dec_asinh(a_star)
    c_star = (a_star * (a_star + Decimal(2) * b_star)).sqrt()

    as_opt = dec_asinh(ALPHA_OPT)
    a_opt = (Decimal(1) + (Decimal(1) + ALPHA_OPT * ALPHA_OPT).sqrt()) / as_opt
    b_opt = Decimal(1) / as_opt
    c_opt = (a_opt * (a_opt + Decimal(2) * b_opt)).sqrt()
    c_lo = Decimal(2).sqrt() / dec_pi()
    return {
        "alpha_star": a_star,
        "beta_star": b_star,
        "c_star": c_star,
        "alpha_opt": ALPHA_OPT,
        "a_opt": a_opt,
        "b_opt": b_opt,
        "c_opt": c_opt,
        "c_lo": c_lo,
    }


def section_1_equivalence() -> list[str]:
    out = ["[1] Exact equivalence, shift sign, normalization, and primal strip capacity"]
    max_gap = Decimal(0)
    for d in [1, 2, 3, 5]:
        B = Decimal(17 + 3 * d) / Decimal(10)
        R = Decimal(29 + 4 * d) / Decimal(10)
        alpha = R / B
        sa = alpha.sqrt()
        Ts = []
        ws = []
        for i in range(1, 7):
            vec = [Decimal(str(round(math.sin(1.3 * i + 0.7 * j), 6))) for j in range(d)]
            nrm = sum(v * v for v in vec).sqrt()
            rad = R * Decimal(2 + (i % 5)) / Decimal(8)
            Ts.append([v * rad / nrm for v in vec])
            ws.append(Decimal(3 + 5 * i) / Decimal(10))
        Ts2 = Ts[:3]
        ws2 = [w * (Decimal("1.07") if i % 2 == 0 else Decimal("0.91")) for i, w in enumerate(ws[:3])]
        hw = [w * (sum(t * t for t in T) / (Decimal(2) * alpha)).exp() for w, T in zip(ws, Ts)]
        hw2 = [w * (sum(t * t for t in T) / (Decimal(2) * alpha)).exp() for w, T in zip(ws2, Ts2)]
        m1 = [[t / sa for t in T] for T in Ts]
        m2 = [[t / sa for t in T] for T in Ts2]
        for k in range(1, 5):
            vec = [Decimal(str(round(math.cos(0.9 * k + 1.1 * j), 6))) for j in range(d)]
            nrm = sum(v * v for v in vec).sqrt()
            rad = B * Decimal(k) / Decimal(4)
            theta = [v * rad / nrm for v in vec]
            x = [sa * th for th in theta]
            lz1 = lse_dec([w.ln() + sum(th * t for th, t in zip(theta, T)) for w, T in zip(ws, Ts)])
            lz2 = lse_dec([w.ln() + sum(th * t for th, t in zip(theta, T)) for w, T in zip(ws2, Ts2)])
            lf1 = lse_dec([w.ln() - sum((xj - mj) ** 2 for xj, mj in zip(x, mu)) / Decimal(2) for w, mu in zip(hw, m1)])
            lf2 = lse_dec([w.ln() - sum((xj - mj) ** 2 for xj, mj in zip(x, mu)) / Decimal(2) for w, mu in zip(hw2, m2)])
            max_gap = max(max_gap, abs((lz1 - lz2) - (lf1 - lf2)))
    assert max_gap < Decimal("1e-55")

    # Shift sign check: log Z - log Z_tilde - c == log Z - log(e^{+c} Z_tilde)
    c = Decimal("1.234")
    theta0 = Decimal("0.7")
    lz_a = lse_dec([Decimal("0.4").ln() + theta0 * Decimal("-1.5"), Decimal("0.6").ln() + theta0 * Decimal("2.1")])
    w_b = [Decimal("0.5"), Decimal("0.5")]
    t_b = [Decimal("-0.8"), Decimal("1.4")]
    lz_b = lse_dec([w.ln() + theta0 * t for w, t in zip(w_b, t_b)])
    lz_b_pos = lse_dec([(w * c.exp()).ln() + theta0 * t for w, t in zip(w_b, t_b)])
    lz_b_neg = lse_dec([(w * (-c).exp()).ln() + theta0 * t for w, t in zip(w_b, t_b)])
    err_pos = abs((lz_a - lz_b - c) - (lz_a - lz_b_pos))
    err_neg = abs((lz_a - lz_b - c) - (lz_a - lz_b_neg))
    assert err_pos < Decimal("1e-55") and err_neg > Decimal("2")

    # Normalization witness: B=1, R=2 (alpha=2), nu=(delta_{-2}+delta_2)/2, tilde_nu=delta_0
    hat_mass_ratio = Decimal(1).exp()
    out.append(f"  60-digit dims=[1,2,3,5] max |d(log Z)-d(log f)| = {max_gap:.2e}")
    out.append(f"  shift sign: err(e^+c)={err_pos:.2e}, err(e^-c)={err_neg:.3f}")
    out.append(f"  normalization witness: Z(0)=Z~(0)=1, hat_nu(R)/hat_nu~(R)={hat_mass_ratio:.12f}=e")
    for A in [10, 40, 160, 640]:
        c_pr = strip_capacity(2.0 * A)
        c_as = (2.0 / math.pi ** 2) * (2.0 * A + math.log(4.0))
        out.append(f"  A={A:3d}: C_primal(2A)={c_pr:.8f}, asym={c_as:.8f}, 0.5*C_primal*ln(1e4)/sqrt(A*ln(1e4))={0.5*c_pr*math.log(1e4)/math.sqrt(A*math.log(1e4)):.4f}")
    return out


def section_2_constants() -> list[str]:
    out = ["[2] Explicit one-dimensional constants, slack thresholds, and family comparisons"]
    cs = solve_constants()
    res_star = dec_psi(cs["alpha_star"]) - Decimal(1)
    assert abs(res_star) < Decimal("1e-55")
    denom_star = Decimal(1) - (-Decimal(1) / cs["beta_star"]).exp()
    denom_opt = Decimal(1) - (-Decimal(1) / cs["b_opt"]).exp()
    out.append(f"  c_lower = sqrt(2)/pi = {cs['c_lo']:.10f}")
    out.append(f"  alpha_* = {cs['alpha_star']:.10f} (psi-1={res_star:.2e}), beta_* = {cs['beta_star']:.10f}, C_* = {cs['c_star']:.10f}")
    out.append(f"  alpha_opt = {cs['alpha_opt']:.3f}, a_opt = {cs['a_opt']:.10f}, b_opt = {cs['b_opt']:.10f}, C_upper = {cs['c_opt']:.10f}")
    out.append(f"  2*C_upper = {2 * cs['c_opt']:.10f}, ratio C_upper/c_lower = {cs['c_opt'] / cs['c_lo']:.6f}")
    out.append(f"  alpha_* slack: 1-e^(-1/beta_*)={denom_star:.8f}, C0(eps/2)={Decimal(8)/denom_star:.6f}, C0(eps/4)={Decimal(16)/denom_star:.6f}, C0(eps/8)={Decimal(32)/denom_star:.6f}")
    out.append(f"  alpha_opt slack: 1-e^(-1/b_opt)={denom_opt:.8f}, C0(eps/2)={Decimal(8)/denom_opt:.6f}, C0(eps/4)={Decimal(16)/denom_opt:.6f}, C0(eps/8)={Decimal(32)/denom_opt:.6f}")
    assert Decimal(8) / denom_opt < Decimal(C0_HALF) and Decimal(8) / denom_star < Decimal(C0_HALF)

    # Confirm 2-family tail sum with eps/2 and eta = delta'/14
    eta = 1.0 / ETA_DENOM
    tail_sum = 1.5 * (eta / (1.0 - eta) + eta / ((1.0 - eta) * (1.0 - eta * eta)))
    assert tail_sum < 0.25
    out.append(f"  tail sum at eta=1/14 (winner/loser factor 3/2): {tail_sum:.6f} (< 0.25 PASS)")

    # Equal-width s-family nonlinear comparison & Taylor@(-1) crossover
    def psi_inv(y: float) -> float:
        lo, hi = 1.0, max(4.0, y + 3.0)
        while hi * math.asinh(hi) - math.hypot(1.0, hi) < y:
            hi *= 2.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if mid * math.asinh(mid) - math.hypot(1.0, mid) < y:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    for s in [2, 3, 4]:
        best = (1e9, 0.0)
        for il in range(30, 400):
            lam = il / 100.0
            bs = 0.25 * s * lam * lam + 0.5 / (s - 1)
            rs = bs * psi_inv(1.0 + 1.0 / bs)
            val = rs / lam
            if val < best[0]:
                best = (val, lam)
        out.append(f"  nonlinear {s}-family (equal width): C={best[0]:.6f} at lambda={best[1]:.2f}")

    al_t, bl_t = 2.0 / math.log(2.0), 1.0 / math.log(2.0)
    out.append(f"  Taylor@(-1) tangent alpha=4: C={math.sqrt(al_t * (al_t + 2.0 * bl_t)):.6f}")
    L_t = math.log(1e6)
    for b0 in [20, 100, 1000]:
        r_ch = b0 * psi_inv(1.0 + L_t / b0)
        lo, hi = 1.0, 5.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if 2.0 * b0 * (mid * math.log(mid) - mid + 1.0) < L_t:
                lo = mid
            else:
                hi = mid
        r_po = 2.0 * b0 * 0.5 * (lo + hi)
        out.append(f"  crossover B0={b0:4d}, L=ln(1e6): Cheb_r={r_ch:.2f}, Taylor(-1)_r={r_po:.2f}")
    return out


def section_3_comb_and_rolle() -> list[str]:
    out = ["[3] Poisson-comb lower bound, half-integer count, Rolle degree, and cosine witness"]
    for delta, eta in [(1e-2, 0.1), (1e-4, 0.05), (1e-6, 0.05)]:
        assert delta <= min(0.04, eta / 2.0)
        d_sp = math.pi * math.sqrt(2.0 / math.log(2.0 / ((1.0 + eta) * delta)))
        assert d_sp < math.sqrt(2.0 * math.pi)
        assert math.exp(-delta) * (1.0 + (1.0 + 0.5 * eta) * delta) > 1.0
        M = 40.0
        L = math.sqrt(2.0 * math.log(8.0 / (eta * delta)))
        k_max = int(math.floor(M / d_sp))
        mus = [k * d_sp for k in range(-k_max, k_max + 1)]
        n0 = int(math.floor(2.0 * (M - L) / d_sp))
        min_peak = 1e9
        max_valley = -1e9
        for n in range(-n0, n0 + 1):
            x = 0.5 * n * d_sp
            val = sum(math.exp(-0.5 * (x - mu) ** 2) for mu in mus) / math.sqrt(2.0 * math.pi)
            lv = math.log(d_sp * val)
            if n % 2 == 0:
                min_peak = min(min_peak, lv)
            else:
                max_valley = max(max_valley, lv)
        n_samples = 2 * n0 + 1
        assert n_samples > 4.0 * (M - L) / d_sp - 1.0
        assert min_peak > delta and max_valley < -delta
        m_min = n0
        out.append(
            f"  delta={delta:.0e} eta={eta:.2f}: d={d_sp:.4f}, atoms={len(mus)}, "
            f"samples={n_samples}, min_peak={min_peak:.3e}, max_valley={max_valley:.3e}, "
            f"m_min/sqrt(A*ln(1/d))={m_min / (M * math.sqrt(math.log(1.0 / delta))):.4f}"
        )

    # Full half-integer count check at X = 1.49 and fixed-delta eta threshold
    X = 1.49
    assert 2 * math.floor(2.0 * X) + 1 == 5 and 5 > 4.0 * X - 1.0
    d_fix = 0.01
    eta_min = 2.0 * ((math.exp(d_fix) - 1.0) / d_fix - 1.0)
    out.append(f"  half-integer check at X=1.49: 2*floor(2X)+1=5 > 4X-1={4*X-1:.2f}; fixed delta=0.01 needs eta>{eta_min:.6f}")

    # Monic degree-m recurrence for P_m
    mus_test = [-1.7, -0.3, 0.5, 1.2, 2.8]
    poly = [1.0]
    for mu in mus_test:
        deriv = [i * poly[i] for i in range(1, len(poly))] + [0.0, 0.0]
        shifted = [0.0] + poly
        scaled = [-mu * c for c in poly] + [0.0]
        poly = [deriv[i] + shifted[i] + scaled[i] for i in range(len(poly) + 1)]
    assert len(poly) - 1 == len(mus_test) and abs(poly[-1] - 1.0) < 1e-14
    out.append(f"  Rolle P_m recurrence: m={len(mus_test)}, deg={len(poly)-1}, lead={poly[-1]:.1f}")

    # Cosine witness: int (1 + cos(omega*mu)) * phi(mu - x) dmu = 1 + exp(-omega^2/2)*cos(omega*x)
    delta_w = 1e-4
    omega = math.sqrt(2.0 * math.log(1.0 / delta_w))
    du = 0.02
    max_cos_err = 0.0
    for x in [0.0, 0.37, 1.13]:
        num = 0.0
        for j in range(-600, 601):
            mu = x + j * du
            num += (1.0 + math.cos(omega * mu)) * math.exp(-0.5 * (mu - x) ** 2) * du / math.sqrt(2.0 * math.pi)
        exact = 1.0 + delta_w * math.cos(omega * x)
        max_cos_err = max(max_cos_err, abs(num - exact))
    assert max_cos_err < 1e-12
    out.append(f"  cosine witness (delta=1e-4, omega={omega:.4f}): max quadrature diff={max_cos_err:.2e}")
    return out


def two_family_compress(mus: list[float], log_ws: list[float], M: float, delta: float) -> tuple[list[float], list[float], float]:
    cs = solve_constants()
    a_opt = float(cs["a_opt"])
    b_opt = float(cs["b_opt"])
    dp = 1.0 - math.exp(-delta)
    h = math.sqrt(((a_opt + 2.0 * b_opt) / a_opt) * math.log(1.0 / dp))
    Delta = math.log(ETA_DENOM / dp) / h

    K = max(1, math.ceil(2.0 * M / h))
    h_actual = 2.0 * M / K
    buckets: list[list[int]] = [[] for _ in range(K)]
    for i, mu in enumerate(mus):
        idx = int((mu + M) / h_actual)
        if idx >= K:
            idx = K - 1
        elif idx < 0:
            idx = 0
        buckets[idx].append(i)

    def eval_f_bucket(bucket_idx: list[int], x: float) -> float:
        return lse([log_ws[i] + x * mus[i] - 0.5 * mus[i] ** 2 for i in bucket_idx])

    xs_grid = [-M + 2.0 * M * t / 200.0 for t in range(201)]
    out_mus: list[float] = []
    out_lws: list[float] = []

    for parity in (0, 1):
        active = [k for k in range(parity, K, 2) if buckets[k]]
        if not active:
            continue
        vals = [[eval_f_bucket(buckets[k], x) for x in xs_grid] for k in active]
        win_idx = [max(range(len(active)), key=lambda pos: vals[pos][t]) for t in range(len(xs_grid))]
        winners_pos = sorted(set(win_idx))
        y_bounds = [-M]
        for a_i in range(len(winners_pos) - 1):
            pL = winners_pos[a_i]
            pR = winners_pos[a_i + 1]
            t_cross = next(t for t in range(len(xs_grid) - 1) if win_idx[t] <= pL and win_idx[t + 1] >= pR)
            lo_x, hi_x = xs_grid[t_cross], xs_grid[t_cross + 1]
            for _ in range(40):
                mid_x = 0.5 * (lo_x + hi_x)
                if eval_f_bucket(buckets[active[pR]], mid_x) >= eval_f_bucket(buckets[active[pL]], mid_x):
                    hi_x = mid_x
                else:
                    lo_x = mid_x
            y_bounds.append(0.5 * (lo_x + hi_x))
        y_bounds.append(M)
        J_star: dict[int, tuple[float, float]] = {}
        for i_w, p in enumerate(winners_pos):
            J_star[p] = (y_bounds[i_w], y_bounds[i_w + 1])
        for p in range(len(active)):
            if p not in J_star:
                i_w = sum(1 for wp in winners_pos if wp < p)
                J_star[p] = (y_bounds[i_w], y_bounds[i_w])

        for p, k in enumerate(active):
            a_j, b_j = J_star[p]
            xk_lo = max(-M, a_j - Delta)
            xk_hi = min(M, b_j + Delta)
            Lk = max(0.0, xk_hi - xk_lo)
            x0 = 0.5 * (xk_lo + xk_hi)
            Bk = 0.25 * Lk * h_actual
            qk = max(1, math.ceil(0.5 * a_opt * Bk + 0.5 * b_opt * math.log(C0_HALF / dp)))
            b_ids = buckets[k]
            l_sigma = [log_ws[i] + x0 * mus[i] - 0.5 * mus[i] ** 2 for i in b_ids]
            ml = max(l_sigma)
            w_sigma = [math.exp(v - ml) for v in l_sigma]
            b_mus = [mus[i] for i in b_ids]
            if len(b_mus) <= qk:
                for i in b_ids:
                    out_mus.append(mus[i])
                    out_lws.append(log_ws[i])
            else:
                q_mus, q_ws = stieltjes_gauss(b_mus, w_sigma, qk)
                for qm, qw in zip(q_mus, q_ws):
                    if qw > 0.0:
                        out_mus.append(qm)
                        out_lws.append(math.log(qw) + ml - x0 * qm + 0.5 * qm * qm)

    max_err = 0.0
    for t in range(401):
        x = -M + 2.0 * M * t / 400.0
        lt = lse([lw - 0.5 * (x - mu) ** 2 for mu, lw in zip(mus, log_ws)])
        la = lse([lw - 0.5 * (x - mu) ** 2 for mu, lw in zip(out_mus, out_lws)])
        max_err = max(max_err, abs(lt - la))
    return out_mus, out_lws, max_err


def section_4_two_family() -> list[str]:
    out = ["[4] Two-family winner-chain tilted Gauss (alpha_opt=2.720, C0=11, eta=delta'/14)"]
    cs = solve_constants()
    a_opt = float(cs["a_opt"])
    b_opt = float(cs["b_opt"])
    M_pts = 400
    for A, delta in [(40.0, 1e-4), (160.0, 1e-4), (640.0, 1e-10)]:
        M = math.sqrt(A)
        dp = 1.0 - math.exp(-delta)
        h_th = math.sqrt(((a_opt + 2.0 * b_opt) / a_opt) * math.log(1.0 / dp))
        bound_th = (
            0.5 * a_opt * h_th * M
            + (2.0 * M / h_th + 2.0) * (0.25 * a_opt * math.log(ETA_DENOM / dp) + 0.5 * b_opt * math.log(C0_HALF / dp) + 1.0)
        )
        us = [-1.0 + 2.0 * (i + 0.5) / M_pts for i in range(M_pts)]
        mus = [M * u for u in us]
        cases: list[tuple[str, list[float], list[float]]] = [
            ("unif", mus, [0.5 * mu * mu for mu in mus]),
            ("tilt(-0.5A)", mus, [0.5 * mu * mu - 0.5 * A * u for mu, u in zip(mus, us)]),
            ("flat_hat_nu", mus, [0.0 for _ in mus]),
            ("empty_stack", mus, [0.0 if 20 <= i < M_pts - 20 else 0.7 for i in range(M_pts)]),
        ]
        if A <= 200.0:
            cases.insert(1, ("tilt(-A)", mus, [0.5 * mu * mu - A * u for mu, u in zip(mus, us)]))
            # Sparse comb stored directly without sentinel-weight truncation.
            comb_m = [mus[i] for i in range(0, M_pts, 6)]
            comb_l = [0.0 for _ in comb_m]
            cases.append(("sparse_comb", comb_m, comb_l))
        for name, cm, cl in cases:
            om, ol, err = two_family_compress(cm, cl, M, delta)
            ratio = len(om) / math.sqrt(A * math.log(1.0 / delta))
            assert err <= delta, f"failed {name} A={A}: {err} > {delta}"
            assert len(om) <= bound_th, f"count {len(om)} > {bound_th}"
            out.append(
                f"  A={A:5.1f} d={delta:.0e} {name:11s}: in={len(cm):3d} m={len(om):3d} (<= {bound_th:.1f}), "
                f"m/sqrt(A*ln(1/d))={ratio:.4f}, max_err={err:.2e}"
            )
    return out


def section_5_uniform_and_small_a() -> list[str]:
    out = ["[5] Uniform measure (Gauss-Legendre vs dyadic Gauss) and small-A check"]
    delta = 1e-12
    for A in [80, 160, 320, 640]:
        for m in range(2, 160):
            us, ws = leggauss(m)
            mx = 0.0
            for j in range(1, 201):
                s = A * j / 200.0
                lt = s + math.log((1.0 - math.exp(-2.0 * s)) / (2.0 * s))
                la = lse([math.log(0.5 * w) + s * u for u, w in zip(us, ws)])
                mx = max(mx, abs(lt - la))
            if mx <= delta:
                pred = math.sqrt(0.5 * A * (math.log(1.0 / delta) + 0.5 * math.log(2.0 * A / math.pi)))
                out.append(f"  GL(d=1e-12) A={A:3d}: m={m:2d}, saddle={pred:.2f}, m/sqrt(A*ln(1/d))={m / math.sqrt(A * math.log(1.0 / delta)):.4f}")
                break

    # 60-digit exact GL error vs 2*I_{2m}(A)/(sinh(A)/A) at A=640, m=99
    A_gl, m_gl = 640, 99
    us, ws = leggauss(m_gl)
    lt_gl = Decimal(A_gl) + ((Decimal(1) - Decimal(-2 * A_gl).exp()) / Decimal(2 * A_gl)).ln()
    la_gl = lse_dec([(Decimal(w) / Decimal(2)).ln() + Decimal(A_gl) * Decimal(str(u)) for u, w in zip(us, ws)])
    exact_rel = abs((la_gl - lt_gl).exp() - Decimal(1))
    ratio_2i = (Decimal(2).ln() + log_besseli_dec(2 * m_gl, Decimal(A_gl)) - lt_gl).exp()
    asym_2x = 2.0 * math.sqrt(2.0 * A_gl / math.pi) * math.exp(-2.0 * m_gl * m_gl / A_gl)
    out.append(
        f"  GL exact (A=640,m=99): rel_err={float(exact_rel):.6e}, "
        f"2I_2m/(sinh A/A)={float(ratio_2i):.6e}, 2*sqrt(2A/pi)*e^(-2m^2/A)={asym_2x:.6e}, ratio={float(exact_rel / ratio_2i):.6f}"
    )

    # Symmetric dyadic Gauss with constant q=5 from A=10^2 to 10^8, including s=0 and s<0
    gu, gw = leggauss(5)
    for A_d in [100, 10000, 1000000, 100000000]:
        layers = math.ceil(math.log2(2.0 * A_d))
        edges = [0.0] + [2.0 ** (-k) for k in range(layers, -1, -1)]
        nodes: list[float] = []
        weights: list[float] = []
        for a, b in zip(edges[:-1], edges[1:]):
            mid, half = 0.5 * (a + b), 0.5 * (b - a)
            for u, w in zip(gu, gw):
                t = mid + half * u
                wt = 0.5 * half * w
                nodes.append(1.0 - t)
                weights.append(wt)
                nodes.append(-1.0 + t)
                weights.append(wt)
        test_s = [0.0, -float(A_d), -1.0, -1e-4]
        for j in range(251):
            test_s.append(1e-4 * (A_d / 1e-4) ** (j / 250.0))
        mx = 0.0
        for s in test_s:
            ab = abs(s)
            if ab == 0.0:
                lt = 0.0
            elif ab < 1e-3:
                lt = math.log(1.0 + ab * ab / 6.0)
            else:
                lt = ab + math.log((1.0 - math.exp(-2.0 * ab)) / (2.0 * ab))
            la = lse([math.log(w) + s * u for u, w in zip(nodes, weights)])
            mx = max(mx, abs(lt - la))
        assert mx < 1e-6
        out.append(f"  dyadic(q=5,s in [-A,A]) A={A_d:9d}: layers={len(edges)-1:2d}, m={len(nodes):3d}, max_err={mx:.3e}")

    # Small A=1 check
    for delta_s in [1e-4, 1e-8, 1e-12]:
        for m in range(1, 15):
            us, ws = leggauss(m)
            mx = 0.0
            for j in range(1, 101):
                s = j / 100.0
                lt = math.log(math.sinh(s) / s)
                la = lse([math.log(0.5 * w) + s * u for u, w in zip(us, ws)])
                mx = max(mx, abs(lt - la))
            if mx <= delta_s:
                L = math.log(1.0 / delta_s)
                out.append(f"  small-A (A=1, d={delta_s:.0e}): m={m}, L/(2 ln L)={L / (2.0 * math.log(L)):.2f}, err={mx:.2e}")
                break

    # Global Lemma 2.1 failure check for A >> log(1/delta)
    A_big, d_s = 1000.0, 1e-4
    dp = 1.0 - math.exp(-d_s)
    L_s = math.log(C0_HALF / dp)
    lo, hi = 1.0, 10000.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if A_big * ((mid / A_big) * math.asinh(mid / A_big) - math.hypot(1.0, mid / A_big)) < A_big + L_s:
            lo = mid
        else:
            hi = mid
    r_half = 0.5 * (lo + hi)
    rhs = math.log(1.0 / d_s) / math.log(math.e + math.log(1.0 / d_s) / A_big)
    out.append(f"  small-A regime boundary (A=1000, d=1e-4): global r/2={r_half:.1f} vs rhs={rhs:.2f} (ratio={r_half / rhs:.1f}x)")
    return out


def section_6_multidim() -> list[str]:
    out = ["[6] Multidimensional lower constants, product exponent, L bound, and degree p"]
    for d in [1, 2, 3, 4, 8]:
        omega_d = (math.pi ** (d / 2.0)) / math.gamma(d / 2.0 + 1.0)
        c_wp = omega_d ** 2 / ((2.0 * math.sqrt(2.0) * math.pi) ** d)
        c_mwy = (math.sqrt(2.0) / (d * math.pi)) ** d
        out.append(f"  d={d}: c_wp={c_wp:.6e}, c_mwy={c_mwy:.6e}, ratio={c_wp / c_mwy:.4f}, prod_factor_d^(-d/4)={d ** (-d / 4):.6f}")

    # Verify explicit L formula for d = 1..1000
    eps = 0.05
    delta = 1e-10
    Omega = ((1.0 - 2.0 * eps) / math.sqrt(2.0)) * math.sqrt(math.log(1.0 / delta))
    for d in [1, 10, 55, 100, 1000]:
        p = math.ceil(8.0 * math.log(1.0 / delta)) + 2 * d
        L_fixed = (4.0 * math.e ** 2 * d / eps) * (p / Omega) + 4.0 * math.sqrt(d * (math.log(1.0 / delta) + d))
        L_req = 2.0 * math.sqrt(d) * (2.0 * (1.0 + eps) * Omega + math.sqrt(p) + 2.0 * p * math.sqrt(d) / (eps * Omega))
        assert L_fixed >= L_req
        out.append(f"  L bound d={d:4d}: L={L_fixed:.1f} >= required={L_req:.1f} (PASS)")

    max_excess = max((1 + e) ** 2 * (1 - 2 * e) ** 2 - (1 - e - 2 * e * e) for e in [i / 10000.0 for i in range(1, 1251)])
    assert max_excess < 0.0
    out.append(f"  (1+e)^2(1-2e)^2 - (1-e-2e^2) max on (0,1/8]: {max_excess:.3e}")

    for A_t, del_t in [(1.0, 1e-4), (10.0, 1e-8), (50.0, 1e-12)]:
        p = math.ceil(math.e ** 2 * A_t + math.log(8.0 / del_t))
        err = 2.0 * math.exp((p + 1) * math.log(A_t) - math.lgamma(p + 2) + 2.0 * A_t)
        assert err <= 0.5 * del_t
        out.append(f"  global moments A={A_t:4.1f}, d={del_t:.0e}: p={p:3d}, rel_err={err:.3e} (<= d/2 PASS)")
    return out


def section_7_ising_and_cw() -> list[str]:
    out = ["[7] 1D Ising Lee-Yang zeros, Zolotarev, Cauchy cut, DP collapse, and Curie-Weiss"]

    def matmul2(A, B):
        return [
            [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
        ]

    def tr_pow(beta: float, h: complex, N: int) -> complex:
        T = [[cmath.exp(beta + h), cmath.exp(-beta)], [cmath.exp(-beta), cmath.exp(beta - h)]]
        res = [[1 + 0j, 0j], [0j, 1 + 0j]]
        pwr = T
        while N > 0:
            if N & 1:
                res = matmul2(res, pwr)
            pwr = matmul2(pwr, pwr)
            N >>= 1
        return res[0][0] + res[1][1]

    max_rel = 0.0
    for N in [7, 16]:
        for beta in [0.4, 1.2, 2.2]:
            for k in range(N):
                th = math.acos(math.sqrt(1.0 - math.exp(-4.0 * beta)) * math.cos((2 * k + 1) * math.pi / (2.0 * N)))
                val = abs(tr_pow(beta, 1j * th, N)) / (2.0 * math.sinh(2.0 * beta)) ** (N / 2.0)
                max_rel = max(max_rel, val)
    assert max_rel < 1e-12
    out.append(f"  2x2 transfer-matrix zero residual (N=7,16): {max_rel:.3e}")

    # Correlation length check
    for beta in [1.0, 2.0, 3.0, 4.0]:
        r_ly = math.asin(math.exp(-2.0 * beta))
        inv_2xi = 0.5 * math.log(1.0 / math.tanh(beta))
        out.append(f"  beta={beta:.1f}: r_LY={r_ly:.8e}, 1/(2xi)={inv_2xi:.8e}, ratio={r_ly / inv_2xi:.6f}")

    # Stieltjes-Lee-Yang representation and slit-strip checks
    beta_s = 1.8
    a_s = math.exp(-4.0 * beta_s)
    max_st_err = 0.0
    gu, gw = leggauss(120)
    for h in [0.1, 0.5, 1.2]:
        u = math.sinh(h) ** 2
        lhs = math.log(math.cosh(h) + math.sqrt(u + a_s)) - math.log(1.0 + math.exp(-2.0 * beta_s))
        tot = 0.0
        for x, w in zip(gu, gw):
            phi = 0.25 * math.pi * (x + 1.0)
            s = a_s + (1.0 - a_s) * math.sin(phi) ** 2
            tot += math.log(1.0 + u / s) * 0.25 * math.pi * w
        rhs = tot / math.pi
        max_st_err = max(max_st_err, abs(lhs - rhs))
    assert max_st_err < 1e-12
    out.append(f"  Stieltjes-Lee-Yang max error (beta=1.8): {max_st_err:.3e}")

    # Slit-strip Im bound and cut modulus, plus Im(cosh^2 z) and beta=0.01 check
    max_im = 0.0
    max_cut_err = 0.0
    sr = math.exp(-2.0 * beta_s)
    for u in [-2.0, -0.5, 0.0, 0.8, 2.0]:
        for v in [-1.5, -0.7, 0.0, 0.7, 1.5]:
            z = complex(u, v)
            lam = math.exp(-beta_s) * (cmath.sqrt(cmath.cosh(z) ** 2 + (math.exp(4.0 * beta_s) - 1.0)) + cmath.cosh(z))
            max_im = max(max_im, abs(cmath.log(lam).imag))
    for t in [-1.5, -0.5, 0.0, 0.7, 1.5]:
        if math.cosh(t) <= math.exp(2.0 * beta_s):
            z = complex(t, 0.5 * math.pi)
            lam = math.exp(-beta_s) * (cmath.sqrt(cmath.cosh(z) ** 2 + (math.exp(4.0 * beta_s) - 1.0)) + cmath.cosh(z))
            max_cut_err = max(max_cut_err, abs(abs(lam) - math.sqrt(2.0 * math.sinh(2.0 * beta_s))))
    assert max_im < 0.5 * math.pi and max_cut_err < 1e-12
    z_chk = complex(0.7, 0.4)
    im_diff = abs((cmath.cosh(z_chk) ** 2).imag - 0.5 * math.sinh(2.0 * z_chk.real) * math.sin(2.0 * z_chk.imag))
    assert im_diff < 1e-15
    out.append(
        f"  slit strip: max|Im f_beta|={max_im:.6f} (<pi/2), cut_mod_err={max_cut_err:.2e}, "
        f"Im(cosh^2 z) diff={im_diff:.2e}, beta=0.01 Re diff={0.5 * math.log(math.tanh(0.01)):.6f}"
    )

    # General ferromagnetic Ising boundary L^1 integral scaling as O(B_eff^2)
    b_vals = []
    for B_eff in [2.0, 4.0, 8.0, 12.0]:
        nt = 4000
        ta, tb = -B_eff - 10.0, B_eff + 10.0
        dt = (tb - ta) / nt
        tot = 0.0
        for i in range(nt):
            t = ta + (i + 0.5) * dt
            val = abs(math.log(max(1e-30, math.sinh(t) ** 2)))
            kern = math.cosh(0.5 * B_eff) / math.sqrt(math.cosh(t) * math.cosh(t - B_eff))
            tot += val * kern * dt
        b_vals.append(f"{B_eff:.0f}:{tot / (B_eff ** 2):.3f}")
    out.append(f"  general Ising boundary I/B_eff^2: {', '.join(b_vals)}")

    # Exact Zolotarev type-(n-1,n) rational approximation to (v+a)^(-1/2) on [0, sinh^2 H]
    H_i, beta_i = 1.0, 2.5
    s_r = math.exp(-2.0 * beta_i)
    a_i = s_r * s_r
    M_hi = math.sinh(H_i) ** 2 + a_i
    k_mod = math.sqrt(1.0 - a_i / M_hi)
    kp_mod = math.sqrt(a_i / M_hi)
    K_val = agm_K(k_mod)
    Kp_val = agm_K(kp_mod)
    C_is = ising_slit_capacity(H_i, s_r)
    for n_z in [2, 4, 6, 8, 12, 16]:
        cs_z = []
        for l in range(1, 2 * n_z):
            sn, cn, _ = jacobi_ellip(l * K_val / (2.0 * n_z), k_mod * k_mod)
            cs_z.append(a_i * (sn / cn) ** 2)
        ratios = []
        for j in range(401):
            v_val = a_i * ((M_hi / a_i) ** (j / 400.0) - 1.0)
            num = 1.0
            den = 1.0
            for idx, c_l in enumerate(cs_z, start=1):
                if idx % 2 == 0:
                    num *= v_val + a_i + c_l
                else:
                    den *= v_val + a_i + c_l
            ratios.append(math.sqrt(v_val + a_i) * (num / den))
        rmin, rmax = min(ratios), max(ratios)
        rel_err = (rmax - rmin) / (rmax + rmin)
        pred_4 = 4.0 * math.exp(-4.0 * n_z / C_is)
        out.append(f"  Zolotarev n={n_z:2d} (m={2*n_z:2d}): rel_err={rel_err:.3e}, 4*e^(-2m/C_Ising)={pred_4:.3e}")
    out.append(f"  C_Ising(H=1,beta=2.5)={C_is:.6f}, asym={(4.0 / math.pi ** 2) * math.log(4.0 * math.sinh(H_i) / s_r):.6f}, pi*K'/K={math.pi * Kp_val / K_val:.6f}")

    # Uniform-in-beta bound and Cauchy-cut decomposition
    max_inf_ratio = 0.0
    for b_u in [0.5, 1.0, 2.0, 5.0]:
        gap = 0.0
        for j in range(201):
            h = -3.0 + 6.0 * j / 200.0
            fb = math.log(math.cosh(h) + math.sqrt(math.sinh(h) ** 2 + math.exp(-4.0 * b_u)))
            gap = max(gap, abs(fb - abs(h)))
        assert gap <= math.exp(-2.0 * b_u) + 1e-14
        max_inf_ratio = max(max_inf_ratio, gap / math.exp(-2.0 * b_u))

    beta_c = 2.0
    r_c = math.asin(math.exp(-2.0 * beta_c))
    cr, sr_c = math.cos(r_c), math.sin(r_c)

    def g_D(h: complex) -> complex:
        if h.real < 0:
            h = -h
        s = cmath.sinh(h)
        return cmath.log(cmath.cosh(h) + cmath.sqrt(s * s + sr_c * sr_c))

    max_cut_decomp = 0.0
    R0 = 3.0
    eps_c = 1e-9
    segs = [
        (-R0 - 1j * (0.5 * math.pi - eps_c), R0 - 1j * (0.5 * math.pi - eps_c)),
        (R0 - 1j * (0.5 * math.pi - eps_c), R0 + 1j * (0.5 * math.pi - eps_c)),
        (R0 + 1j * (0.5 * math.pi - eps_c), -R0 + 1j * (0.5 * math.pi - eps_c)),
        (-R0 + 1j * (0.5 * math.pi - eps_c), -R0 - 1j * (0.5 * math.pi - eps_c)),
    ]
    for h_val in [0.0, 0.2, 0.7, 1.5]:
        o_tot = 0j
        for sa, sb in segs:
            dz = (sb - sa) / 2000
            for k in range(2000):
                z = sa + (k + 0.5) * dz
                o_tot += g_D(z) / (z - h_val) * dz
        outer = (o_tot / (2j * math.pi)).real
        c_tot = 0.0
        dp_c = (0.5 * math.pi) / 4000
        for k in range(4000):
            phi = (k + 0.5) * dp_c
            sy = math.sqrt(sr_c * sr_c + cr * cr * math.sin(phi) ** 2)
            y = math.acos(cr * math.cos(phi))
            c_tot += phi * (cr * math.sin(phi) / sy) * (y / (y * y + h_val * h_val)) * dp_c
        cut = (2.0 / math.pi) * c_tot
        max_cut_decomp = max(max_cut_decomp, abs(g_D(h_val).real - (outer - cut)))
    assert max_cut_decomp < 1e-6
    # Dyadic Gauss-Legendre quadrature of g_cut(h) on [0, pi/2] using phi -> y(phi)
    t0_cut = math.tan(r_c)
    cut_edges = [0.0, t0_cut]
    cur_e = t0_cut
    while 2.0 * cur_e < 0.5 * math.pi:
        cur_e *= 2.0
        cut_edges.append(cur_e)
    cut_edges.append(0.5 * math.pi)
    q_cut = 10
    cu_q, cw_q = leggauss(q_cut)
    max_dyad_cut_err = 0.0
    for h_val in [0.0, 0.2, 0.7, 1.0]:
        # Reference g_cut by fine midpoint
        ref_cut = 0.0
        dp_c = (0.5 * math.pi) / 4000
        for k in range(4000):
            phi = (k + 0.5) * dp_c
            sy = math.sqrt(sr_c * sr_c + cr * cr * math.sin(phi) ** 2)
            y = math.acos(cr * math.cos(phi))
            ref_cut += phi * (cr * math.sin(phi) / sy) * (y / (y * y + h_val * h_val)) * dp_c
        ref_cut *= -2.0 / math.pi
        approx_cut = 0.0
        for ea, eb in zip(cut_edges[:-1], cut_edges[1:]):
            mid_e, half_e = 0.5 * (ea + eb), 0.5 * (eb - ea)
            for u_q, w_q in zip(cu_q, cw_q):
                phi = mid_e + half_e * u_q
                sy = math.sqrt(sr_c * sr_c + cr * cr * math.sin(phi) ** 2)
                y = math.acos(cr * math.cos(phi))
                approx_cut += half_e * w_q * phi * (cr * math.sin(phi) / sy) * (y / (y * y + h_val * h_val))
        approx_cut *= -2.0 / math.pi
        max_dyad_cut_err = max(max_dyad_cut_err, abs(ref_cut - approx_cut))
    assert max_dyad_cut_err < 1e-6
    out.append(f"  uniform-in-beta max ratio={max_inf_ratio:.6f} (<=1 PASS); Cauchy-cut diff={max_cut_decomp:.2e}; dyadic-GL g_cut err={max_dyad_cut_err:.2e} ({len(cut_edges)-1}x{q_cut})")

    # Independent DP for 1D Ising magnetization counts at N=20, H=1, delta=1e-4
    N_sp = 20
    dp_st = {(1, 1, 0): 1}
    for _ in range(1, N_sp):
        ndp: dict[tuple[int, int, int], int] = {}
        for (s, mv, dw), cnt in dp_st.items():
            for sn in (1, -1):
                key = (sn, mv + sn, dw + (1 if sn != s else 0))
                ndp[key] = ndp.get(key, 0) + cnt
        dp_st = ndp
    mag_dw: dict[tuple[int, int], int] = {}
    for (s, mv, dw), cnt in dp_st.items():
        dw_tot = dw + (1 if s != 1 else 0)
        mag_dw[(mv, dw_tot)] = mag_dw.get((mv, dw_tot), 0) + cnt
        mag_dw[(-mv, dw_tot)] = mag_dw.get((-mv, dw_tot), 0) + cnt
    assert sum(mag_dw.values()) == 2 ** N_sp
    for b_str in ["0.0", "0.5", "1.0", "1.5", "2.5", "4.0"]:
        b_dec = Decimal(b_str)
        mag_lw: dict[int, Decimal] = {}
        for (mv, dw_tot), cnt in mag_dw.items():
            term = Decimal(cnt).ln() + b_dec * Decimal(N_sp - 2 * dw_tot)
            mag_lw[mv] = term if mv not in mag_lw else lse_dec([mag_lw[mv], term])
        ms_sorted = sorted(mag_lw.keys())
        # Two-atom error
        err_2 = Decimal(0)
        for j in range(101):
            h_d = Decimal(-1) + Decimal(2 * j) / Decimal(100)
            lt = lse_dec([mag_lw[m] + h_d * Decimal(m) for m in ms_sorted])
            l2 = lse_dec([mag_lw[N_sp] + h_d * Decimal(N_sp), mag_lw[-N_sp] + h_d * Decimal(-N_sp)])
            err_2 = max(err_2, abs(lt - l2))
        if b_str == "4.0":
            out.append(f"  1D Ising DP (N=20, H=1, beta=4.0): 2-atom err={float(err_2):.6e}, C(20,2)*e^-16={190 * math.exp(-16):.6e}")
        # Smallest m-point Gauss-in-h rule using float64 log-shift on normalized measure
        b_f = float(b_str)
        m_list = [float(m) for m in ms_sorted]
        lw_list = [float(mag_lw[m]) for m in ms_sorted]
        ml0 = max(lw_list)
        lw_norm = [v - ml0 for v in lw_list]
        m_pos = len(m_list)
        for m_try in range(2, len(m_list) + 1):
            qm, qw = stieltjes_gauss(m_list, [math.exp(v) for v in lw_norm], m_try)
            if not qm:
                continue
            mx_e = 0.0
            for j in range(101):
                h_f = -1.0 + 2.0 * j / 100.0
                lt_f = lse([lw + h_f * mv for mv, lw in zip(m_list, lw_norm)])
                la_f = lse([math.log(w) + h_f * mv for mv, w in zip(qm, qw) if w > 0.0])
                mx_e = max(mx_e, abs(lt_f - la_f))
            if mx_e <= 1e-4:
                m_pos = m_try
                break
        if b_str in ("0.0", "1.0", "2.5", "4.0"):
            out.append(f"  1D Ising DP Gauss (N=20, H=1, beta={b_str}): m_pos={m_pos:2d}, 2-atom err={float(err_2):.2e}")

    # Curie-Weiss 60-digit expansion and finite-N first imaginary-axis zeros
    for b_cw in ["0.9", "0.99", "0.999"]:
        b = Decimal(b_cw)
        t = (Decimal(1) / b - Decimal(1)).sqrt()
        r_ex = dec_atan(t) - (b * (Decimal(1) - b)).sqrt()
        r_lead = (Decimal(2) / Decimal(3)) * (Decimal(1) - b) ** Decimal("1.5")
        r_2 = r_lead * (Decimal(1) + Decimal(3) / Decimal(10) * (Decimal(1) - b))
        out.append(f"  CW beta={b_cw}: r_ex/lead={float(r_ex / r_lead):.8f}, r_ex/2-term={float(r_ex / r_2):.8f}")

    # Finite-N Curie-Weiss zeros on imaginary axis at beta=0.5
    beta_cw = 0.5
    r_cw_inf = math.atan(math.sqrt(1.0 / beta_cw - 1.0)) - math.sqrt(beta_cw * (1.0 - beta_cw))
    cw_zeros = []
    for N_cw in [20, 40, 80]:
        log_c = [math.lgamma(N_cw + 1) - math.lgamma(k + 1) - math.lgamma(N_cw - k + 1) for k in range(N_cw + 1)]
        ms_cw = [2 * k - N_cw for k in range(N_cw + 1)]
        log_wt = [lc + 0.5 * beta_cw * (m * m) / N_cw for lc, m in zip(log_c, ms_cw)]
        lw_max = max(log_wt)
        wts = [math.exp(v - lw_max) for v in log_wt]

        def z_re(th: float) -> float:
            return sum(w * math.cos(th * m) for w, m in zip(wts, ms_cw))

        prev_t, prev_v = 0.0, z_re(0.0)
        z0 = None
        for step in range(1, 501):
            t_now = 1.2 * step / 500.0
            v_now = z_re(t_now)
            if v_now <= 0.0:
                lo, hi = prev_t, t_now
                for _ in range(60):
                    mid = 0.5 * (lo + hi)
                    if z_re(mid) > 0.0:
                        lo = mid
                    else:
                        hi = mid
                z0 = 0.5 * (lo + hi)
                break
            prev_t, prev_v = t_now, v_now
        assert z0 is not None
        cw_zeros.append((N_cw, z0))
    out.append(
        f"  CW finite-N (beta=0.5, r_inf={r_cw_inf:.6f}): "
        + ", ".join(f"N={n}:{z:.6f}" for n, z in cw_zeros)
    )
    return out


def build_report() -> str:
    lines = [
        "Dual Log-Partition Compression Verification (pure Python stdlib)",
        "=" * 68,
    ]
    lines.extend(section_1_equivalence())
    lines.extend(section_2_constants())
    lines.extend(section_3_comb_and_rolle())
    lines.extend(section_4_two_family())
    lines.extend(section_5_uniform_and_small_a())
    lines.extend(section_6_multidim())
    lines.extend(section_7_ising_and_cw())
    lines.append("=" * 68)
    lines.append("ALL CHECKS PASSED")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = build_report()
    if args.check:
        expected = OUT_PATH.read_bytes()
        actual = text.encode("utf-8")
        if actual != expected:
            print(f"CHECK FAILED: expected {len(expected)} bytes, got {len(actual)} bytes", file=sys.stderr)
            return 1
        print(f"CHECK OK: {len(actual)} bytes exact match")
        return 0
    OUT_PATH.write_bytes(text.encode("utf-8"))
    print(f"WROTE {OUT_PATH.name}: {len(text.encode('utf-8'))} bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
