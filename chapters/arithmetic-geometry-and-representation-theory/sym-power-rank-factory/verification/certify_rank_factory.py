#!/usr/bin/env python3
"""
Certified 40-digit interval-arithmetic explicit-formula factory for odd symmetric powers
L(Sym^{2k-1} E, s) using multi-term nonnegative bandlimited convolution kernels:

  varphi_L(x) = 1_{|x| <= L/2} * sum_{j=0}^m c_j cos((2j+1) pi x / L),
  F_L = varphi_L * varphi_L,   f_L(x) = F_L(x) / F_L(0).

Conditional on Hasse-Weil analytic continuation, functional equation, order <= 1, and GRH
from constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).

Checks:
1. Exact curve invariants (c4, disc) and bad-prime point counts a_p(E) for:
   - All 6 empirical order-2 BST97 curves (t in {5/2, 4/3, 2, 6, 5/9, 1/8}) at Sym^3,
     comparing Mestre (M) directly against K2=(1,-1/3) and K3=(1,-1/3,1/5).
   - 176c2 (additive wild 2-adic curve, f_2=4) at Sym^3, Sym^5, Sym^7.
   - 7 small-conductor non-CM semistable curves (11a1, 14a1, 15a1, 17a1, 19a1, 37a1, 37b1)
     across Sym^3, Sym^5, Sym^7, and Sym^9 (for 11a1, 14a1, 37a1).
2. Rigorous 40-digit mpmath.iv enclosures of the central-order upper bound
   ord_{s=k} L(Sym^{2k-1} E, s) <= B_hi for each kernel.
3. Rigorous 40-digit mpmath.iv enclosures certifying lower bounds gamma_1 > gamma_0 on the
   lowest non-central zero height for every certified exact rank-0 and rank-1 curve/power,
   with threshold tau_iv computed directly in outward-rounded mpmath.iv arithmetic.
4. Supports --cert PATH to save JSON certificate and --check PATH for fast verification.
"""

import argparse
import json
import math
from pathlib import Path
import numpy as np
import mpmath as mp


# Canonical exact rational kernels (numerator, denominator) pairs
KERNELS = {
    "M":  [(1, 1)],                            # Mestre (m=0)
    "K2": [(1, 1), (-1, 3)],                   # 2-term Fejer-boxcar (m=1, max fhat(0))
    "K3": [(1, 1), (-1, 3), (1, 5)],           # 3-term Fejer-boxcar (m=2, max fhat(0))
    "Kp": [(1, 1), (1, 3)],                    # 2-term C^6 super-decay cos^3 (m=1)
}


def outward_float_lo(x_mpf):
    """Return an IEEE-754 float guaranteed <= x_mpf."""
    f = float(x_mpf)
    if mp.mpf(f) > x_mpf:
        f = math.nextafter(f, -math.inf)
    return f


def outward_float_hi(x_mpf):
    """Return an IEEE-754 float guaranteed >= x_mpf."""
    f = float(x_mpf)
    if mp.mpf(f) < x_mpf:
        f = math.nextafter(f, math.inf)
    return f


def curve_invariants(a_invs):
    a1, a2, a3, a4, a6 = a_invs
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4 = b2 * b2 - 24 * b4
    disc = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6
    return b2, b4, b6, c4, disc


def primes_up_to(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if sieve[i]:
            sieve[i * i : n + 1 : i] = b"\x00" * len(sieve[i * i : n + 1 : i])
    return [i for i, v in enumerate(sieve) if v]


def compute_ap_exact(a_invs, primes):
    """Exact integer point counting a_p(E) = p + 1 - #E(F_p)."""
    a1, a2, a3, a4, a6 = a_invs
    b2, b4, b6, c4, disc = curve_invariants(a_invs)
    aps = {}
    for p in primes:
        if p == 2:
            cnt = 1
            for x in range(2):
                for y in range(2):
                    if (y * y + a1 * x * y + a3 * y - (x**3 + a2 * x * x + a4 * x + a6)) % 2 == 0:
                        cnt += 1
            aps[p] = 3 - cnt
        else:
            xs = np.arange(p, dtype=np.int64)
            rhs = (4 * xs**3 + b2 * xs**2 + 2 * b4 * xs + b6) % p
            leg = np.full(p, -1, dtype=np.int64)
            leg[0] = 0
            sq = (xs * xs) % p
            leg[sq[1:]] = 1
            aps[p] = -int(np.sum(leg[rhs]))
    return aps, c4, disc


def coeffs_to_iv(rat_coeffs):
    return [mp.iv.mpf(num) / mp.iv.mpf(den) for num, den in rat_coeffs]


def iv_f_kernel(x_iv, L_iv, c_iv):
    """Exact closed-form interval enclosure of f_L(x) = F_L(x)/F_L(0) for x_iv subset [0, L]."""
    u = x_iv / L_iv
    pi_iv = mp.iv.pi
    m = len(c_iv)
    S = sum(c * c for c in c_iv)
    omegas = [(2 * j + 1) * pi_iv for j in range(m)]
    val = mp.iv.mpf(0)
    for j in range(m):
        w = omegas[j]
        val += (c_iv[j] ** 2) * ((1 - u) * mp.iv.cos(w * u) + mp.iv.sin(w * u) / w)
    for j in range(m):
        for l in range(j + 1, m):
            wj, wl = omegas[j], omegas[l]
            sgn = -1 if ((j - l) % 2) else 1
            val += (
                4 * sgn * c_iv[j] * c_iv[l]
                * (wj * mp.iv.sin(wl * u) - wl * mp.iv.sin(wj * u))
                / (wj * wj - wl * wl)
            )
    return val / S


def iv_fhat0(L_iv, c_iv):
    """Exact interval enclosure of f_hat_L(0) = (8 L / (pi^2 S)) * (sum (-1)^j c_j / (2j+1))^2."""
    pi_iv = mp.iv.pi
    S = sum(c * c for c in c_iv)
    s = mp.iv.mpf(0)
    for j, c in enumerate(c_iv):
        sgn = -1 if (j % 2) else 1
        s += sgn * c / (2 * j + 1)
    return 8 * L_iv * (s * s) / (pi_iv * pi_iv * S)


def iv_sinc_point(z_mp):
    """Exact interval enclosure of sinc(z) = sin(z)/z at a single non-negative mpf z_mp."""
    if z_mp == 0:
        return mp.iv.mpf(1)
    z_iv = mp.iv.mpf(z_mp)
    return mp.iv.sin(z_iv) / z_iv


def iv_sinc(z_iv):
    """
    Singularity-free interval enclosure of sinc(z) = sin(z)/z.
    Since sinc(z) is even and strictly decreasing on [0, pi], for any interval with |z| <= pi
    we enclose sinc(z_iv) exactly via endpoints [sinc(z_max), sinc(z_min)], avoiding 0/0.
    """
    z_abs_max = max(abs(z_iv.a), abs(z_iv.b))
    if z_abs_max <= mp.mpf("3.14"):
        z_abs_min = mp.mpf(0) if (z_iv.a <= 0 <= z_iv.b) else min(abs(z_iv.a), abs(z_iv.b))
        lo_iv = iv_sinc_point(z_abs_max)
        hi_iv = iv_sinc_point(z_abs_min)
        return mp.iv.mpf([lo_iv.a, hi_iv.b])
    return mp.iv.sin(z_iv) / z_iv


def iv_fhat_ratio(t_iv, L_iv, c_iv):
    """
    Exact singularity-free interval enclosure of f_hat_L(t) / f_hat_L(0)
    = [ phi_hat_L(t) / phi_hat_L(0) ]^2.
    Using phi_hat_L(t) = (L/2) sum_j c_j (sinc((omega_j - L t)/2) + sinc((omega_j + L t)/2)).
    """
    pi_iv = mp.iv.pi
    s_iv = L_iv * t_iv
    num = mp.iv.mpf(0)
    den = mp.iv.mpf(0)
    for j, c in enumerate(c_iv):
        wj = (2 * j + 1) * pi_iv
        num += c * (iv_sinc((wj - s_iv) / 2) + iv_sinc((wj + s_iv) / 2))
        sgn = -1 if (j % 2) else 1
        den += sgn * c * 4 / ((2 * j + 1) * pi_iv)
    ratio = num / den
    return ratio * ratio


def float_fhat_ratio(t, L, rat_coeffs):
    s = L * t
    num = 0.0
    den = 0.0
    for j, (n_c, d_c) in enumerate(rat_coeffs):
        c = n_c / d_c
        wj = (2 * j + 1) * math.pi
        z1 = 0.5 * (wj - s)
        z2 = 0.5 * (wj + s)
        s1 = 1.0 if abs(z1) < 1e-12 else math.sin(z1) / z1
        s2 = 1.0 if abs(z2) < 1e-12 else math.sin(z2) / z2
        num += c * (s1 + s2)
        den += ((-1) ** j) * c * 4.0 / ((2 * j + 1) * math.pi)
    r = num / den
    return r * r


def certify_zero_height(r0, bound_iv, L, rat_coeffs, c_iv, n_grid=80):
    """
    If r0 is the certified exact central order and bound_iv encloses the explicit-formula
    right-hand side, then for the lowest non-central zero height gamma_1 > 0:
        f_hat_L(gamma_1) / f_hat_L(0) <= (bound_iv.b - r0) / 2.
    Compute tau_iv directly in outward-rounded mpmath.iv from bound_iv.b, and certify the
    largest 4-decimal gamma_0 > 0 such that inf_{t in [0, gamma_0]} f_hat_L(t)/f_hat_L(0)
    is strictly greater than tau_iv.b in 40-digit interval arithmetic.
    """
    tau_iv = (mp.iv.mpf(bound_iv.b) - mp.iv.mpf(r0)) / 2
    tau_f = outward_float_hi(tau_iv.b)
    if tau_f <= 0.0 or tau_f >= 0.999:
        return 0.0
    # Heuristic search for first t > 0 where float_fhat_ratio(t) <= tau_f (up to 5*pi/L)
    t_hi = 0.0
    step = 0.05 / L
    t_cur = step
    t_limit = 5.0 * math.pi / L
    while t_cur <= t_limit:
        if float_fhat_ratio(t_cur, L, rat_coeffs) <= tau_f:
            t_hi = t_cur
            break
        t_cur += step
    if t_hi == 0.0:
        return 0.0
    # Bisect in [t_hi - step, t_hi]
    lo, hi = max(0.0, t_hi - step), t_hi
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float_fhat_ratio(mid, L, rat_coeffs) > tau_f:
            lo = mid
        else:
            hi = mid
    # Step back slightly and certify in rigorous 40-digit interval arithmetic on [0, gamma_0]
    L_iv = mp.iv.mpf(str(L))
    for shrink in (0.998, 0.99, 0.97, 0.95, 0.90):
        g0 = math.floor(lo * shrink * 10000.0) / 10000.0
        if g0 <= 0.0:
            return 0.0
        g0_iv = mp.iv.mpf(f"{g0:.4f}")
        dt = g0_iv / n_grid
        ok = True
        for i in range(n_grid):
            t_a = i * dt
            t_b = g0_iv if i == n_grid - 1 else (i + 1) * dt
            t_seg = mp.iv.mpf([t_a.a, t_b.b])
            val = iv_fhat_ratio(t_seg, L_iv, c_iv)
            if not (val.a > tau_iv.b):
                ok = False
                break
        if ok:
            return g0
    return 0.0


def iv_archimedean_term(L, k, c_iv, n_sub=800):
    """
    Rigorous interval enclosure of
      2 * sum_{a=1}^k ( int_0^L (e^{-x}/x - e^{-ax}/(1-e^{-x}) f_L(x)) dx + int_L^inf e^{-x}/x dx )
    valid for ANY multi-term convolution kernel f_L(x) = F_L(x)/F_L(0).
    Uses Cauchy-Schwarz bounds: 0 <= 1 - f_L(x) <= (M_2 / 2) x^2, where
      M_2 = (sum_j c_j^2 omega_j^2) / (L^2 sum_j c_j^2) >= sup_x |f_L''(x)|.
    """
    L_iv = mp.iv.mpf(str(L))
    delta = L_iv / n_sub
    pi_iv = mp.iv.pi
    assert float(delta.b) < min(0.25, L / 4.0)

    S = sum(c * c for c in c_iv)
    M2 = sum((c_iv[j] ** 2) * (((2 * j + 1) * pi_iv) ** 2) for j in range(len(c_iv))) / (L_iv * L_iv * S)
    half_M2 = M2 / 2

    x0 = mp.iv.mpf([0, delta.b])
    tail_e1 = mp.iv.mpf([0, (mp.iv.exp(-L_iv) / L_iv).b])

    # Precompute f_L(xj) on all subintervals once across a=1..k
    x_los = [j * delta for j in range(1, n_sub)]
    x_his = [L_iv if j == n_sub - 1 else (j + 1) * delta for j in range(1, n_sub)]
    widths = [x_his[i] - x_los[i] for i in range(n_sub - 1)]
    xjs = [mp.iv.mpf([x_los[i].a, x_his[i].b]) for i in range(n_sub - 1)]
    fxs = [iv_f_kernel(xj, L_iv, c_iv) for xj in xjs]
    one_minus_fxs = [mp.iv.mpf([max((1 - fx).a, mp.mpf(0)), (1 - fx).b]) for fx in fxs]

    total = mp.iv.mpf(0)
    for a in range(1, k + 1):
        # Enclosure on [0, delta]
        term1 = mp.iv.exp(-x0) * (a - 1) * mp.iv.mpf([mp.iv.exp(-(a - 1) * delta).a, 1])
        bernoulli_shift = mp.iv.mpf([mp.iv.mpf("0.5").a, (mp.iv.mpf("0.5") + delta / 12).b])
        term2 = mp.iv.exp(-a * x0) * bernoulli_shift
        # 0 <= e^{-ax}/(1 - e^{-x}) * (1 - f_L(x)) <= (1/x + 1) * (M2/2) * x^2 <= (1 + delta) * (M2/2) * delta
        term3 = mp.iv.mpf([0, ((1 + delta) * half_M2 * delta).b])
        sub_sum = delta * (term1 - term2 + term3)

        for i in range(n_sub - 1):
            x_lo, x_hi, width, xj = x_los[i], x_his[i], widths[i], xjs[i]
            if float(x_hi.b) <= 1.0:
                if a == 1:
                    t1 = mp.iv.mpf(0)
                else:
                    h_lo = (1 - mp.iv.exp(-(a - 1) * x_hi)) / x_hi
                    h_hi = (1 - mp.iv.exp(-(a - 1) * x_lo)) / x_lo
                    t1 = mp.iv.exp(-xj) * mp.iv.mpf([h_lo.a, h_hi.b])
                g_lo = 1 / (1 - mp.iv.exp(-x_lo)) - 1 / x_lo
                g_hi = 1 / (1 - mp.iv.exp(-x_hi)) - 1 / x_hi
                t2 = mp.iv.exp(-a * xj) * mp.iv.mpf([g_lo.a, g_hi.b])
                t3 = mp.iv.exp(-a * xj) / (1 - mp.iv.exp(-xj)) * one_minus_fxs[i]
                ig = t1 - t2 + t3
            else:
                ig = mp.iv.exp(-xj) / xj - mp.iv.exp(-a * xj) / (1 - mp.iv.exp(-xj)) * fxs[i]
            sub_sum += width * ig

        total += 2 * (sub_sum + tail_e1)
    return total


def precompute_prime_weights(primes, L, c_iv):
    """Precompute 2 * (log p / p^{m/2}) * f_L(m log p) in interval arithmetic for all p^m < e^L."""
    L_iv = mp.iv.mpf(str(L))
    p_cut = int(math.floor(math.exp(L)))
    weights = {}
    for p in primes:
        if p > p_cut:
            break
        p_iv = mp.iv.mpf(p)
        lp = mp.iv.log(p_iv)
        if lp.a >= L_iv.b:
            break
        m_list = []
        m = 1
        while m * float(lp.a) < L:
            ml = m * lp
            if ml.a >= L_iv.b:
                break
            ml_clamped = mp.iv.mpf([ml.a, min(ml.b, L_iv.b)])
            w = 2 * lp / (p_iv ** (mp.iv.mpf(m) / 2)) * iv_f_kernel(ml_clamped, L_iv, c_iv)
            m_list.append((m, w))
            m += 1
        weights[p] = m_list
    return weights, p_cut


def precompute_chebyshev(primes, aps, max_L, max_k, skip_primes):
    """Precompute Chebyshev T_r(cos theta_p) in interval arithmetic for a curve."""
    cheb = {}
    p_cut = int(math.floor(math.exp(max_L)))
    for p in primes:
        if p > p_cut:
            break
        if p in skip_primes:
            continue
        p_iv = mp.iv.mpf(p)
        cos_th = mp.iv.mpf(aps[p]) / (2 * mp.iv.sqrt(p_iv))
        cos_th = mp.iv.mpf([max(cos_th.a, mp.mpf(-1)), min(cos_th.b, mp.mpf(1))])
        max_m = int(math.floor(max_L / math.log(p)))
        max_r = (2 * max_k - 1) * max_m
        T = [mp.iv.mpf(1), cos_th]
        for _ in range(2, max_r + 1):
            T.append(2 * cos_th * T[-1] - T[-2])
        cheb[p] = T
    return cheb


def eval_bound_iv(Nsym, k, mult_bad, add_bad, L, kernel_name, arch_cache, weight_cache, cheb, primes):
    c_iv = coeffs_to_iv(KERNELS[kernel_name])
    L_iv = mp.iv.mpf(str(L))
    pi_iv = mp.iv.pi
    n = 2 * k - 1

    arch_key = (L, k, kernel_name)
    if arch_key not in arch_cache:
        arch_cache[arch_key] = iv_archimedean_term(L, k, c_iv)
    arch_iv = arch_cache[arch_key]

    w_key = (L, kernel_name)
    if w_key not in weight_cache:
        weight_cache[w_key] = precompute_prime_weights(primes, L, c_iv)
    weights, p_cut = weight_cache[w_key]

    c_arch = mp.iv.log(mp.iv.mpf(Nsym)) - 2 * k * mp.iv.log(2 * pi_iv) + arch_iv
    prime_sum = mp.iv.mpf(0)
    for p, m_list in weights.items():
        if p in add_bad:
            continue
        elif p in mult_bad:
            ap_bad = mult_bad[p]
            p_iv = mp.iv.mpf(p)
            for m, w in m_list:
                c_pm = mp.iv.mpf(ap_bad ** m) * (p_iv ** (-mp.iv.mpf(n * m) / 2))
                prime_sum += c_pm * w
        else:
            T = cheb[p]
            for m, w in m_list:
                c_pm = mp.iv.mpf(0)
                for j in range(1, k + 1):
                    c_pm += 2 * T[(2 * j - 1) * m]
                prime_sum += c_pm * w

    fhat0_iv = iv_fhat0(L_iv, c_iv)
    bound_iv = (c_arch - prime_sum) / fhat0_iv
    return bound_iv, p_cut


def semistable_root_number(mult_bad, k):
    """Exact global root number eta(Sym^{2k-1} E) for semistable E/Q."""
    # eps_infty = (-1)^(k(k+1)/2), eps_p = -a_p(E) at each multiplicative prime p
    eps_inf = -1 if ((k * (k + 1) // 2) % 2) else 1
    eps_fin = 1
    for ap in mult_bad.values():
        eps_fin *= -ap
    return eps_inf * eps_fin


# Curve database:
# (label, group, a_invs, mult_bad, add_bad, sym_specs)
# sym_specs: list of (k, Nsym, eta_or_None, L, kernels_to_run)
CURVES = [
    # --- Group 1: All 6 empirical order-2 BST97 curves (Sym^3, L=8.0; plus L=9.0 for t=1/8) ---
    ("BST t=5/2 (39a4)", "BST97", [1, 1, 0, 1, 0],       {3: -1, 13: 1},        set(), [(2, 3**3 * 13**3,               None, 8.0, ["M", "K2", "K3"])]),
    ("BST t=4/3 (312)",  "BST97", [0, 1, 0, 8, -448],    {3: 1, 13: 1},         {2},   [(2, 2**6 * 3**3 * 13**3,        None, 8.0, ["M", "K2", "K3"])]),
    ("BST t=2 (2793)",   "BST97", [1, 1, 0, 416, -9617], {3: -1, 19: 1},        {7},   [(2, 3**3 * 7**4 * 19**3,        None, 8.0, ["M", "K2", "K3"])]),
    ("BST t=6 (105)",    "BST97", [1, 0, 1, 17, -37],    {3: 1, 5: 1, 7: 1},    set(), [(2, 105**3,                     +1,   8.0, ["M", "K2", "K3"])]),
    ("BST t=5/9 (6384)", "BST97", [0, 130, 0, 2401, 0],  {3: 1, 7: 1, 19: 1},   {2},   [(2, 2**8 * 3**3 * 7**3 * 19**3, None, 8.0, ["M", "K2", "K3"])]),
    ("BST t=1/8 (6216)", "BST97", [0, 23, 0, 49, 0],     {3: -1, 7: 1, 37: 1},  {2},   [(2, 2**6 * 3**3 * 7**3 * 37**3, None, 8.0, ["M", "K2", "K3"]),
                                                                                        (2, 2**6 * 3**3 * 7**3 * 37**3, None, 9.0, ["M", "K2", "K3"])]),

    # --- Group 2: 176c2 (additive wild 2-adic curve, f_2 = 4) ---
    ("176c2", "HERO-ADD", [0, -1, 0, -77, 289], {11: 1}, {2}, [
        (2, 2**8 * 11**3,  None, 8.0, ["M", "K2", "K3"]),
        (3, 2**12 * 11**5, None, 9.0, ["M", "K2", "K3"]),
        (4, 2**16 * 11**7, None, 9.0, ["M", "K2", "K3"]),
    ]),

    # --- Group 3: 7 small-conductor non-CM semistable curves ---
    ("11a1", "HERO-SS", [0, -1, 1, -10, -20], {11: 1}, set(), [
        (2, 11**3, semistable_root_number({11: 1}, 2), 8.0, ["M", "K2", "Kp"]),
        (3, 11**5, semistable_root_number({11: 1}, 3), 8.0, ["M", "K2", "Kp"]),
        (4, 11**7, semistable_root_number({11: 1}, 4), 9.0, ["M", "K2", "K3"]),
        (5, 11**9, semistable_root_number({11: 1}, 5), 9.0, ["M", "K2", "K3"]),
    ]),
    ("14a1", "HERO-SS", [1, 0, 1, 4, -6], {2: -1, 7: 1}, set(), [
        (2, 14**3, semistable_root_number({2: -1, 7: 1}, 2), 8.0, ["M", "K2", "Kp"]),
        (3, 14**5, semistable_root_number({2: -1, 7: 1}, 3), 8.0, ["M", "K2", "Kp"]),
        (4, 14**7, semistable_root_number({2: -1, 7: 1}, 4), 9.0, ["M", "K2", "K3"]),
        (5, 14**9, semistable_root_number({2: -1, 7: 1}, 5), 9.0, ["M", "K2", "K3"]),
    ]),
    ("15a1", "HERO-SS", [1, 1, 1, -10, -10], {3: -1, 5: 1}, set(), [
        (2, 15**3, semistable_root_number({3: -1, 5: 1}, 2), 8.0, ["M", "K2", "Kp"]),
        (3, 15**5, semistable_root_number({3: -1, 5: 1}, 3), 8.0, ["M", "K2", "Kp"]),
        (4, 15**7, semistable_root_number({3: -1, 5: 1}, 4), 9.0, ["M", "K2", "K3"]),
    ]),
    ("17a1", "HERO-SS", [1, -1, 1, -1, -14], {17: 1}, set(), [
        (2, 17**3, semistable_root_number({17: 1}, 2), 8.0, ["M", "K2", "Kp"]),
        (3, 17**5, semistable_root_number({17: 1}, 3), 8.0, ["M", "K2", "K3"]),
        (4, 17**7, semistable_root_number({17: 1}, 4), 9.0, ["M", "K2", "K3"]),
    ]),
    ("19a1", "HERO-SS", [0, 1, 1, -9, -15], {19: 1}, set(), [
        (2, 19**3, semistable_root_number({19: 1}, 2), 8.0, ["M", "K2"]),
        (3, 19**5, semistable_root_number({19: 1}, 3), 8.0, ["M", "K2", "K3"]),
        (4, 19**7, semistable_root_number({19: 1}, 4), 9.0, ["M", "K2", "K3"]),
    ]),
    ("37a1", "HERO-SS", [0, 0, 1, -1, 0], {37: -1}, set(), [
        (2, 37**3, semistable_root_number({37: -1}, 2), 8.0, ["M", "K2"]),
        (3, 37**5, semistable_root_number({37: -1}, 3), 8.0, ["M", "K2", "K3"]),
        (4, 37**7, semistable_root_number({37: -1}, 4), 9.0, ["M", "K2"]),
        (5, 37**9, semistable_root_number({37: -1}, 5), 9.0, ["M", "K2", "K3"]),
    ]),
    ("37b1", "HERO-SS", [0, 1, 1, -23, -50], {37: 1}, set(), [
        (2, 37**3, semistable_root_number({37: 1}, 2), 8.0, ["M", "K2", "K3"]),
        (3, 37**5, semistable_root_number({37: 1}, 3), 8.0, ["M", "K2", "K3"]),
        (4, 37**7, semistable_root_number({37: 1}, 4), 9.0, ["M", "K2", "K3"]),
    ]),
]


def run_factory(cert_path=None):
    mp.iv.dps = 40
    max_L = max(spec[3] for c in CURVES for spec in c[5])
    primes = primes_up_to(int(math.ceil(math.exp(max_L))) + 10)
    arch_cache = {}
    weight_cache = {}
    results = []

    print(f"{'Curve':18s} | {'Sym':4s} | {'eta':3s} | {'L':3s} | {'Mestre':10s} | {'Best K':14s} | {'Rank':10s} | {'gamma_1 >':12s}")
    print("-" * 96)

    for label, group, a_invs, mult_bad, add_bad, specs in CURVES:
        aps, c4, disc = compute_ap_exact(a_invs, primes)
        # Verify bad primes
        for p, exp_ap in mult_bad.items():
            assert aps[p] == exp_ap, f"{label} p={p}: got {aps[p]}, expected {exp_ap}"
            assert disc % p == 0 and c4 % p != 0, f"{label} p={p}: not multiplicative!"
        for p in add_bad:
            assert aps[p] == 0, f"{label} additive p={p}: got {aps[p]}, expected 0"
            assert disc % p == 0 and c4 % p == 0, f"{label} p={p}: not additive!"

        curve_max_L = max(s[3] for s in specs)
        curve_max_k = max(s[0] for s in specs)
        cheb = precompute_chebyshev(primes, aps, curve_max_L, curve_max_k, set(mult_bad) | add_bad)

        for k, Nsym, eta, L, klist in specs:
            n = 2 * k - 1
            k_bounds = {}
            k_bound_ivs = {}
            p_cut = 0
            for kname in klist:
                bound_iv, p_cut = eval_bound_iv(
                    Nsym, k, mult_bad, add_bad, L, kname, arch_cache, weight_cache, cheb, primes
                )
                k_bound_ivs[kname] = bound_iv
                k_bounds[kname] = {
                    "lo": outward_float_lo(bound_iv.a),
                    "hi": outward_float_hi(bound_iv.b),
                }

            best_k = min(k_bounds, key=lambda kn: k_bound_ivs[kn].b)
            best_hi = k_bounds[best_k]["hi"]
            int_ub = int(math.floor(best_hi))

            # Determine exact rank if certified
            exact_rank = None
            if int_ub == 0:
                exact_rank = 0
            elif eta == 1 and int_ub < 2:
                exact_rank = 0
            elif eta == -1 and int_ub < 3:
                exact_rank = 1

            # Certify lowest non-central zero height lower bound across all evaluated kernels
            best_gamma0 = 0.0
            best_gamma_kernel = None
            if exact_rank is not None:
                for kname in klist:
                    g0 = certify_zero_height(
                        exact_rank, k_bound_ivs[kname], L, KERNELS[kname], coeffs_to_iv(KERNELS[kname])
                    )
                    if g0 > best_gamma0:
                        best_gamma0 = g0
                        best_gamma_kernel = kname

            row = {
                "curve": label,
                "group": group,
                "a_invs": a_invs,
                "c4": c4,
                "disc": disc,
                "sym_power": n,
                "k": k,
                "conductor": Nsym,
                "eta": eta,
                "L": L,
                "P_cut": p_cut,
                "bounds": k_bounds,
                "best_kernel": best_k,
                "best_bound_hi": best_hi,
                "int_upper_bound": int_ub,
                "exact_rank": exact_rank,
                "gamma1_lower_bound": best_gamma0,
                "gamma1_kernel": best_gamma_kernel,
            }
            results.append(row)

            eta_s = f"{eta:+d}" if eta is not None else " ?"
            rank_s = f"= {exact_rank} (EXACT)" if exact_rank is not None else f"<= {int_ub}"
            gam_s = f"{best_gamma0:.4f} ({best_gamma_kernel})" if best_gamma0 > 0 else "-"
            from decimal import Decimal, ROUND_CEILING
            m_hi_s = str(Decimal(str(k_bounds["M"]["hi"])).quantize(Decimal("0.000001"), rounding=ROUND_CEILING))
            b_hi_s = str(Decimal(str(best_hi)).quantize(Decimal("0.000001"), rounding=ROUND_CEILING))
            print(
                f"{label:18s} | S^{n:<2d} | {eta_s:3s} | {L:3.1f} | {m_hi_s:>10s} | "
                f"{best_k:2s}:{b_hi_s:>10s} | {rank_s:10s} | {gam_s:12s}"
            )

    print("-" * 96)
    n_exact_0 = sum(1 for r in results if r["exact_rank"] == 0)
    n_exact_1 = sum(1 for r in results if r["exact_rank"] == 1)
    print(f"Total rows: {len(results)} | Exact r=0: {n_exact_0} | Exact r=1: {n_exact_1}")

    if cert_path:
        out = {
            "gln_commit": "2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474",
            "kernels": {k: [f"{n}/{d}" for n, d in v] for k, v in KERNELS.items()},
            "dps": 40,
            "results": results,
        }
        Path(cert_path).write_text(json.dumps(out, indent=2) + "\n")
        print(f"Wrote certificate to {cert_path}")


def check_certificate(cert_path):
    """Fast verifier: re-verifies every best_kernel bound and gamma_1 lower bound in 40-digit iv."""
    mp.iv.dps = 40
    cert = json.loads(Path(cert_path).read_text())
    rows = cert["results"]
    max_L = max(r["L"] for r in rows)
    primes = primes_up_to(int(math.ceil(math.exp(max_L))) + 10)
    curve_map = {c[0]: c for c in CURVES}
    arch_cache = {}
    weight_cache = {}
    cheb_cache = {}

    for r in rows:
        label = r["curve"]
        _, _, a_invs, mult_bad, add_bad, _ = curve_map[label]
        if label not in cheb_cache:
            aps, c4, disc = compute_ap_exact(a_invs, primes)
            assert c4 == r["c4"] and disc == r["disc"]
            for p, exp_ap in mult_bad.items():
                assert aps[p] == exp_ap
            for p in add_bad:
                assert aps[p] == 0
            c_max_L = max(x["L"] for x in rows if x["curve"] == label)
            c_max_k = max(x["k"] for x in rows if x["curve"] == label)
            cheb_cache[label] = precompute_chebyshev(primes, aps, c_max_L, c_max_k, set(mult_bad) | add_bad)

        k = r["k"]
        L = r["L"]
        bk = r["best_kernel"]
        bound_iv, _ = eval_bound_iv(
            r["conductor"], k, mult_bad, add_bad, L, bk, arch_cache, weight_cache, cheb_cache[label], primes
        )
        hi = outward_float_hi(bound_iv.b)
        assert abs(hi - r["best_bound_hi"]) < 1e-9, f"Bound mismatch on {label} Sym^{2*k-1}"
        assert bound_iv.b <= mp.mpf(r["best_bound_hi"]), f"Non-outward upper bound on {label} Sym^{2*k-1}"
        assert int(math.floor(hi)) == r["int_upper_bound"]

        if r["gamma1_lower_bound"] > 0:
            gk = r["gamma1_kernel"]
            g_bound_iv, _ = eval_bound_iv(
                r["conductor"], k, mult_bad, add_bad, L, gk, arch_cache, weight_cache, cheb_cache[label], primes
            )
            g0 = r["gamma1_lower_bound"]
            c_iv = coeffs_to_iv(KERNELS[gk])
            L_iv = mp.iv.mpf(str(L))
            tau_iv = (mp.iv.mpf(g_bound_iv.b) - mp.iv.mpf(r["exact_rank"])) / 2
            g0_iv = mp.iv.mpf(f"{g0:.4f}")
            n_grid = 80
            dt = g0_iv / n_grid
            for i in range(n_grid):
                t_a = i * dt
                t_b = g0_iv if i == n_grid - 1 else (i + 1) * dt
                val = iv_fhat_ratio(mp.iv.mpf([t_a.a, t_b.b]), L_iv, c_iv)
                assert val.a > tau_iv.b, f"Zero-height check failed on {label} Sym^{2*k-1}"

    print(f"CHECK PASS: All {len(rows)} certified bounds and zero-height enclosures verified.")


def main():
    parser = argparse.ArgumentParser(description="Certified symmetric-power rank & zero-height factory.")
    parser.add_argument("--cert", type=str, default=None, help="Write JSON certificate to PATH.")
    parser.add_argument("--check", type=str, default=None, help="Verify existing JSON certificate at PATH.")
    args = parser.parse_args()
    if args.check:
        check_certificate(args.check)
    else:
        run_factory(args.cert)


if __name__ == "__main__":
    main()
