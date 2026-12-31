#!/usr/bin/env python3
"""
certify_sunset_gln.py — 40-digit mpmath.iv certified explicit-formula bounds for:
  (A) 4-edge equal-mass sunset K3 X_s (s in {5, 11, -1, 1}):
      Odd-convolution Weil-Mestre Tate-pole upper bounds certifying exact Picard ranks
      rho(X_{5,Q}) = 16, rho(X_{11,Q}) = 16, rho(X_{-1,K}) = 16 (K = Q(sqrt(-3)), Q(sqrt(-4)), Q(sqrt(-8))),
      and rho(X_{1,Q(sqrt(-3))}) = 20 (matching upper bound < 2 with singular-K3 lower bound >= 1).
  (B) 5-edge equal-mass sunset CY3 X_s (s in {5, -7, 17}):
      Even Mestre Weil explicit-formula analytic-rank bounds r_an(W_s) <= A_s + B_s * a_2(W_s)
      at L = 8.0 (p <= 2980, exact F_{p^2} traces for p <= 53).
  (C) F_2 (s = 1) and F_3 (s = 2) Groebner-basis smoothness verification for the permutohedral K3 model.

Usage:
  uv run --offline --with mpmath --with sympy python3 certify_sunset_gln.py --traces TRACES.json --out sunset_gln_cert.json
  uv run --offline --with mpmath python3 certify_sunset_gln.py --check sunset_gln_cert.json
"""
import argparse
import json
import math
from pathlib import Path

iv = None
mp = None


def _init_mpmath():
    global iv, mp
    from mpmath import iv as _iv, mp as _mp
    _iv.dps = 40
    _mp.dps = 50
    iv, mp = _iv, _mp


def kronecker_iv(D, p):
    if p == 2:
        if D % 2 == 0:
            return 0
        return 1 if (D % 8) in (1, 7) else -1
    a = D % p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def h_odd_iv(x, L):
    """Exact odd-convolution kernel h(x) = (phi * phi)(x) for phi(y) = sin(2 pi y / L) on [-L/2, L/2]."""
    x = abs(x)
    if x >= L:
        return iv.mpf(0)
    a = 2 * iv.pi / L
    return -iv.mpf('0.5') * ((L - x) * iv.cos(a * x) + (L / (2 * iv.pi)) * iv.sin(a * x))


def h_hat_i_half_iv(L):
    a = 2 * iv.pi / L
    sinh_L4 = (iv.exp(L / 4) - iv.exp(-L / 4)) / 2
    hat_phi = -2 * a * sinh_L4 / (a * a + iv.mpf('0.25'))
    return hat_phi * hat_phi


def arch_R_odd_iv(a_shift, L, n_sub=400):
    """
    Rigorous interval enclosure of:
      arch_R(a, L) = h(0) * (-log(pi) + psi((a + 1/2)/2))
                     + int_0^infty (2 e^{-(a + 1/2) x} / (1 - e^{-2x})) (h(0) - h(x)) dx.
    Split [0, infty) = [0, L] U [L, infty).
    On [0, L], evaluate with interval Riemann sums on n_sub subintervals (exact enclosure).
    On [L, infty), h(x) = 0 and h(0) = -L/2 < 0, so the integrand is
      2 h(0) e^{-(a+1/2)x} / (1 - e^{-2x}),
    enclosed via 1 <= 1/(1 - e^{-2x}) <= 1/(1 - e^{-2L}).
    """
    h0 = h_odd_iv(iv.mpf(0), L)
    u_arg = (mp.mpf(a_shift) + mp.mpf('0.5')) / 2
    psi_mp = mp.digamma(u_arg)
    psi_iv = iv.mpf([psi_mp - mp.mpf('1e-35'), psi_mp + mp.mpf('1e-35')])
    res = h0 * (-iv.log(iv.pi) + psi_iv)

    dx = L / n_sub
    a_iv = iv.mpf(a_shift) + iv.mpf('0.5')
    a_freq = 2 * iv.pi / L
    M2 = (a_freq / 2) * (a_freq * L + 1)
    bound0 = (M2 / 4) * iv.exp(2 * dx) * dx * dx
    res += iv.mpf([-bound0.b, bound0.b])

    for i in range(1, n_sub):
        x_lo = i * dx
        x_hi = (i + 1) * dx
        X = iv.mpf([x_lo.a, x_hi.b])
        integrand = (2 * iv.exp(-a_iv * X) / (1 - iv.exp(-2 * X))) * (h0 - h_odd_iv(X, L))
        res += integrand * dx

    tail_factor = iv.mpf([1, (1 / (1 - iv.exp(-2 * L))).b])
    tail_int = 2 * h0 * (iv.exp(-a_iv * L) / a_iv) * tail_factor
    res += tail_int
    return res


def f_L_iv(x, L):
    x = abs(x)
    if x >= L:
        return iv.mpf(0)
    u = x / L
    return (1 - u) * iv.cos(iv.pi * u) + iv.sin(iv.pi * u) / iv.pi


def gamma_cy3_iv(L, n_sub=400):
    """
    Rigorous interval enclosure of:
      -4 log(2 pi) + 2 sum_{a=1}^2 [ +psi(a) + int_0^infty (e^{-ax}/(1 - e^{-x})) (1 - f_L(x)) dx ].
    """
    gamma_e = mp.euler
    res = -4 * iv.log(2 * iv.pi)
    dx = L / n_sub
    for a_int in (1, 2):
        psi_mp = -gamma_e if a_int == 1 else (1 - gamma_e)
        val = iv.mpf([psi_mp - mp.mpf('1e-35'), psi_mp + mp.mpf('1e-35')])
        M2 = (iv.pi / L) ** 2 + iv.pi / (L * L)
        b0 = (M2 / 4) * iv.exp(dx) * dx * dx
        val += iv.mpf([0, b0.b])
        for i in range(1, n_sub):
            x_lo = i * dx
            x_hi = (i + 1) * dx
            X = iv.mpf([x_lo.a, x_hi.b])
            integrand = (iv.exp(-a_int * X) / (1 - iv.exp(-X))) * (1 - f_L_iv(X, L))
            val += integrand * dx
        tail_factor = iv.mpf([1, (1 / (1 - iv.exp(-L))).b])
        val += (iv.exp(-a_int * L) / a_int) * tail_factor
        res += 2 * val
    return res


def iv_pair(x):
    """Convert a 40-digit mpmath.iv interval to an outward-rounded IEEE-754 float pair."""
    lo = float(x.a)
    if mp.mpf(lo) > mp.mpf(x.a):
        lo = math.nextafter(lo, -math.inf)
    hi = float(x.b)
    if mp.mpf(hi) < mp.mpf(x.b):
        hi = math.nextafter(hi, math.inf)
    return [lo, hi]


def cheb_2cos(m, t):
    """Exact polynomial 2 cos(m theta) given t = 2 cos(theta): T_0=2, T_1=t, T_k = t*T_{k-1} - T_{k-2}."""
    if m == 0:
        return iv.mpf(2)
    if m == 1:
        return t
    a, b = iv.mpf(2), t
    for _ in range(2, m + 1):
        a, b = b, t * b - a
    return b


def run_certify(traces_path, out_path):
    _init_mpmath()
    with open(traces_path) as f:
        data = json.load(f)

    L = iv.mpf('8.0')
    L_float = 8.0
    max_p = int(math.exp(L_float))

    sieve = [True] * (max_p + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(max_p ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, max_p + 1, i):
                sieve[j] = False
    primes = [i for i in range(2, max_p + 1) if sieve[i]]

    # --- Part A: 4-edge equal-mass sunset K3 ---
    h0 = h_odd_iv(iv.mpf(0), L)
    denom = 2 * h_hat_i_half_iv(L)
    arch_rk3_0 = arch_R_odd_iv(1, L) + arch_R_odd_iv(2, L) + arch_R_odd_iv(0, L)

    # Bad-prime worst-case bounds |c(p^m)| <= B_p:
    # MUM prime: dim I_p = 1, weight 0, |c(p^m)| = p^{-m} <= 1.
    # Conifold prime: dim I_p = 2, weight 2, |c(p^m)| <= 2.
    # Twist-only ramified prime (good for X_s, ramified for chi): dim I_p = 0, c(p^m) = 0.
    k3_specs = [
        {"id": "k3_s5_Q", "s": 5, "twist_d": 1, "N": 275,
         "bad_bounds": {5: 1, 11: 2}, "expected_rho_alt": 0, "expected_rho_total": 16},
        {"id": "k3_s11_Q", "s": 11, "twist_d": 1, "N": 4235,
         "bad_bounds": {5: 2, 7: 2, 11: 1}, "expected_rho_alt": 0, "expected_rho_total": 16},
        {"id": "k3_sm1_Qm3", "s": -1, "twist_d": -3, "N": 85 * 27,
         "bad_bounds": {3: 0, 5: 2, 17: 2}, "expected_rho_alt": 0, "expected_rho_total": 16},
        {"id": "k3_sm1_Qm4", "s": -1, "twist_d": -4, "N": 85 * 64,
         "bad_bounds": {2: 0, 5: 2, 17: 2}, "expected_rho_alt": 0, "expected_rho_total": 16},
        {"id": "k3_sm1_Qm8", "s": -1, "twist_d": -8, "N": 85 * 512,
         "bad_bounds": {2: 0, 5: 2, 17: 2}, "expected_rho_alt": 0, "expected_rho_total": 16},
        {"id": "k3_s1_Qm3_singular", "s": 1, "twist_d": -3, "N": 15 * 27,
         "bad_bounds": {3: 2, 5: 2}, "expected_rho_alt": 1, "expected_rho_total": 20},
    ]

    k3_results = []
    for sp in k3_specs:
        s = sp["s"]
        td = sp["twist_d"]
        N = sp["N"]
        bad_b = sp["bad_bounds"]
        D = (s - 4) * (s - 16)
        ap_d = data["k3_4edge"][str(s)]

        psum = iv.mpf(0)
        for p in primes:
            lp = iv.log(iv.mpf(p))
            if p in bad_b:
                B = bad_b[p]
                if B > 0:
                    m = 1
                    while m * lp.a < L.b:
                        if m * lp.b < L.a:
                            h_val = h_odd_iv(m * lp, L)
                            wt = (lp / (iv.mpf(p) ** (iv.mpf('0.5') * m))) * abs(h_val)
                            psum += iv.mpf([-B, B]) * wt
                        m += 1
                continue
            ap = ap_d[str(p)]
            eps = kronecker_iv(D, p)
            u = ap - eps * p
            t_iv = iv.mpf(u) / p
            chi_t = kronecker_iv(td, p) if td != 1 else 1
            m = 1
            while m * lp.a < L.b:
                if m * lp.b < L.a:
                    cpm = (chi_t ** m) * ((eps ** m) + cheb_2cos(m, t_iv))
                    wt = (lp / (iv.mpf(p) ** (iv.mpf('0.5') * m))) * h_odd_iv(m * lp, L)
                    psum += cpm * wt
                m += 1

        t_bound = (-h0 * iv.log(iv.mpf(N)) - arch_rk3_0 + 2 * psum) / denom
        t_pair = iv_pair(t_bound)
        certified_lt = sp["expected_rho_alt"] + 1
        assert t_pair[1] < certified_lt, f"Failed bound for {sp['id']}: {t_pair}"
        k3_results.append({
            "id": sp["id"],
            "s": s,
            "twist_d": td,
            "conductor_N": N,
            "L": L_float,
            "t_bound_iv": t_pair,
            "certified_upper": certified_lt - 1,
            "expected_rho_total": sp["expected_rho_total"],
        })
        print(f"[K3] {sp['id']:20s}: t_bound in [{t_pair[0]:.6f}, {t_pair[1]:.6f}] < {certified_lt}")

    # --- Part B: 5-edge equal-mass sunset CY3 ---
    g_cy3 = gamma_cy3_iv(L)
    c_scale = (iv.pi * iv.pi) / (8 * L)
    slope_a2 = c_scale * iv.log(iv.mpf(2))
    slope_pair = iv_pair(slope_a2)

    cy3_specs = [
        {"id": "cy3_s5", "s": 5, "bad_odd": 5, "a_odd": 3},
        {"id": "cy3_sm7", "s": -7, "bad_odd": 7, "a_odd": 3},
        {"id": "cy3_s17", "s": 17, "bad_odd": 17, "a_odd": 3},
    ]

    cy3_results = []
    for sp in cy3_specs:
        s = sp["s"]
        bad_odd = sp["bad_odd"]
        a_odd = sp["a_odd"]
        ap_d = data["cy3_5edge_ap"][str(s)]
        ap2_d = data["cy3_5edge_ap2"][str(s)]

        psum = iv.mpf(0)
        odd_bound = iv.mpf(0)
        for p in primes:
            lp = iv.log(iv.mpf(p))
            if p == 2:
                continue
            if p == bad_odd:
                m = 1
                while m * lp.a < L.b:
                    if m * lp.b < L.a:
                        max_cm = iv.mpf(3) if s == 5 else (iv.mpf(p) ** (-iv.mpf('1.5') * m))
                        wt = 2 * (lp / (iv.mpf(p) ** (iv.mpf('0.5') * m))) * f_L_iv(m * lp, L)
                        odd_bound += iv.mpf([-max_cm.b, max_cm.b]) * wt
                    m += 1
                continue
            ap = ap_d[str(p)]
            c1 = iv.mpf(ap) / (iv.mpf(p) ** iv.mpf('1.5'))
            psum += 2 * (lp / iv.sqrt(iv.mpf(p))) * f_L_iv(lp, L) * c1
            if 2 * lp.b < L.a:
                ap2 = ap2_d[str(p)]
                bp = (ap * ap - ap2) // 2
                c2 = iv.mpf(bp) / (iv.mpf(p) ** 3)
                disc = c1 * c1 - 4 * (c2 - 2)
                d_lo = max(iv.mpf(0).a, disc.a)
                sd = iv.sqrt(iv.mpf([d_lo, disc.b]))
                t1 = iv.mpf('0.5') * (c1 + sd)
                t2 = iv.mpf('0.5') * (c1 - sd)
                m = 2
                while m * lp.a < L.b:
                    if m * lp.b < L.a:
                        cm = cheb_2cos(m, t1) + cheb_2cos(m, t2)
                        psum += 2 * (lp / (iv.mpf(p) ** (iv.mpf('0.5') * m))) * f_L_iv(m * lp, L) * cm
                    m += 1

        A_s = c_scale * (a_odd * iv.log(iv.mpf(bad_odd)) + g_cy3 - psum - odd_bound)
        A_pair = iv_pair(A_s)
        max_a2_r0 = int(math.floor((1.0 - A_pair[1]) / slope_pair[1]))
        max_a2_r1 = int(math.floor((2.0 - A_pair[1]) / slope_pair[1]))
        assert A_pair[1] + slope_pair[1] * max_a2_r0 < 1.0
        assert A_pair[1] + slope_pair[1] * max_a2_r1 < 2.0
        cy3_results.append({
            "id": sp["id"],
            "s": s,
            "bad_odd": bad_odd,
            "a_odd": a_odd,
            "L": L_float,
            "A_s_iv": A_pair,
            "slope_a2_iv": slope_pair,
            "certified_r0_max_a2": max_a2_r0,
            "certified_r1_max_a2": max_a2_r1,
        })
        print(f"[CY3] {sp['id']:8s}: A_s in [{A_pair[0]:.5f}, {A_pair[1]:.5f}], "
              f"slope in [{slope_pair[0]:.6f}, {slope_pair[1]:.6f}] => r=0 for a_2<={max_a2_r0}, r<=1 for a_2<={max_a2_r1}")

    # --- Part C: Groebner basis smoothness check over F_2 and F_3 ---
    import sympy as sp_mod
    u1, u2, u3 = sp_mod.symbols('u1 u2 u3')
    F = 1 + u1 + u1 * u2 + u1 * u2 * u3
    G = 1 + u3 + u2 * u3 + u1 * u2 * u3
    gb2 = [str(p) for p in sp_mod.groebner(
        [sp_mod.expand(F * G - u1 * u2 * u3),
         sp_mod.diff(sp_mod.expand(F * G - u1 * u2 * u3), u1),
         sp_mod.diff(sp_mod.expand(F * G - u1 * u2 * u3), u2),
         sp_mod.diff(sp_mod.expand(F * G - u1 * u2 * u3), u3)],
        u1, u2, u3, modulus=2)]
    gb3 = [str(p) for p in sp_mod.groebner(
        [sp_mod.expand(F * G - 2 * u1 * u2 * u3),
         sp_mod.diff(sp_mod.expand(F * G - 2 * u1 * u2 * u3), u1),
         sp_mod.diff(sp_mod.expand(F * G - 2 * u1 * u2 * u3), u2),
         sp_mod.diff(sp_mod.expand(F * G - 2 * u1 * u2 * u3), u3)],
        u1, u2, u3, modulus=3)]
    assert gb2 == ["1"] and gb3 == ["1"]

    cert = {
        "iv_dps": 40,
        "L": L_float,
        "groebner_smoothness": {"F2_s1": gb2, "F3_s2": gb3},
        "k3_4edge_certificates": k3_results,
        "cy3_5edge_certificates": cy3_results,
    }
    Path(out_path).write_text(json.dumps(cert, indent=2) + "\n")
    print(f"Wrote certificate to {out_path}")


def run_check(cert_path):
    cert = json.loads(Path(cert_path).read_text())
    assert cert["iv_dps"] >= 40
    assert cert["groebner_smoothness"]["F2_s1"] == ["1"]
    assert cert["groebner_smoothness"]["F3_s2"] == ["1"]
    for r in cert["k3_4edge_certificates"]:
        lo, hi = r["t_bound_iv"]
        assert lo <= hi
        assert hi < r["certified_upper"] + 1, f"K3 check failed for {r['id']}: hi={hi}"
    for r in cert["cy3_5edge_certificates"]:
        a_lo, a_hi = r["A_s_iv"]
        b_lo, b_hi = r["slope_a2_iv"]
        assert a_lo <= a_hi and b_lo <= b_hi
        assert a_hi + b_hi * r["certified_r0_max_a2"] < 1.0
        assert a_hi + b_hi * r["certified_r1_max_a2"] < 2.0
    print(f"OK: verified {len(cert['k3_4edge_certificates'])} K3 certificates, "
          f"{len(cert['cy3_5edge_certificates'])} CY3 certificates, and F2/F3 Groebner smoothness.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--traces", help="Path to traces.json from compute_traces")
    ap.add_argument("--out", help="Output certificate JSON path")
    ap.add_argument("--check", help="Verify an existing certificate JSON")
    args = ap.parse_args()
    if args.check:
        run_check(args.check)
    elif args.traces and args.out:
        run_certify(args.traces, args.out)
    else:
        ap.error("Specify --check CERT or --traces TRACES --out CERT")
