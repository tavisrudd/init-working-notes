#!/usr/bin/env python3
"""
Certified interval-arithmetic Weil/Mestre explicit-formula upper bounds on
ord_{s=(n+1)/2} L(Sym^n E, s) for odd n = 2k - 1 (k = 2: Sym^3; k = 3: Sym^5),
conditional on analytic continuation, functional equation, order <= 1, and GRH
from constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).

Checks:
1. Exact curve invariants (c4, disc) and minimal-model bad-prime reduction types
   for the three main BST curves (39a4, 312, 2793), plus additional curves
   (BST t=6 of conductor 105, 37a1 for Sym^3 and Sym^5, and 176c2 for Sym^5).
2. Exact integer point counts a_p(E) = p + 1 - #E(F_p) for all primes p <= P_max.
3. Rigorous interval-arithmetic (mpmath.iv, 40 dps) enclosures of the Weil/Mestre
   explicit-formula upper bound using the Odlyzko-Poitou/Mestre kernel
   f_L(x) = (1 - |x|/L) cos(pi |x|/L) + (1/pi) sin(pi |x|/L) on [-L, L],
   whose Fourier transform f_hat_L(t) = 8 pi^2 L cos(L t / 2)^2 / (pi^2 - (L t)^2)^2 >= 0.
4. Supports --check mode to verify a saved JSON certificate in < 1 second.
"""

import argparse
import json
import math
import sys
from pathlib import Path
import numpy as np
import mpmath as mp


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
    """Exact integer computation of a_p(E) = p + 1 - #E(F_p) on the given model."""
    a1, a2, a3, a4, a6 = a_invs
    b2, b4, b6, c4, disc = curve_invariants(a_invs)
    aps = {}
    for p in primes:
        if p == 2:
            cnt = 1  # point at infinity
            for x in range(2):
                for y in range(2):
                    if (y * y + a1 * x * y + a3 * y - (x**3 + a2 * x * x + a4 * x + a6)) % 2 == 0:
                        cnt += 1
            aps[p] = p + 1 - cnt
        else:
            xs = np.arange(p, dtype=np.int64)
            rhs = (4 * xs**3 + b2 * xs**2 + 2 * b4 * xs + b6) % p
            leg = np.full(p, -1, dtype=np.int64)
            leg[0] = 0
            sq = (xs * xs) % p
            leg[sq[1:]] = 1
            aps[p] = -int(np.sum(leg[rhs]))
    return aps, c4, disc


def iv_f_mestre(x_iv, L_iv):
    """Interval enclosure of f_L(x) for x_iv subset [0, L]."""
    u = x_iv / L_iv
    pi_iv = mp.iv.pi
    return (1 - u) * mp.iv.cos(pi_iv * u) + mp.iv.sin(pi_iv * u) / pi_iv


def iv_archimedean_term(L, k, n_sub=400):
    """
    Rigorous interval enclosure of:
      2 * sum_{a=1}^k ( int_0^L (e^{-x}/x - e^{-a x}/(1 - e^{-x}) f_L(x)) dx + int_L^inf e^{-x}/x dx ).
    Uses direct interval Riemann enclosure on [x_j, x_{j+1}] for j >= 1,
    explicit Taylor-remainder enclosure on [0, delta], and 0 <= E_1(L) <= e^{-L}/L.
    """
    mp.iv.dps = 40
    L_iv = mp.iv.mpf(str(L))
    delta = L_iv / n_sub
    pi_iv = mp.iv.pi

    # On [0, delta]:
    # Write g_a(x) = e^{-x}/x - e^{-a x}/(1 - e^{-x}) * f_L(x)
    # = [ (e^{-x}(1 - e^{-x}) - x e^{-a x}) / (x(1 - e^{-x})) ] + [ e^{-a x}/(1 - e^{-x}) * (1 - f_L(x)) ].
    # Part 1: h_a(x) = (e^{-x}(1 - e^{-x}) - x e^{-a x}) / (x(1 - e^{-x}))
    # Note e^{-x}/x - e^{-ax}/(1-e^{-x}) = (e^{-x} - 1 + 1)/x - e^{-ax}/(1-e^{-x}).
    # Even simpler: 1/(1 - e^{-x}) = 1/x + 1/2 + x/12 + R(x) where for x in [0, delta] (delta <= 0.1),
    # 0 <= 1/(1 - e^{-x}) - 1/x - 1/2 <= x/12 (since B_2/2 = 1/12 and alternating Bernoulli tail!).
    # Wait: even more directly, e^{-x}/x - e^{-ax}/(1-e^{-x})
    # = (e^{-x} - e^{-ax})/x - e^{-ax} * (1/(1 - e^{-x}) - 1/x).
    # For x in [0, delta]:
    #   (e^{-x} - e^{-ax})/x = e^{-x} * (1 - e^{-(a-1)x})/x in e^{-[0,delta]} * (a-1) * [e^{-(a-1)delta}, 1]
    #   1/(1 - e^{-x}) - 1/x in [1/2, 1/2 + delta/12]  (exact since t/(e^t - 1) = 1 - t/2 + t^2/12 - ...)
    #   1 - f_L(x): since f_L(0)=1, f_L'(0)=0, f_L''(x) = -(pi^2/L^2)(1 - x/L)cos(pi x/L) + (pi/L^2)sin(pi x/L)
    #   For x in [0, delta] with delta < L/4, |f_L''(x)| <= (pi^2 + pi)/L^2,
    #   so 0 <= 1 - f_L(x) <= (pi^2 + pi)/(2 L^2) * x^2,
    #   and e^{-ax}/(1 - e^{-x}) * (1 - f_L(x)) in [0, (1/x + 1) * (pi^2+pi)/(2 L^2) * x^2] subset [0, (1 + delta)*(pi^2+pi)/(2 L^2) * delta].
    # Check that delta < L/4 and delta < 1:
    assert float(delta.b) < min(0.25, L / 4.0)

    x0 = mp.iv.mpf([0, delta.b])
    tail_e1 = mp.iv.mpf([0, (mp.iv.exp(-L_iv) / L_iv).b])

    total = mp.iv.mpf(0)
    for a in range(1, k + 1):
        # Enclosure on [0, delta]
        term1 = mp.iv.exp(-x0) * (a - 1) * mp.iv.mpf([mp.iv.exp(-(a - 1) * delta).a, 1])
        bernoulli_shift = mp.iv.mpf([mp.iv.mpf("0.5").a, (mp.iv.mpf("0.5") + delta / 12).b])
        term2 = mp.iv.exp(-a * x0) * bernoulli_shift
        # 1 - f_L(x) >= 0 on [0, L] (check: f_L(x) <= 1 since f_L(0)=1 and f_L'(x) = -(pi/L)(1 - x/L)sin(pi x/L) <= 0 on [0, L]!)
        # Wait: f_L'(x) = -(1/L)cos(pi x/L) - (pi/L)(1 - x/L)sin(pi x/L) + (1/L)cos(pi x/L) = -(pi/L)(1 - x/L)sin(pi x/L) <= 0!
        # So f_L is strictly decreasing on [0, L], hence 0 <= 1 - f_L(x) <= ((pi^2+pi)/(2 L^2)) x^2!
        c2 = (pi_iv**2 + pi_iv) / (2 * L_iv**2)
        term3 = mp.iv.mpf([0, ((1 + delta) * c2 * delta).b])
        ig0 = term1 - term2 + term3
        sub_sum = delta * ig0

        # Direct interval Riemann sum on [j*delta, (j+1)*delta] for j = 1 .. n_sub-1
        # Avoid 1/x - 1/x dependency blowup for x <= 1 by rewriting:
        # e^{-x}/x - e^{-a x}/(1 - e^{-x}) f_L(x)
        #   = e^{-x}*(1 - e^{-(a-1)x})/x - e^{-a x}*(1/(1-e^{-x}) - 1/x) + e^{-a x}/(1-e^{-x})*(1 - f_L(x))
        # where 1/(1 - e^{-x}) - 1/x = 1/2 + x/12 - x^3/720 + ... lies in [1/2, 1/2 + x/12] for x > 0!
        # Wait: let's check monotonicity of g(x) = 1/(1 - e^{-x}) - 1/x = 1/2 + sum_{n>=1} 2x / (x^2 + (2 pi n)^2):
        # For x > 0, g(x) is strictly increasing! So on [x_lo, x_hi], g(x) in [g(x_lo), g(x_hi)]!
        # Likewise h_a(x) = (1 - e^{-(a-1)x})/x is strictly decreasing for a >= 1 (0 for a=1), so on [x_lo, x_hi] it lies in [h_a(x_hi), h_a(x_lo)]!
        for j in range(1, n_sub):
            x_lo = j * delta
            x_hi = L_iv if j == n_sub - 1 else (j + 1) * delta
            xj = mp.iv.mpf([x_lo.a, x_hi.b])
            fx = iv_f_mestre(xj, L_iv)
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
                # 1 - f_L(x) is strictly increasing on [0, L], so on [x_lo, x_hi] evaluate at endpoints
                f_at_lo = iv_f_mestre(x_lo, L_iv)
                f_at_hi = iv_f_mestre(x_hi, L_iv)
                one_minus_f = mp.iv.mpf([(1 - f_at_lo).a, (1 - f_at_hi).b])
                t3 = mp.iv.exp(-a * xj) / (1 - mp.iv.exp(-xj)) * one_minus_f
                ig = t1 - t2 + t3
            else:
                ig = mp.iv.exp(-xj) / xj - mp.iv.exp(-a * xj) / (1 - mp.iv.exp(-xj)) * fx
            sub_sum += delta * ig

        total += 2 * (sub_sum + tail_e1)
    return total


def certify_curve(name, a_invs, k, Nsym, mult_bad_expected, add_bad, L, primes, aps=None):
    mp.iv.dps = 40
    n = 2 * k - 1
    if aps is None:
        aps, c4, disc = compute_ap_exact(a_invs, primes)
    else:
        _, _, _, c4, disc = curve_invariants(a_invs)

    # Verify bad-prime signs match minimal model point counts
    for p, expected_ap in mult_bad_expected.items():
        assert aps[p] == expected_ap, f"{name} p={p}: got a_p={aps[p]}, expected {expected_ap}"
    for p in add_bad:
        assert aps[p] == 0, f"{name} additive p={p}: got a_p={aps[p]}, expected 0"

    L_iv = mp.iv.mpf(str(L))
    pi_iv = mp.iv.pi
    N_iv = mp.iv.mpf(Nsym)

    c_arch = mp.iv.log(N_iv) - 2 * k * mp.iv.log(2 * pi_iv) + iv_archimedean_term(L, k)

    # Interval prime sum
    prime_sum = mp.iv.mpf(0)
    p_cut = int(math.floor(math.exp(L)))
    for p in primes:
        if p > p_cut:
            break
        p_iv = mp.iv.mpf(p)
        lp = mp.iv.log(p_iv)
        if lp.a >= L_iv.b:
            break
        if p in add_bad:
            continue
        elif p in mult_bad_expected:
            ap_bad = mult_bad_expected[p]
            m = 1
            while m * float(lp.a) < L:
                ml = m * lp
                if ml.a >= L_iv.b:
                    break
                # If ml straddles L, clamp to [ml.a, L] for f_mestre (f_mestre >= 0 and decreasing)
                ml_clamped = mp.iv.mpf([ml.a, min(ml.b, L_iv.b)])
                c_pm = mp.iv.mpf(ap_bad**m) * (p_iv ** (-mp.iv.mpf(n * m) / 2))
                prime_sum += 2 * c_pm * lp / (p_iv ** (mp.iv.mpf(m) / 2)) * iv_f_mestre(ml_clamped, L_iv)
                m += 1
        else:
            # Good prime: unitary eigenvalues e^{i*(2j-1)*theta}, cos(theta) = a_p / (2*sqrt(p)).
            # Compute cos(r*theta) = T_r(cos_th) via exact Chebyshev recurrence in interval arithmetic!
            cos_th = mp.iv.mpf(aps[p]) / (2 * mp.iv.sqrt(p_iv))
            cos_th = mp.iv.mpf([max(cos_th.a, mp.mpf(-1)), min(cos_th.b, mp.mpf(1))])
            max_m = int(math.floor(L / math.log(p)))
            max_r = (2 * k - 1) * max_m
            T = [mp.iv.mpf(1), cos_th]
            for _ in range(2, max_r + 1):
                T.append(2 * cos_th * T[-1] - T[-2])
            m = 1
            while m * float(lp.a) < L:
                ml = m * lp
                if ml.a >= L_iv.b:
                    break
                ml_clamped = mp.iv.mpf([ml.a, min(ml.b, L_iv.b)])
                c_pm = mp.iv.mpf(0)
                for j in range(1, k + 1):
                    c_pm += 2 * T[(2 * j - 1) * m]
                prime_sum += 2 * c_pm * lp / (p_iv ** (mp.iv.mpf(m) / 2)) * iv_f_mestre(ml_clamped, L_iv)
                m += 1

    rhs = c_arch - prime_sum
    fhat0 = 8 * L_iv / (pi_iv**2)
    bound_iv = rhs / fhat0
    return {
        "name": name,
        "a_invs": a_invs,
        "sym_power": n,
        "conductor": Nsym,
        "c4": c4,
        "disc": disc,
        "L": L,
        "P_cut": p_cut,
        "bound_lo": float(bound_iv.a),
        "bound_hi": float(bound_iv.b),
        "int_upper_bound": int(math.floor(float(bound_iv.b))),
    }


CASES = [
    # Main three BST curves
    ("39a4 (t=5/2)",   [1, 1, 0, 1, 0],       2, 3**3 * 13**3,         {3: -1, 13: 1},        set(), [4.0, 6.0, 9.0]),
    ("312 (t=4/3)",    [0, 1, 0, 8, -448],    2, 2**6 * 3**3 * 13**3,  {3: 1, 13: 1},         {2},   [4.0, 6.0, 9.0]),
    ("2793 (t=2)",     [1, 1, 0, 416, -9617], 2, 3**3 * 7**4 * 19**3,  {3: -1, 19: 1},        {7},   [8.0, 9.0]),
    # Additional BST curve t=6 and Sym^3 / Sym^5 benchmarks on 37a1 and 176c2
    ("BST t=6 (105)",  [1, 0, 1, 17, -37],    2, 105**3,               {3: 1, 5: 1, 7: 1},    set(), [4.0, 8.0]),
    ("37a1 (Sym^3)",   [0, 0, 1, -1, 0],      2, 37**3,                {37: -1},              set(), [4.0, 8.0]),
    ("37a1 (Sym^5)",   [0, 0, 1, -1, 0],      3, 37**5,                {37: -1},              set(), [6.0, 9.0]),
    ("176c2 (Sym^5)",  [0, -1, 0, -77, 289],  3, (2**12) * (11**5),    {11: 1},               {2},   [6.0, 9.0]),
]


def main():
    parser = argparse.ArgumentParser(description="Certified interval-arithmetic explicit-formula bounds for Sym^{2k-1} E.")
    parser.add_argument("--cert", type=str, default=None, help="Path to write JSON certificate.")
    parser.add_argument("--check", type=str, default=None, help="Verify an existing JSON certificate (fast check at minimal certifying L).")
    args = parser.parse_args()

    if args.check:
        cert = json.loads(Path(args.check).read_text())
        # Re-verify the smallest certifying L for each curve in cert
        by_curve = {}
        for row in cert["results"]:
            key = (row["name"], row["sym_power"])
            if key not in by_curve or row["L"] < by_curve[key]["L"]:
                by_curve[key] = row
        # Need primes up to max P_cut among minimal certifying Ls
        max_p = max(r["P_cut"] for r in by_curve.values())
        primes = primes_up_to(max_p)
        case_map = {(c[0], 2 * c[2] - 1): c for c in CASES}
        for key, saved in by_curve.items():
            name, a_invs, k, Nsym, mult_bad, add_bad, _ = case_map[key]
            recomp = certify_curve(name, a_invs, k, Nsym, mult_bad, add_bad, saved["L"], primes)
            assert abs(recomp["bound_hi"] - saved["bound_hi"]) < 1e-9, f"Mismatch on {key}"
            assert recomp["int_upper_bound"] == saved["int_upper_bound"], f"Int bound mismatch on {key}"
            print(f"CHECK PASS: {name:16s} Sym^{2*k-1} L={saved['L']:3.1f} (P<={saved['P_cut']:4d}) -> [{recomp['bound_lo']:.6f}, {recomp['bound_hi']:.6f}] => ord <= {recomp['int_upper_bound']}")
        print("ALL CERTIFICATE CHECKS PASSED.")
        return

    max_L = max(max(c[6]) for c in CASES)
    primes = primes_up_to(int(math.ceil(math.exp(max_L))) + 10)
    results = []
    for name, a_invs, k, Nsym, mult_bad, add_bad, Ls in CASES:
        aps, c4, disc = compute_ap_exact(a_invs, primes)
        for L in Ls:
            res = certify_curve(name, a_invs, k, Nsym, mult_bad, add_bad, L, primes, aps=aps)
            results.append(res)
            print(
                f"{res['name']:16s} | Sym^{res['sym_power']} | N={res['conductor']:10d} | "
                f"L={res['L']:3.1f} (P<={res['P_cut']:4d}) | "
                f"bound in [{res['bound_lo']:.6f}, {res['bound_hi']:.6f}] => ord <= {res['int_upper_bound']}"
            )

    if args.cert:
        out = {
            "gln_commit": "2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474",
            "kernel": "Odlyzko-Poitou/Mestre f_L(x) = (1 - |x|/L) cos(pi |x|/L) + (1/pi) sin(pi |x|/L)",
            "results": results,
        }
        Path(args.cert).write_text(json.dumps(out, indent=2) + "\n")
        print(f"Wrote certificate to {args.cert}")


if __name__ == "__main__":
    main()
