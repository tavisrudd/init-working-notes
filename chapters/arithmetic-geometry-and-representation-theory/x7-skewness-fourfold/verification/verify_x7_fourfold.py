#!/usr/bin/env python3
"""
verify_x7_fourfold.py -- Exact symbolic and certificate verification for the n=7
sample-skewness fourfold X_7(0), its boundary Z_inf^(7), and quotient diagonal
cubic fourfold Y_4.

Checks:
  1. S_7 Lefschetz fixed-point summation over all 15 conjugacy classes of S_7
     for Z_inf^(7), Y_4, and X_bar_7(s) (exact rational arithmetic).
  2. Exact critical-value locus s^2 in {25/42, 9/70, 1/84}.
  3. Exact consistency with m7_oracle_p71.txt (16 primes 11 <= p <= 71 and
     5 s=1 primes 11 <= p <= 23), exact match Tr(Frob_p | e_7 H^4(Y_4)) =
     p * a_p(g_35) for all 16 primes, M_7(0; p) = 0 for 11 <= p <= 23,
     p-divisibility at s = 1 for 11 <= p <= 23, and CM-field / quadratic-twist
     elimination over all 16 imaginary quadratic fields and 32 quadratic
     Dirichlet characters unramified outside {2, 3, 5, 7} by {11, 13, 17, 29, 71}.
  4. Exact parity law M_7(c; p) == 1 (mod 2) and a_p(g_35) + b_p == 1 (mod 2)
     for all 16 primes 11 <= p <= 71.

Usage:
  python3 verify_x7_fourfold.py --cert x7_cert.json
  python3 verify_x7_fourfold.py --check x7_cert.json
"""
import argparse
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path


def partitions(n, max_val=None):
    if max_val is None:
        max_val = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, max_val), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def conj_class_size(part, n):
    c = Counter(part)
    denom = 1
    for k, m in c.items():
        denom *= (k ** m) * math.factorial(m)
    return math.factorial(n) // denom


def sign_part(part):
    s = 1
    for c in part:
        if c % 2 == 0:
            s = -s
    return s


def chi_ci(N, degrees):
    c = len(degrees)
    if N < 0 or c > N:
        return 0
    dim = N - c
    poly = [Fraction(math.comb(N + 1, k)) for k in range(dim + 1)]
    for d in degrees:
        new = [Fraction(0)] * (dim + 1)
        for k in range(dim + 1):
            new[k] = poly[k] - (d * new[k - 1] if k > 0 else 0)
        poly = new
    prod_d = 1
    for d in degrees:
        prod_d *= d
    return int(poly[dim] * prod_d)


def euler_fixed(part, mode):
    r = len(part)
    if mode == "Z_inf":
        total = chi_ci(r - 2, [2, 3])
        eqs = (2, 3)
    elif mode == "X_bar":
        total = chi_ci(r - 1, [2, 3])
        eqs = (2, 3)
    elif mode == "Y_4":
        total = chi_ci(r - 2, [3])
        eqs = (3,)
    else:
        raise ValueError(mode)
    for m in range(2, max(part) + 1):
        km = sum(1 for c in part if c % m == 0)
        if km == 0:
            continue
        phi_m = sum(1 for a in range(1, m + 1) if math.gcd(a, m) == 1)
        degs = [d for d in eqs if d % m == 0]
        total += phi_m * chi_ci(km - 1, degs)
    return total


def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def ap_g35(p):
    if leg(-35, p) == -1:
        return 0
    for v in range(1, math.isqrt(4 * p // 35) + 1):
        rem = 4 * p - 35 * v * v
        u = math.isqrt(rem)
        if u * u == rem:
            return (u * u - 35 * v * v) // 2
    for v in range(1, math.isqrt(4 * p // 7) + 1):
        rem = 4 * p - 7 * v * v
        if rem % 5 == 0:
            u2 = rem // 5
            u = math.isqrt(u2)
            if u * u == u2:
                return (7 * v * v - 5 * u * u) // 2
    raise ValueError(f"ap_g35 failed at p={p}")


def load_oracle_txt(path):
    oracle_rows = []
    s1_rows = []
    with open(path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#") or line.startswith("p,"):
                continue
            parts = line.split(",")
            if parts[0] == "s1":
                s1_rows.append((int(parts[1]), int(parts[2]), int(parts[3])))
            else:
                p = int(parts[0])
                m0 = int(parts[1])
                m1 = int(parts[2])
                m2 = int(parts[3])
                y = int(parts[4])
                b = int(parts[5])
                assert -(m1 + m2) == 2 * p * y, f"Tr(Y4) divisibility failed at p={p}"
                assert -(m1 - m2) == 2 * p * b, f"Tr(V_-) divisibility failed at p={p}"
                assert m1 % 2 != 0 and m2 % 2 != 0, f"M_7 parity failed at p={p}"
                oracle_rows.append((p, None if m0 == -1 else m0, y, b))
    return oracle_rows, s1_rows


def build_certificate(oracle_path=None):
    if oracle_path is None:
        oracle_path = Path(__file__).resolve().parent / "m7_oracle_p71.txt"
    oracle_data, s1_data = load_oracle_txt(oracle_path)
    assert len(oracle_data) == 16
    assert len(s1_data) == 5

    parts7 = list(partitions(7))
    assert len(parts7) == 15
    f7 = math.factorial(7)
    lef = {}
    for mode in ("Z_inf", "X_bar", "Y_4"):
        s = sum(conj_class_size(pt, 7) * sign_part(pt) * euler_fixed(pt, mode) for pt in parts7)
        val = Fraction(s, f7)
        assert val.denominator == 1
        lef[mode] = int(val)
    assert lef == {"Z_inf": 0, "X_bar": 5, "Y_4": 2}

    # Critical s^2 values
    crit = [str(Fraction((7 - 2 * k) ** 2, 7 * k * (7 - k))) for k in (1, 2, 3)]
    assert crit == ["25/42", "9/70", "1/84"]

    # Verify g_35 and parity for all 16 primes 11 <= p <= 71
    rows = []
    for p, m0, y, b in oracle_data:
        if m0 is not None:
            assert m0 == 0
        g = ap_g35(p)
        assert g == y, f"g_35 mismatch at p={p}"
        assert (y + b) % 2 == 1, f"parity mismatch at p={p}"
        rows.append({"p": p, "M7_0": m0, "ap_Y4": y, "bp_Vm": b})

    # Twist and CM-field elimination using {11, 13, 17, 29, 71}
    elim_primes = [11, 13, 17, 29, 71]
    trace_map = {r["p"]: r["ap_Y4"] for r in rows}
    for p in elim_primes:
        assert trace_map[p] != 0, f"expected nonzero a_p(g_35) at p={p}"
    imag_Ds = [-a * b * c * d for a in (1, 2) for b in (1, 3) for c in (1, 5) for d in (1, 7)]
    all_Ds = imag_Ds + [-D for D in imag_Ds]
    surv_K = [D for D in imag_Ds if all(leg(D, p) == 1 for p in elim_primes)]
    surv_twists = [D for D in all_Ds if all(leg(D, p) == 1 for p in elim_primes)]
    assert surv_K == [-35]
    assert sorted(surv_twists) == [-35, 1]

    # s=1 divisibility by p
    for p, m, q in s1_data:
        assert m == p * q

    return {
        "lefschetz_S7": lef,
        "critical_s_squared": crit,
        "twist_elimination_primes": elim_primes,
        "surviving_CM_fields": surv_K,
        "surviving_twists": sorted(surv_twists),
        "primes_checked": len(rows),
        "traces": rows,
        "s1_traces": [{"p": p, "M7_s1": m, "over_p": q} for p, m, q in s1_data],
    }


def check_certificate(path):
    with open(path) as f:
        saved = json.load(f)
    fresh = build_certificate()
    assert saved == fresh, "Certificate mismatch!"
    print(f"ALL X_7 CERTIFICATE CHECKS PASSED ({fresh['primes_checked']} primes, 15 S_7 classes, 32 twists).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cert", help="Write certificate JSON to path")
    ap.add_argument("--check", help="Verify certificate JSON at path")
    args = ap.parse_args()
    if args.cert:
        cert = build_certificate()
        with open(args.cert, "w") as f:
            json.dump(cert, f, indent=2)
            f.write("\n")
        print(f"Wrote certificate to {args.cert} ({cert['primes_checked']} primes).")
    elif args.check:
        check_certificate(args.check)
    else:
        cert = build_certificate()
        print(f"Verified {cert['primes_checked']} primes; Lefschetz = {cert['lefschetz_S7']}.")


if __name__ == "__main__":
    main()
