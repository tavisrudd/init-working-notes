"""Checker for scan_cancel outputs (scan_cancel_14_8.out and scan_cancel_12_9.out).

Verifies that:
1. The recorded scan output reports 0 vanishing coefficients for q in {2, 4, 6, 8, 10}
   (dimensions d = 7, 11, 15, 19, 23).
2. Independent exact rational check on (1, 1, 2, 3) at b=2 (s=3): F_2(z) == 0 for q=0
   and F_2(z) != 0 for q in {2, 4, 6, 8, 10}, plus verification of the fundamental
   Bessel polynomial identity D_q(w) = 2*(-1)^q*w^(2q) for q = 0..10.
"""
import re
import sys
from fractions import Fraction as Q
from math import factorial


def theta_coeffs(q):
    """Coefficients of theta_q(w) = sum_{k=0}^q c_k w^{q-k}, returned as list [c_0, ..., c_q] (highest power first)."""
    out = []
    for k in range(q + 1):
        num = factorial(q + k)
        den = factorial(k) * factorial(q - k) * (1 << k)
        out.append(Q(num, den))
    return out


def eval_poly(coeffs, w):
    acc = Q(0)
    for c in coeffs:
        acc = acc * w + c
    return acc


def eval_deriv(coeffs, w):
    deg = len(coeffs) - 1
    acc = Q(0)
    for i, c in enumerate(coeffs[:-1]):
        acc = acc * w + c * (deg - i)
    return acc


def check_bessel_identity():
    for q in range(11):
        c = theta_coeffs(q)
        for w in (Q(1), Q(2), Q(3, 2)):
            th_p = eval_poly(c, w)
            th_m = eval_poly(c, -w)
            dth_p = eval_deriv(c, w)
            dth_m = eval_deriv(c, -w)
            lhs = 2 * th_p * th_m - dth_p * th_m - th_p * dth_m
            rhs = 2 * ((-1) ** q) * (w ** (2 * q))
            assert lhs == rhs, f"Identity failed at q={q}, w={w}: {lhs} != {rhs}"


def check_example_1123():
    # For steps (1, 1, 2, 3), b = 2 (s = 3): F_2(z) = u_q(z)^2 - u_q(2z).
    z0 = Q(1, 3)
    for q in (0, 2, 4, 6, 8, 10):
        c = theta_coeffs(q)
        u1 = eval_poly(c, -z0) / eval_poly(c, z0)
        u2 = eval_poly(c, -2 * z0) / eval_poly(c, 2 * z0)
        val = u1 * u1 - u2
        if q == 0:
            assert val == 0, f"Expected F_2(z) == 0 for q=0, got {val}"
        else:
            assert val != 0, f"Expected F_2(z) != 0 for q={q}, got 0"


def main():
    out_path = sys.argv[1]
    text = open(out_path, "r", encoding="utf-8").read()
    m = re.search(
        r"L=(\d+) M=(\d+) lists=(\d+) coefficients=(\d+) zeros for q=0,2,4,6,8,10: \[(\d+), (\d+), (\d+), (\d+), (\d+), (\d+)\]",
        text,
    )
    assert m is not None, f"Could not parse summary line in {out_path}"
    zeros = [int(m.group(i)) for i in range(5, 11)]
    assert zeros[0] > 0, "Expected nonzero count of cancellations for q=0 (d=3)"
    assert zeros[1:] == [0, 0, 0, 0, 0], f"Unexpected nonzero count for q>=2: {zeros[1:]}"
    check_bessel_identity()
    check_example_1123()
    print(f"OK: {out_path} verified (lists={m.group(3)}, coeffs={m.group(4)}, q=0 zeros={zeros[0]}, q>=2 zeros=0; exact checks passed)")


if __name__ == "__main__":
    main()
