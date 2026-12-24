"""Checker for verify_orders.out: checks summary line and re-verifies exact closed formulas for (1,1,2,3) in d=1,3."""
import sys
from fractions import Fraction as Q


def moments_exact(steps, d, N):
    w = [Q(1)]
    for n in range(1, N):
        w.append(w[-1] * 4 * n * (Q(d, 2) + n - 1))
    f = [Q(1)] + [Q(0)] * (N - 1)
    for a in steps:
        g = [Q(a ** (2 * n)) / w[n] for n in range(N)]
        f = [sum(f[i] * g[n - i] for i in range(n + 1)) for n in range(N)]
    return [f[n] * w[n] for n in range(N)]


def main():
    out_path = sys.argv[1]
    text = open(out_path, "r", encoding="utf-8").read()
    assert "ALL 32 CASES VERIFIED (orders and exact forced leading polynomials match)" in text
    A = (1, 1, 2, 3)
    m1 = moments_exact(A, 1, 10)
    assert all(m1[n] == Q(7 ** (2 * n) + 2 * 5 ** (2 * n) + 2 * 3 ** (2 * n) + 3, 8) for n in range(10))
    m3 = moments_exact(A, 3, 10)
    assert all(
        m3[n] == Q(7 ** (2 * n + 4) - 2 * 5 ** (2 * n + 4) + 1, 48 * (2 * n + 2) * (2 * n + 3) * (2 * n + 4))
        for n in range(10)
    )
    print(f"OK: {out_path} verified (32 cases + exact d=1,3 closed forms)")


if __name__ == "__main__":
    main()
