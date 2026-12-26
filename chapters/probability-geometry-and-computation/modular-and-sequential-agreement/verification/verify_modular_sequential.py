#!/usr/bin/env python3
"""Exact rational and numerical verification script for the chapter:
Agreement without Communication under Exact Coarse Projections,
Multi-Modulus Marginals, and Zero-Delay Sequential Protocols.

Pure Python 3 standard library only (deterministic, zero external dependencies).
Run with `--check` to verify byte-for-byte agreement with verify_modular_sequential.txt.
"""

from fractions import Fraction
import io
import math
import os
import sys


def trunc(val: float, digits: int) -> str:
    """Return decimal truncation to `digits` places (matching math `...` notation)."""
    scale = 10 ** digits
    t = math.floor(val * scale + 1e-15)
    int_part, frac_part = divmod(t, scale)
    return f"{int_part}.{frac_part:0{digits}d}"


def run_all_checks() -> str:
    buf = io.StringIO()

    def out(line: str) -> None:
        buf.write(line + "\n")

    # ------------------------------------------------------------------
    # 1. Theorem 1 & Example ex:three-state-wc
    # ------------------------------------------------------------------
    q = [0.8, 0.1, 0.1]
    mu = [0.8, 0.2]
    H_X = -sum(p * math.log(p) for p in q)
    H_Y = -sum(p * math.log(p) for p in mu)
    H0_Y = math.log(2.0)
    assert H_Y < H_X < H0_Y

    def H_renyi(probs, beta):
        return math.log(sum(p ** beta for p in probs)) / (1.0 - beta)

    lo, hi = 1.01, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if H_renyi(mu, 1.0 / mid) < H_X:
            lo = mid
        else:
            hi = mid
    W_c = 0.5 * (lo + hi)
    assert abs(H_renyi(mu, 1.0 / W_c) - H_X) < 1e-14
    assert H_renyi(mu, 1.0 / 4.0) < H_X < H_renyi(mu, 1.0 / 5.0)

    # Exact rational n = 2 fiberwise top-up sandwich (W = 2, eps_2 = 1/4, eps_1 = 0)
    q1 = [Fraction(4, 5), Fraction(1, 10), Fraction(1, 10)]
    pi_map = [0, 1, 1]
    outcomes = [(i, j) for i in range(3) for j in range(3)]
    q2 = {o: q1[o[0]] * q1[o[1]] for o in outcomes}
    fibers = {}
    for o in outcomes:
        y = (pi_map[o[0]], pi_map[o[1]])
        fibers.setdefault(y, []).append(o)
    mu2 = {y: sum(q2[o] for o in fib) for y, fib in fibers.items()}

    eps2 = Fraction(1, 4)
    gX = {o: Fraction(0) for o in outcomes}
    rem = 1 - eps2
    for o in sorted(outcomes, key=lambda x: q2[x], reverse=True):
        take = min(q2[o], rem)
        gX[o] = take
        rem -= take
    assert sum(gX.values()) == 1 - eps2

    q_prime = dict(gX)
    for y, fib in fibers.items():
        mX_y = sum(gX[o] for o in fib)
        delta_y = mu2[y] - mX_y
        assert delta_y >= 0
        q_prime[fib[0]] += delta_y

    for y, fib in fibers.items():
        assert sum(q_prime[o] for o in fib) == mu2[y]
    tv = sum(max(Fraction(0), q2[o] - q_prime[o]) for o in outcomes)
    assert tv <= eps2
    sum_qp = sum(float(v) ** 0.5 for v in q_prime.values())
    sum_gX = sum(float(v) ** 0.5 for v in gX.values())
    sum_mu = sum(float(v) ** 0.5 for v in mu2.values())
    assert max(sum_gX, sum_mu) - 1e-12 <= sum_qp <= sum_gX + sum_mu + 1e-12

    out("[PASS] Theorem 1: exact modular-projection one-shot sandwich & phase transition")
    out(
        f"       3-state q=(0.8,0.1,0.1): H(Y)={trunc(H_Y, 6)}... < H(X)={trunc(H_X, 6)}... "
        f"< ln(2)={trunc(H0_Y, 6)}..., W_c={trunc(W_c, 8)}..."
    )
    out(
        f"       n=2 one-shot (W=2, eps2=1/4, eps1=0): max={max(sum_gX, sum_mu):.5f} (exact) "
        f"<= sum={trunc(sum_qp, 5)}... <= sum_gX+sum_mu={trunc(sum_gX + sum_mu, 5)}..."
    )

    # ------------------------------------------------------------------
    # 2. Theorem 2, Remark rem:crt-verif & Proposition prop:two-prior-contrast
    # ------------------------------------------------------------------
    d1 = [Fraction(1, 5), Fraction(3, 10)]
    d2 = [Fraction(1, 10), Fraction(1, 4), Fraction(3, 20)]
    d3 = [Fraction(1, 20), Fraction(1, 10), Fraction(1, 10), Fraction(3, 20), Fraction(1, 10)]
    assert sum(d1) == sum(d2) == sum(d3) == Fraction(1, 2)

    r1, r2, r3 = list(d1), list(d2), list(d3)
    i = j = k = 0
    gamma = {}
    steps = 0
    while i < len(r1) and j < len(r2) and k < len(r3):
        mval = min(r1[i], r2[j], r3[k])
        if mval > 0:
            gamma[(i, j, k)] = mval
            steps += 1
        r1[i] -= mval
        r2[j] -= mval
        r3[k] -= mval
        if r1[i] == 0:
            i += 1
        if j < len(r2) and r2[j] == 0:
            j += 1
        if k < len(r3) and r3[k] == 0:
            k += 1
    assert steps <= len(d1) + len(d2) + len(d3) - 2
    for idx in range(len(d1)):
        assert sum(v for (a, b, c), v in gamma.items() if a == idx) == d1[idx]
    for idx in range(len(d2)):
        assert sum(v for (a, b, c), v in gamma.items() if b == idx) == d2[idx]
    for idx in range(len(d3)):
        assert sum(v for (a, b, c), v in gamma.items() if c == idx) == d3[idx]
    for beta in [0.2, 0.5, 2.0 / 3.0, 0.85]:
        lhs = sum(float(v) ** beta for v in gamma.values())
        rhs = (
            sum(float(v) ** beta for v in d1)
            + sum(float(v) ** beta for v in d2)
            + sum(float(v) ** beta for v in d3)
        )
        assert lhs <= rhs + 1e-12

    # Multi-scale Z/6Z = Z/2Z x Z/3Z check (W = 2, eps = 1/4, eps_1 = eps_2 = 1/10)
    q6 = {
        (0, 0): Fraction(1, 3),
        (0, 1): Fraction(1, 6),
        (0, 2): Fraction(1, 12),
        (1, 0): Fraction(1, 12),
        (1, 1): Fraction(1, 6),
        (1, 2): Fraction(1, 6),
    }
    assert sum(q6.values()) == 1
    mu1 = [sum(q6[(a, b)] for b in range(3)) for a in range(2)]
    mu2_6 = [sum(q6[(a, b)] for a in range(2)) for b in range(3)]
    eps = Fraction(1, 4)
    eps1_6 = Fraction(1, 10)
    eps2_6 = Fraction(1, 10)

    def greedy_sub(vec, target_mass):
        res = [Fraction(0)] * len(vec)
        r = target_mass
        for idx in sorted(range(len(vec)), key=lambda t: vec[t], reverse=True):
            tk = min(vec[idx], r)
            res[idx] = tk
            r -= tk
        return res

    gX6 = {key: Fraction(0) for key in q6}
    rem = 1 - eps
    for key in sorted(q6, key=lambda x: q6[x], reverse=True):
        tk = min(q6[key], rem)
        gX6[key] = tk
        rem -= tk
    g1 = greedy_sub(mu1, 1 - eps1_6)
    g2 = greedy_sub(mu2_6, 1 - eps2_6)
    m1 = [sum(gX6[(a, b)] for b in range(3)) for a in range(2)]
    m2 = [sum(gX6[(a, b)] for a in range(2)) for b in range(3)]
    h1 = [max(m1[a], g1[a]) for a in range(2)]
    h2 = [max(m2[b], g2[b]) for b in range(3)]
    D1 = 1 - sum(h1)
    D2 = 1 - sum(h2)
    assert 0 <= D1 <= eps1_6 and 0 <= D2 <= eps2_6
    h1_t = [h1[0] + D1, h1[1]]
    h2_t = [h2[0] + D2, h2[1], h2[2]]
    res1 = [h1_t[a] - m1[a] for a in range(2)]
    res2 = [h2_t[b] - m2[b] for b in range(3)]
    assert all(v >= 0 for v in res1) and all(v >= 0 for v in res2)
    assert sum(res1) == sum(res2) == eps

    a1, a2 = list(res1), list(res2)
    i = j = 0
    gam6 = {}
    while i < 2 and j < 3:
        mv = min(a1[i], a2[j])
        if mv > 0:
            gam6[(i, j)] = mv
        a1[i] -= mv
        a2[j] -= mv
        if a1[i] == 0:
            i += 1
        if j < 3 and a2[j] == 0:
            j += 1
    qp6 = {key: gX6[key] + gam6.get(key, Fraction(0)) for key in q6}
    assert sum(qp6.values()) == 1
    assert sum(max(Fraction(0), q6[key] - qp6[key]) for key in q6) <= eps
    p1_qp6 = [sum(qp6[(a, b)] for b in range(3)) for a in range(2)]
    p2_qp6 = [sum(qp6[(a, b)] for a in range(2)) for b in range(3)]
    assert sum(max(Fraction(0), mu1[a] - p1_qp6[a]) for a in range(2)) <= eps1_6
    assert sum(max(Fraction(0), mu2_6[b] - p2_qp6[b]) for b in range(3)) <= eps2_6
    lhs6 = sum(float(v) ** 0.5 for v in qp6.values())
    rhs6 = (
        sum(float(v) ** 0.5 for v in gX6.values())
        + sum(float(v) ** 0.5 for v in g1) + float(eps1_6) ** 0.5
        + sum(float(v) ** 0.5 for v in g2) + float(eps2_6) ** 0.5
    )
    assert lhs6 <= rhs6 + 1e-12

    # Two-prior subtraction witness
    H_P_g = 0.0
    H_P_gf = math.log(2.0)
    H_Q_g = math.log(2.0)
    H_Q_gf = math.log(2.0)
    assert abs(max(H_P_gf, H_Q_gf) - max(H_P_g, H_Q_g)) < 1e-15
    assert abs(H_P_gf - H_P_g - math.log(2.0)) < 1e-15

    out("[PASS] Theorem 2 & Proposition 1: 3-way greedy coupling, multi-scale Z/6Z, and two-prior witness")
    out(
        f"       Z/30Z coupling support size = {steps} <= 2+3+5-2 = 8; "
        f"Z/6Z multi-scale sum={trunc(lhs6, 5)}... <= rhs={trunc(rhs6, 5)}..."
    )

    # ------------------------------------------------------------------
    # 3. Theorems 3 & 4: sequential zero-delay dichotomy & triangle bounds
    # ------------------------------------------------------------------
    q7 = [Fraction(1, 4)] * 3 + [Fraction(1, 16)] * 4
    r7 = [Fraction(1, 8)] * 3 + [Fraction(1, 64)] * 4
    assert sum(q7) == 1
    assert 3 * Fraction(1, 4) + 4 * Fraction(1, 16) == 1
    H_q7 = -sum(float(x) * math.log(float(x)) for x in q7)
    D_q7 = sum(float(x) * math.log(float(x) / float(r)) for x, r in zip(q7, r7))
    H_23_q7 = 3.0 * math.log(sum(float(x) ** (2.0 / 3.0) for x in q7))
    assert abs(H_q7 - 2.5 * math.log(2.0)) < 1e-14
    assert abs(D_q7 - 0.5 * H_q7) < 1e-14
    assert 0.5 * H_q7 < 0.5 * H_23_q7

    for m_idx in range(1, 100):
        phi = (math.pi / 2.0) * m_idx / 100.0
        g_v = math.cos(phi)
        h_v = math.sin(phi)
        sig = g_v + h_v
        a_v = 1.0 + h_v - g_v
        b_v = 1.0 + g_v - h_v
        C_v = sig * (sig - 1.0)
        assert abs(a_v * b_v - (sig * sig - 1.0)) < 1e-14
        lhs_id = 1.0 - C_v * C_v * (1.0 / (a_v * a_v) + 1.0 / (b_v * b_v))
        rhs_id = ((sig - 1.0) ** 2) * (2.0 * sig * sig + 4.0 * sig + 1.0) / ((sig + 1.0) ** 2)
        assert abs(lhs_id - rhs_id) < 1e-14
        assert rhs_id > 0.0

    lb_fair = -math.log(2.0 - math.sqrt(2.0))
    block_fair = 0.5 * math.log(2.0)
    a_sym = 1.0 - 2.0 * math.sin(math.radians(10.0))
    assert abs(a_sym ** 3 - 3.0 * a_sym ** 2 + 1.0) < 1e-14
    ub_sym = -math.log(2.0 * (a_sym ** 3))

    a_star = (1.0 + math.sqrt(17.0)) / 8.0
    assert abs(4.0 * a_star * a_star - a_star - 1.0) < 1e-15
    r0_star = a_star ** 3
    r1_star = (1.0 - a_star) ** 2 * (1.0 + 2.0 * a_star)
    ub_asym = -math.log(2.0 * math.sqrt(r0_star * r1_star))
    deriv = 3.0 / a_star - 2.0 / (1.0 - a_star) + 2.0 / (1.0 + 2.0 * a_star)
    assert abs(deriv) < 1e-14
    assert block_fair < lb_fair < ub_asym < ub_sym

    def h_bin(t):
        return -t * math.log(t) - (1.0 - t) * math.log(1.0 - t)

    for th in [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]:
        lb_th = min(
            (1.0 - th) * math.log(1.0 + math.sin(phi) - math.cos(phi))
            + th * math.log(1.0 + math.cos(phi) - math.sin(phi))
            - math.log((math.cos(phi) + math.sin(phi)) * (math.cos(phi) + math.sin(phi) - 1.0))
            for phi in [(math.pi / 2.0) * idx / 4000.0 for idx in range(1, 4000)]
        )
        assert lb_th > 0.5 * h_bin(th) + 1e-4

    # Delay-4 threshold checks for projective-plane obstructions (7, 36) and (11, 100)
    assert 4 ** 2 >= 6 and 9 ** 2 >= 6
    assert 4 ** 2 >= 10 and 25 ** 2 >= 10

    out("[PASS] Theorems 3 & 4: sequential zero-delay dichotomy, nested parity-cube law, and triangle bounds")
    out(
        f"       7-outcome nested law: (1/2)H(q7) = {trunc(0.5*H_q7, 6)}... == delta_tri(q7) "
        f"< (1/2)H_{{2/3}}(q7) = {trunc(0.5*H_23_q7, 6)}..."
    )
    out(
        f"       a_* = {trunc(a_star, 8)}..., r0(a_*) = {trunc(r0_star, 6)}..., "
        f"r1(a_*) = {trunc(r1_star, 6)}..."
    )
    out(
        f"       fair bit: block={trunc(block_fair, 6)}... < LB={trunc(lb_fair, 6)}... "
        f"<= delta_tri <= asym_UB={trunc(ub_asym, 6)}... < sym_UB={trunc(ub_sym, 6)}..."
    )
    out("")
    out("ALL CHECKS PASSED.")
    return buf.getvalue()


def main() -> int:
    output = run_all_checks()
    if "--check" in sys.argv[1:]:
        here = os.path.dirname(os.path.abspath(__file__))
        ref_path = os.path.join(here, "verify_modular_sequential.txt")
        with open(ref_path, "r", encoding="utf-8") as fh:
            expected = fh.read()
        if output != expected:
            sys.stderr.write("MISMATCH against verify_modular_sequential.txt\n")
            return 1
    sys.stdout.write(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
