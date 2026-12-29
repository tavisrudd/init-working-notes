#!/usr/bin/env python3
"""Deterministic verification script for alphabet-scaling bounds on N_q(n, k).

Checks exact rational identities, explicit numerical constants, and small
extremal constructions supporting the section on alphabet scaling:
1. Reduction to uniform single-variable marginals (exact Fraction arithmetic
   on 6 skewed marginal vectors and a non-product frustrated (n=3, k=2, q=3)
   compatible family, including an explicit dual view-function check).
2. Uniform-alphabet Jensen-Khintchine inequality by exact enumeration.
3. Exact Lagrange-interpolation bounds B_{k,d} (nodes j/k) for k = 2..5 and
   explicit general-k constants C_k with m_d = 2^{d-1}, plus direct k = 2.
4. Exact brute-force check of the multinomial-threshold identity over Q^t
   (including n=3, q=2 and the boundary tau=t) on deterministic asymmetric
   doubly stochastic pair laws. Numerical checks of the regime constants
   and a table based on the conditional Jensen bound.
5. Modular-sum lower-bound inequalities (Bernstein, Chernoff/Poisson, and
   constant-recovery threshold e^2/16 for k=2, delta=1).
6. Determinant (k-1)-consistent families (including proper-subset marginals of
   size s <= k-2 and extension counts), exact signed law proving N(p) = 1 for
   (n=4, k=3, q=3) rainbow triples, Turan bounds for n = 4..9, and exact
   comparison with the constant family x_i + x_j + x_l = 1 (mod 3).

Usage (from verification/):
  python3 -B alphabet_scaling.py           # prints transcript to stdout
  python3 -B alphabet_scaling.py --check   # compares against alphabet_scaling.txt
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import itertools
import math
from pathlib import Path
import sys


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def lagrange_coeff_bounds(k: int) -> list[Fraction]:
    """Exact sum_j |[t^d] L_j(t)| for equidistant nodes rho_j = j/k, j=0..k."""
    nodes = [Fraction(j, k) for j in range(k + 1)]
    bounds = [Fraction(0)] * (k + 1)
    for j in range(k + 1):
        poly = [Fraction(1)]
        denom = Fraction(1)
        for r in range(k + 1):
            if r == j:
                continue
            poly = poly_mul(poly, [-nodes[r], Fraction(1)])
            denom *= nodes[j] - nodes[r]
        for d, coeff in enumerate(poly):
            bounds[d] += abs(coeff / denom)
    return bounds


def det_mod_p(mat: list[list[int]], p: int) -> int:
    """Exact determinant mod prime p via Gaussian elimination."""
    m = len(mat)
    a = [row[:] for row in mat]
    sign = 1
    for col in range(m):
        piv = None
        for r in range(col, m):
            if a[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            sign = -sign
        pv = a[col][col] % p
        inv = pow(pv, -1, p)
        for r in range(col + 1, m):
            factor = (a[r][col] * inv) % p
            if factor != 0:
                for c in range(col, m):
                    a[r][c] = (a[r][c] - factor * a[col][c]) % p
    det = sign % p
    for i in range(m):
        det = (det * a[i][i]) % p
    return det


def binom_pmf(t: int, p: float, m: int) -> float:
    if m < 0 or m > t:
        return 0.0
    if p == 0.0:
        return 1.0 if m == 0 else 0.0
    if p == 1.0:
        return 1.0 if m == t else 0.0
    return math.exp(
        math.lgamma(t + 1)
        - math.lgamma(m + 1)
        - math.lgamma(t - m + 1)
        + m * math.log(p)
        + (t - m) * math.log(1.0 - p)
    )


def gamma_jensen_lb(t: int, Q: int, tau: int) -> float:
    pmf_prev = binom_pmf(t - 1, 1.0 / Q, tau - 1)
    if t - tau < tau:
        eh = 0.0
    else:
        eh = (Q - 1) * sum(binom_pmf(t - tau, 1.0 / (Q - 1), m) for m in range(tau, t - tau + 1))
    return pmf_prev / (1.0 + eh)


def make_asym_pair_law(Q: int, seed: int) -> list[list[Fraction]]:
    """Deterministic non-symmetric doubly stochastic matrix scaled by 1/Q."""
    perms = list(itertools.permutations(range(Q)))
    # Pick 5 deterministic permutations spaced across the list.
    chosen = [perms[(seed * 7 + idx * 13 + idx * idx) % len(perms)] for idx in range(5)]
    weights = [1 + ((seed + idx * 3) % 5) for idx in range(5)]
    wsum = sum(weights)
    pij = [[Fraction(0)] * Q for _ in range(Q)]
    for wt, pi in zip(weights, chosen):
        for a in range(Q):
            pij[a][pi[a]] += Fraction(wt, Q * wsum)
    for a in range(Q):
        assert sum(pij[a][b] for b in range(Q)) == Fraction(1, Q)
    for b in range(Q):
        assert sum(pij[a][b] for a in range(Q)) == Fraction(1, Q)
    return pij


def make_centered_w(Q: int, seed: int) -> list[list[Fraction]]:
    """Deterministic integer matrix centered to zero row and column sums."""
    raw = [
        [Fraction(((a * 11 + b * 7 + a * b * 3 + seed * 5) % 11) - 5) for b in range(Q)]
        for a in range(Q)
    ]
    w = [[Fraction(0)] * Q for _ in range(Q)]
    for a in range(Q):
        rm = sum(raw[a][c] for c in range(Q)) / Q
        for b in range(Q):
            cm = sum(raw[r][b] for r in range(Q)) / Q
            gm = sum(raw[r][c] for r in range(Q) for c in range(Q)) / (Q * Q)
            w[a][b] = raw[a][b] - rm - cm + gm
    for a in range(Q):
        assert sum(w[a][b] for b in range(Q)) == 0
    for b in range(Q):
        assert sum(w[a][b] for a in range(Q)) == 0
    return w


def run_all() -> str:
    lines: list[str] = []
    emit = lines.append

    emit("=== Alphabet Scaling Deterministic Verification ===")
    emit("")

    # [1] Reduction to uniform single-variable marginals
    emit("[1] Uniform-marginal reduction: N_q(n, k) <= 2 N_{2q}^{unif}(n, k) + 1")
    samples = [
        [Fraction(1, 1), Fraction(0, 1)],
        [Fraction(1, 2), Fraction(1, 2)],
        [Fraction(51, 100), Fraction(49, 100)],
        [Fraction(1, 100), Fraction(1, 100), Fraction(98, 100)],
        [Fraction(7, 13), Fraction(4, 13), Fraction(2, 13)],
        [
            Fraction(1, 7),
            Fraction(1, 11),
            Fraction(1, 13),
            Fraction(1) - Fraction(1, 7) - Fraction(1, 11) - Fraction(1, 13),
        ],
    ]
    for p_i in samples:
        q = len(p_i)
        Q = 2 * q
        m0 = [math.ceil(q * a) for a in p_i]
        assert sum(m0) <= 2 * q - 1
        m = m0[:]
        m[0] += Q - sum(m)
        assert sum(m) == Q
        v_i = [Fraction(m[a], q) - p_i[a] for a in range(q)]
        assert all(x >= 0 for x in v_i) and sum(v_i) == 1
        p_tilde = [Fraction(1, 2) * p_i[a] + Fraction(1, 2) * v_i[a] for a in range(q)]
        assert p_tilde == [Fraction(m[a], Q) for a in range(q)]
        copies = [p_tilde[a] / m[a] for a in range(q) for _ in range(m[a])]
        assert len(copies) == Q and all(x == Fraction(1, Q) for x in copies)

    # Non-product correlated compatible family on (n=3, k=2, q=3) with non-uniform marginals.
    p_marg = [
        [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)],
        [Fraction(2, 5), Fraction(2, 5), Fraction(1, 5)],
        [Fraction(3, 4), Fraction(1, 4), Fraction(0, 1)],
    ]
    Q = 6
    m_all, v_all = [], []
    for p_i in p_marg:
        m = [math.ceil(3 * a) for a in p_i]
        m[0] += Q - sum(m)
        v_i = [Fraction(m[a], 3) - p_i[a] for a in range(3)]
        assert all(x >= 0 for x in v_i) and sum(v_i) == 1
        m_all.append(m)
        v_all.append(v_i)

    # Start from product laws and perturb each pair by a zero-marginal 2x2 cycle (signed opposite on (0,2)).
    perturb = {(0, 1): Fraction(1, 20), (1, 2): Fraction(1, 20), (0, 2): Fraction(-1, 20)}
    p_pair: dict[tuple[int, int], dict[tuple[int, int], Fraction]] = {}
    ptilde_pair: dict[tuple[int, int], dict[tuple[int, int], Fraction]] = {}
    phat_pair: dict[tuple[int, int], dict[tuple[tuple[int, int], tuple[int, int]], Fraction]] = {}
    non_prod_count = 0
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        eps = perturb[(i, j)]
        pij = {(a, b): p_marg[i][a] * p_marg[j][b] for a in range(3) for b in range(3)}
        pij[(0, 0)] += eps
        pij[(0, 1)] -= eps
        pij[(1, 0)] -= eps
        pij[(1, 1)] += eps
        assert all(val >= 0 for val in pij.values()) and sum(pij.values()) == 1
        if pij[(0, 0)] != p_marg[i][0] * p_marg[j][0]:
            non_prod_count += 1
        for a in range(3):
            assert sum(pij[(a, b)] for b in range(3)) == p_marg[i][a]
        for b in range(3):
            assert sum(pij[(a, b)] for a in range(3)) == p_marg[j][b]
        ptilde_ij = {
            (a, b): Fraction(1, 2) * pij[(a, b)] + Fraction(1, 2) * v_all[i][a] * v_all[j][b]
            for a in range(3) for b in range(3)
        }
        assert sum(ptilde_ij.values()) == 1
        for a in range(3):
            assert sum(ptilde_ij[(a, b)] for b in range(3)) == Fraction(m_all[i][a], Q)
        for b in range(3):
            assert sum(ptilde_ij[(a, b)] for a in range(3)) == Fraction(m_all[j][b], Q)
        hat_ij = {}
        for a in range(3):
            for ua in range(m_all[i][a]):
                for b in range(3):
                    for ub in range(m_all[j][b]):
                        hat_ij[((a, ua), (b, ub))] = ptilde_ij[(a, b)] / (m_all[i][a] * m_all[j][b])
        assert sum(hat_ij.values()) == 1
        row_sums: dict[tuple[int, int], Fraction] = {}
        col_sums: dict[tuple[int, int], Fraction] = {}
        for (ka, kb), val in hat_ij.items():
            row_sums[ka] = row_sums.get(ka, Fraction(0)) + val
            col_sums[kb] = col_sums.get(kb, Fraction(0)) + val
        assert len(row_sums) == Q and all(x == Fraction(1, Q) for x in row_sums.values())
        assert len(col_sums) == Q and all(x == Fraction(1, Q) for x in col_sums.values())
        p_pair[(i, j)] = pij
        ptilde_pair[(i, j)] = ptilde_ij
        phat_pair[(i, j)] = hat_ij
    assert non_prod_count == 3

    # Verify the dual identity -y(p) = 2(-y(p_tilde)) + y(v) <= 2(-y_hat(p_hat)) + 1
    # on a view function y in [0, 1] (indicator that two variables differ, normalized by 1/3).
    y_pair = {(i, j): {(a, b): Fraction(1, 3) if a != b else Fraction(0) for a in range(3) for b in range(3)} for i, j in [(0, 1), (0, 2), (1, 2)]}
    for x in itertools.product(range(3), repeat=3):
        val = y_pair[(0, 1)][(x[0], x[1])] + y_pair[(0, 2)][(x[0], x[2])] + y_pair[(1, 2)][(x[1], x[2])]
        assert Fraction(0) <= val <= Fraction(1)
    yp = sum(p_pair[e][ab] * y_pair[e][ab] for e in y_pair for ab in y_pair[e])
    yt = sum(ptilde_pair[e][ab] * y_pair[e][ab] for e in y_pair for ab in y_pair[e])
    yv = sum(v_all[e[0]][a] * v_all[e[1]][b] * y_pair[e][(a, b)] for e in y_pair for a in range(3) for b in range(3))
    yh = sum(val * y_pair[e][(ka[0], kb[0])] for e in y_pair for (ka, kb), val in phat_pair[e].items())
    assert -yp == 2 * (-yt) + yv
    assert yt == yh and Fraction(0) <= yv <= Fraction(1)
    assert -yp <= 2 * (-yh) + 1
    emit("  PASS: 6 marginal vectors + non-product (n=3, k=2, q=3) lifted family + dual identity.")
    emit("")

    # [2] Jensen-Khintchine inequality by exact enumeration
    emit("[2] Jensen-Khintchine: E|sum f_j(x_j)| >= sum M_j / (2 sqrt(3 Q(Q+m-1)))")
    cases_l2 = [
        (2, [[1, -1], [1, -1], [1, -1], [1, -1]]),
        (3, [[2, -1, -1], [2, -1, -1], [2, -1, -1]]),
        (4, [[3, -1, -1, -1], [3, -1, -1, -1], [3, -1, -1, -1]]),
        (4, [[1, -1, 0, 0], [1, -1, 0, 0], [1, -1, 0, 0], [1, -1, 0, 0]]),
        (5, [[4, -1, -1, -1, -1], [4, -1, -1, -1, -1], [4, -1, -1, -1, -1]]),
        (3, [[1, -2, 1], [5, -2, -3], [0, 0, 0], [7, -7, 0]]),
    ]
    min_slack = 1e9
    for Q, funcs in cases_l2:
        m = len(funcs)
        for f in funcs:
            assert sum(f) == 0 and len(f) == Q
        total = 0.0
        cnt = 0
        for x in itertools.product(range(Q), repeat=m):
            total += abs(sum(funcs[j][x[j]] for j in range(m)))
            cnt += 1
        lhs = total / cnt
        sum_M = sum(max(abs(v) for v in f) for f in funcs)
        rhs = sum_M / (2.0 * math.sqrt(3.0 * Q * (Q + m - 1)))
        assert lhs >= rhs - 1e-12
        slack = lhs / rhs
        min_slack = min(min_slack, slack)
        emit(f"  Q={Q}, m={m}: LHS={lhs:.6f}, RHS={rhs:.6f}, ratio={slack:.3f}")
    emit(f"  PASS: all cases hold (min ratio = {min_slack:.3f}).")
    emit("")

    # [3] Exact Lagrange bounds B_{k,d} and tightened general-k constants (m_d = 2^{d-1})
    emit("[3] Explicit (qn)^((k-1)/2) bounds: exact B_{k,d} and numerical C_k with m_d = 2^{d-1}")
    expected_ceil = {2: 62, 3: 5507, 4: 829819, 5: 172248602}
    for k in range(2, 6):
        B = lagrange_coeff_bounds(k)
        b_strs = [f"d={d}: {B[d]} ({float(B[d]):.2f})" for d in range(2, k + 1)]
        emit(f"  k={k}: " + ", ".join(b_strs))
        for d in range(2, k + 1):
            ub = Fraction((2 * k) ** k, math.factorial(k)) * math.comb(k, d)
            assert B[d] <= ub
        # For 2 <= d < k: |y_d| <= M = B_{k,d}/2, so -g <= 2^{d-1} M = 2^{d-2} B_{k,d},
        # hence sum_i max_a E|Z_{i,a}| <= 2 * 2^{d-2} B_{k,d} = 2^{d-1} B_{k,d}.
        # For d = k: y in [0, 1], so -g <= 2^{k-2}, hence sum_i max_a E|Z_{i,a}| <= 2^{k-1}.
        # Multiplying by Lemma 1's factor 2, (d^d / d!), and 60^((d-1)/2) yields
        # term = ((2d)^d / d!) * B'_{k,d} * 60^((d-1)/2).
        c_k = 0.0
        for d in range(2, k + 1):
            b_eff = 1.0 if d == k else float(B[d])
            term = ((2 * d) ** d / math.factorial(d)) * b_eff * (60.0 ** ((d - 1) / 2.0))
            c_k += term
        assert math.ceil(c_k) == expected_ceil[k], (k, c_k)
        emit(f"       -> C_{k} = {c_k:.2f} (<= {expected_ceil[k]})")
    lhs_k2_small = 3.0 / math.sqrt(6.0) + 12.0 * math.sqrt(2.0)
    assert lhs_k2_small < 19.0
    emit(f"  k=2 direct (2<=q<=n, n>=3): {lhs_k2_small:.4f} sqrt(qn) < 19 sqrt(qn)")
    emit("  PASS: exact Lagrange bounds and numerical checks of general-k constants.")
    emit("")

    # [4] Exact multinomial-threshold identity over Q^t
    emit("[4] Multinomial-threshold identity (exact Fraction brute force over Q^t)")
    id_cases = [
        (3, 4, 2, 1),
        (3, 5, 2, 2),
        (3, 4, 4, 3),  # upper boundary tau = t
        (4, 2, 1, 4),  # smallest legal instance n=3, q=2 (tau=1)
        (4, 2, 2, 5),  # smallest legal instance n=3, q=2 (tau=2=t)
        (4, 3, 1, 6),
        (4, 3, 2, 7),
        (4, 4, 2, 8),
    ]
    for (Q, t, tau, seed) in id_cases:
        pij = make_asym_pair_law(Q, seed)
        w = make_centered_w(Q, seed)
        gamma = Fraction(0)
        delta = Fraction(0)
        denom_prev = Fraction(Q ** (t - 1))
        for seq in itertools.product(range(Q), repeat=t - 1):
            cnt = [0] * Q
            for c in seq:
                cnt[c] += 1
            H = sum(1 for c in cnt if c >= tau)
            if cnt[0] == tau - 1:
                gamma += Fraction(1, 1 + H)
            if cnt[0] >= tau and cnt[1] == tau - 1:
                delta += Fraction(1, H * (1 + H))
        gamma /= denom_prev
        delta /= denom_prev
        if tau == t:
            assert gamma == Fraction(1, Q ** (t - 1)) and delta == 0
        cond_w = [
            [sum(Q * pij[ap][b] * (-w[a][b]) for b in range(Q)) for ap in range(Q)]
            for a in range(Q)
        ]
        lhs_all = [Fraction(0)] * Q
        for seq in itertools.product(range(Q), repeat=t):
            cnt = [0] * Q
            for c in seq:
                cnt[c] += 1
            H = sum(1 for c in cnt if c >= tau)
            if H == 0:
                continue
            ap = seq[0]
            for a in range(Q):
                if cnt[a] >= tau:
                    lhs_all[a] += Fraction(1, H) * cond_w[a][ap]
        lhs_all = [v / Fraction(Q ** t) for v in lhs_all]
        rhs_all = [
            (gamma + delta) * sum(pij[a][b] * (-w[a][b]) for b in range(Q))
            for a in range(Q)
        ]
        assert lhs_all == rhs_all
        emit(f"  Q={Q}, t={t}, tau={tau}: gamma={gamma}, delta={delta}, EXACT MATCH")
    emit("  PASS: exact multinomial-threshold identity verified (including n=3, q=2 and tau=t).")
    emit("")

    # [4b] Explicit regime constants with Qt <= q(n+1) and x <= 32/3
    emit("[4b] Multinomial-threshold explicit regime constants (Qt <= q(n+1), x <= 32/3)")
    logQ = 64.0
    s = math.sqrt(logQ)
    assert (s / math.sqrt(32.0)) * (0.5 * s - math.sqrt(2.0)) >= 2.0
    assert 0.25 * logQ / math.sqrt(32.0) >= 1.0
    assert 1.0 + 2.0 * math.sqrt(2.0) + 1.0 / math.sqrt(2.0) < 5.0
    assert (math.exp(-5.0 / 3.0) / math.sqrt(10.0 * math.pi)) * (74 ** (5.0 / 8.0)) < 0.5
    assert (math.exp(-5.0 / 3.0) / math.sqrt(10.0 * math.pi)) * (75 ** (5.0 / 8.0)) >= 0.5
    assert (math.exp(-5.0 / 3.0) / math.sqrt(10.0 * math.pi)) * math.exp(5.0 / 8.0 * logQ) >= 0.5
    c_gauss_hi = 1.0 / math.sqrt(6.0 / math.log(4.0)) + 128.0 * math.sqrt(4.0 / 3.0)
    c_gauss_lo = 3.0 / math.sqrt(6.0 / math.log(4.0)) + 12.0 * math.sqrt(2.0 * 64.0)
    assert c_gauss_hi < 149.0 and c_gauss_lo < 149.0
    emit(f"  Gaussian (q ln(2q) <= n): hi_const={c_gauss_hi:.3f}, lo_const={c_gauss_lo:.3f} (both < 149)")

    logQ_p = 256.0
    assert 1.0 / 16.0 + math.sqrt(2.0 / 16.0) + 1.0 < 2.0
    val_15 = logQ_p / (2.0 * math.log(16.0 * logQ_p))
    assert 15.38 < val_15 < 15.39
    assert 32.0 / (math.log(32.0) ** 2) > 2.66 > 512.0 / logQ_p
    assert 4.0 * math.log(32.0) / 32.0 < 0.44 < 0.5
    assert (7.0 / 6.0 + 0.5 * math.log(2.0 * math.pi * logQ_p)) / logQ_p < 0.02 < 1.0 / 8.0
    assert math.exp(64.0) / 256.0 > 1.0
    # Case A: Q >= e^256, t >= Q ln Q / 32 -> x <= 8(n+1)/n <= 32/3, and n >= Q ln Q / 16 - 1 > Q,
    # so ln Q / (n ln 3) < ln Q / (Q ln 3) = exp(ln(ln Q) - ln Q - ln(ln 3)) < 1.
    assert math.log(logQ_p) - logQ_p - math.log(math.log(3.0)) < 0.0
    c_pA = 1.0 + (128.0 * math.sqrt((32.0 / 3.0) * (4.0 / 3.0))) / math.log(3.0)
    # Case B: Q >= e^256, 32 < u <= Q^(1/4) -> 4x < 8 + 12x + 6x^2 + x^3 = (2+x)^3 for all x > 0,
    # and n >= t >= Q^(3/4) ln Q, so ln Q / (n ln 3) <= Q^(-3/4) / ln 3 < 1.
    assert -0.75 * logQ_p - math.log(math.log(3.0)) < 0.0
    c_pB = 1.0 + 128.0 * (4.0 / 3.0) * 3.0
    # Case C: Q >= e^256, u > Q^(1/4)
    assert (256.0 / 4.0 - math.log(4.0)) / 256.0 > 0.2
    c_pC = (1.0 / 3.0 + 2.0 * math.e * (4.0 / 3.0)) / 0.2
    # Case D: Q < e^256, x > 1
    assert 3.0 / 3.0 + 6.0 * (4.0 / 3.0) <= 9.0
    assert 1.0 / 3.0 + 2.0 * math.e * (4.0 / 3.0) <= 9.0
    c_pD = 9.0 * 256.0 / math.log(3.0)
    c_pD_vol = 0.5 * 256.0 / math.log(3.0)
    C_self = math.ceil(max(c_pA, c_pB, c_pC, c_pD))
    C_vol = math.ceil(max(c_pA, c_pB, c_pC, c_pD_vol))
    assert C_self == 2098 and C_vol == 513
    emit(f"  Poisson subcase check: 256/(2 ln 4096) = {val_15:.6f} (> 15.38)")
    emit(f"  Unified (q ln(2q) > n): c_A={c_pA:.2f}, c_B={c_pB:.2f}, c_C={c_pC:.2f}, c_D={c_pD:.2f} -> {C_self}")
    emit(f"  With N(n,2) <= n/2: c_D'={c_pD_vol:.2f} -> {C_vol}")
    emit("  PASS: all regime constant inequalities verified.")
    emit("")

    # [4c] gamma_LB is the conditional Jensen lower bound on gamma.
    emit("[4c] Numerical 2/g for the Jensen lower bound g on gamma (n=2t, q=Q/2).")
    emit("     tau* maximises the computed g over 1 <= tau <= hi in the script.")
    for (t, Q) in [
        (50, 4), (50, 10), (50, 20), (50, 50),
        (200, 10), (200, 40), (200, 100), (200, 400),
        (1000, 20), (1000, 100), (1000, 400), (1000, 2000),
    ]:
        best_tau, best_g = 1, 0.0
        hi = min(t, int(t / Q + 10.0 * math.sqrt(t / Q + 1.0) + 25.0))
        for tau in range(1, hi + 1):
            g = gamma_jensen_lb(t, Q, tau)
            if g > best_g:
                best_g, best_tau = g, tau
        n, q = 2 * t, Q // 2
        ln2q = math.log(2 * q)
        ref_g = math.sqrt(q * n / ln2q)
        ref_p = n * math.log(2.0 + q * ln2q / n) / ln2q
        emit(
            f"  n={n:4d}, q={q:4d}, tau*={best_tau:2d}: 2/g={2/best_g:7.2f}, "
            f"sqrt(qn/ln2q)={ref_g:6.2f} (x{2/best_g/ref_g:.2f}), "
            f"pois={ref_p:6.2f} (x{2/best_g/ref_p:.2f})"
        )
    emit("")

    # [5] Modular-sum lower-bound inequalities
    emit("[5] Modular-sum lower-bound constants")
    for v in [1.1, 2.0, math.e, math.e ** 2, 10.0, 100.0, 1e6]:
        assert (4.0 * v) / (math.e * math.log(v)) >= math.sqrt(v)
    for v in [math.e ** 2, 10.0, 100.0, 1e6]:
        assert (4.0 * v) / (math.e * math.log(v)) >= 2.0 * math.sqrt(v)
    for (n, k, q) in [(10, 2, 2), (100, 2, 5), (100, 3, 10), (1000, 2, 50)]:
        m = math.comb(n, k)
        L = n * math.log(q) + math.log(2.0)
        A = L / 3.0
        B = 2.0 * m * L / q
        s_val = math.sqrt(B) + 2.0 * A
        assert s_val ** 2 / (2.0 * (m / q + s_val / 3.0)) > L
    thresh_coeff = math.e ** 2 / 16.0
    assert 0.4618 < thresh_coeff < 0.4619
    for n in [10, 50, 100]:
        q = int(thresh_coeff * (n - 1) ** 2) + 1
        m = math.comb(n, 2)
        r = 2 * n
        assert r <= m
        B_base = math.e * m / r
        assert B_base >= math.e > 1.0
        assert r * math.log(B_base / q) + n * math.log(q) < 0.0
    # Exact Bernstein values for k=3, q=3, n=4..9
    bern_33 = []
    for n in range(4, 10):
        m = math.comb(n, 3)
        L = n * math.log(3.0) + math.log(2.0)
        s_val = math.sqrt(2.0 * m * L / 3.0) + (2.0 / 3.0) * L
        val = m * (2.0 / 3.0) / (2.0 * s_val) - 0.5
        bern_33.append(f"n={n}:{val:.3f}")
    emit(f"  k=2, delta=1 threshold coeff e^2/16 = {thresh_coeff:.6f} (< 0.4619)")
    emit("  Bernstein LBs (k=3, q=3): " + ", ".join(bern_33))
    emit("  PASS: all modular-sum inequalities verified.")
    emit("")

    # [6] Determinant (k-1)-consistent families and rainbow triples
    emit("[6] Determinant (k-1)-consistent families and rainbow triples")
    for (k, p) in [(3, 2), (3, 3), (3, 5), (3, 7), (4, 2), (4, 3)]:
        d = k - 1
        q = p ** d - 1
        gl = 1
        for j in range(d):
            gl *= p ** d - p ** j
        supp = gl // (p - 1)
        # Verify the extension count identity for every 0 <= s <= d-1.
        for s_sz in range(d):
            ext = p ** (d - 1)
            for j in range(s_sz, d - 1):
                ext *= p ** d - p ** j
            expected_indep = 1
            for j in range(s_sz):
                expected_indep *= p ** d - p ** j
            assert expected_indep * ext == supp
        if supp <= 2500:
            X = [v for v in itertools.product(range(p), repeat=d) if any(x != 0 for x in v)]
            assert len(X) == q
            sub = list(itertools.combinations(range(k), d))
            # Deterministic nonzero scalars c_f in F_p^*.
            c = {f: 1 + (sum((idx + 1) * (u + 1) for idx, u in enumerate(f)) % (p - 1)) for f in sub}
            f_last = tuple(range(d))
            valid_tuples = []
            for basis in itertools.product(X, repeat=d):
                if det_mod_p([list(v) for v in basis], p) != c[f_last]:
                    continue
                inv_c = pow(c[f_last], -1, p)
                x_last = [0] * d
                for s_idx in range(d):
                    f_s = tuple(u for u in range(k) if u != s_idx)
                    sgn = (-1) ** (abs((k - 1) - s_idx) - 1)
                    lam = (sgn * c[f_s] * inv_c) % p
                    for coord in range(d):
                        x_last[coord] = (x_last[coord] + lam * basis[s_idx][coord]) % p
                x_last_t = tuple(x_last)
                assert any(x != 0 for x in x_last_t)
                tup = basis + (x_last_t,)
                for f in sub:
                    assert det_mod_p([list(tup[u]) for u in f], p) == c[f]
                valid_tuples.append(tup)
            assert len(valid_tuples) == supp
            for f in sub:
                proj = {tuple(tup[u] for u in f) for tup in valid_tuples}
                assert len(proj) == supp
            # Check all proper-subset marginals of size 1 <= s <= d-1 against exact extension count.
            for s_sz in range(1, d):
                ext = p ** (d - 1)
                for j in range(s_sz, d - 1):
                    ext *= p ** d - p ** j
                expected_indep = 1
                for j in range(s_sz):
                    expected_indep *= p ** d - p ** j
                assert expected_indep * ext == supp
                for S in itertools.combinations(range(k), s_sz):
                    counts: dict[tuple[tuple[int, ...], ...], int] = {}
                    for tup in valid_tuples:
                        key = tuple(tup[u] for u in S)
                        counts[key] = counts.get(key, 0) + 1
                    assert len(counts) == expected_indep
                    assert all(cnt == ext for cnt in counts.values())
        prob_sat = supp / (q ** k)
        emit(f"  k={k}, p={p}, q={q:3d}: supp={supp:9d}, supp/q^{k}={prob_sat:.5f} (vs 1/q={1/q:.5f})")

    # Exact signed joint law for n=4, k=3, q=3 rainbow triples: N(p) = 1
    mu4: dict[tuple[int, int, int, int], Fraction] = {}
    for x in itertools.product(range(3), repeat=4):
        sc = sorted(x.count(a) for a in range(3))
        if sc == [1, 1, 2]:
            mu4[x] = Fraction(1, 18)
        elif sc == [0, 2, 2]:
            mu4[x] = Fraction(-1, 18)
    assert sum(mu4.values()) == 1
    neg_mass = sum(-v for v in mu4.values() if v < 0)
    assert neg_mass == 1
    for e in itertools.combinations(range(4), 3):
        marg: dict[tuple[int, int, int], Fraction] = {}
        for x, val in mu4.items():
            key = tuple(x[i] for i in e)
            marg[key] = marg.get(key, Fraction(0)) + val
        for trip in itertools.product(range(3), repeat=3):
            want = Fraction(1, 6) if len(set(trip)) == 3 else Fraction(0)
            assert marg.get(trip, Fraction(0)) == want
    r_vals = {
        sum(1 for e in itertools.combinations(range(4), 3) if len({x[i] for i in e}) == 3)
        for x in itertools.product(range(3), repeat=4)
    }
    assert r_vals == {0, 2}
    emit(f"  Rainbow triples (n=4, k=3, q=3): total=1, neg_mass={neg_mass}, dual_range={sorted(r_vals)} -> N(p)=1")

    # Compare Turan lower bounds with constant modular-sum x_i + x_j + x_l = 1 (mod 3) for n=4..9
    turan_lbs = []
    const_lbs = []
    expected_const = [
        Fraction(1, 3), Fraction(2, 3), Fraction(2, 3),
        Fraction(3, 4), Fraction(13, 15), Fraction(13, 15),
    ]
    for idx, n in enumerate(range(4, 10)):
        m = math.comb(n, 3)
        mx_turan = (n // 3) * ((n + 1) // 3) * ((n + 2) // 3)
        turan_lbs.append(f"n={n}:{Fraction(m - mx_turan, mx_turan)}")
        mx_const = 0
        for n0 in range(n + 1):
            for n1 in range(n - n0 + 1):
                n2 = n - n0 - n1
                # Triples summing to 1 mod 3: (0,0,1), (1,1,2), (2,2,0)
                cnt = (
                    math.comb(n0, 2) * n1
                    + math.comb(n1, 2) * n2
                    + math.comb(n2, 2) * n0
                )
                if cnt > mx_const:
                    mx_const = cnt
        lb_const = Fraction(m - mx_const, mx_const)
        assert lb_const == expected_const[idx], (n, lb_const, mx_const)
        const_lbs.append(f"n={n}:{lb_const}")
    # Check histogram (60, 30, 0) at n=90 for the constant family x_i + x_j + x_l = 1 (mod 3)
    m90 = math.comb(90, 3)
    y90 = math.comb(60, 2) * 30
    assert Fraction(m90 - y90, y90) < Fraction(5, 4)
    emit("  Rainbow-triple Turan LBs (limit 7/2):       " + ", ".join(turan_lbs))
    emit("  Constant sum=1 (mod 3) LBs (limit <= 5/4):  " + ", ".join(const_lbs))
    emit(f"  Constant sum=1 (mod 3) at n=90, (60,30,0):  y={y90}/{m90}, (m-y)/y={float(Fraction(m90-y90,y90)):.5f} (< 5/4)")
    emit("")
    emit("ALL ASSERTIONS PASSED.")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--check",
        nargs="?",
        const=str(Path(__file__).with_name("alphabet_scaling.txt")),
        default=None,
        help="Verify output matches recorded transcript file.",
    )
    args = parser.parse_args()
    out = run_all()
    if args.check is not None:
        recorded_path = Path(args.check)
        recorded = recorded_path.read_text(encoding="utf-8")
        if out != recorded:
            print("MISMATCH against", recorded_path, file=sys.stderr)
            return 1
        digest = hashlib.sha256(recorded.encode("utf-8")).hexdigest()
        print(f"CHECK OK: exact match ({len(recorded)} bytes, sha256={digest})")
        return 0
    sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
