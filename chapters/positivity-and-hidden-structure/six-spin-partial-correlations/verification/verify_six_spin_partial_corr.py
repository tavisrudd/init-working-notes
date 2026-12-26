#!/usr/bin/env python3
"""Exact-arithmetic verification bundle for six-spin partial correlations.

Self-contained, deterministic, single-threaded, pure Python stdlib script.
Every assertion uses exact int, fractions.Fraction, or Dual(Fraction)
arithmetic with zero floating-point numbers in any assertion or comparison.

Usage:
  python3 -B verify_six_spin_partial_corr.py            # print certificate
  python3 -B verify_six_spin_partial_corr.py --check    # compare byte-for-byte
"""

import itertools
import random
import sys
from fractions import Fraction
from pathlib import Path

EXPECTED_OUTPUT = Path(__file__).with_name("verify_six_spin_partial_corr.txt")


# ---------- Exact linear algebra (Bareiss det, adjugate inv, Sylvester SPD) ----------

def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def minor_matrix(mat, row_del, col_del):
    return [
        [mat[i][j] for j in range(len(mat)) if j != col_del]
        for i in range(len(mat)) if i != row_del
    ]


def det_bareiss(mat):
    """Exact determinant via Bareiss fraction-free elimination over Fraction."""
    n = len(mat)
    if n == 0:
        return Fraction(1)
    if n == 1:
        return mat[0][0]
    if n == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    a = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    prev_pivot = Fraction(1)
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = None
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap = r
                    break
            if swap is None:
                return Fraction(0)
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - a[i][k] * a[k][j]) / prev_pivot
        prev_pivot = piv
    return sign * a[n - 1][n - 1]


def inv_adjugate(mat):
    """Exact matrix inverse via adjugate / determinant."""
    n = len(mat)
    d = det_bareiss(mat)
    if d == 0:
        raise ValueError("singular matrix")
    inv = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            cof = det_bareiss(minor_matrix(mat, i, j))
            if (i + j) % 2 == 1:
                cof = -cof
            inv[j][i] = cof / d
    return inv


def mat_mul(a, b):
    r, m, c = len(a), len(b), len(b[0])
    return [[sum(a[i][k] * b[k][j] for k in range(m)) for j in range(c)] for i in range(r)]


def is_spd_sylvester(mat):
    n = len(mat)
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i][j] != mat[j][i]:
                return False
    for k in range(1, n + 1):
        lead = [row[:k] for row in mat[:k]]
        if det_bareiss(lead) <= 0:
            return False
    return True


def verify_inverse(mat, inv):
    n = len(mat)
    for i in range(n):
        for j in range(n):
            assert isinstance(mat[i][j], Fraction) and isinstance(inv[i][j], Fraction)
    prod = mat_mul(mat, inv)
    for i in range(n):
        for j in range(n):
            assert prod[i][j] == (1 if i == j else 0)


# ---------- Exact Ising builders (full 2^n state sum, cleared integer weights) ----------

def corr_from_tanh_edges(n, edges_dict):
    """Compute exact M using all 2^n states and cleared integer weights."""
    den = 1
    for t in edges_dict.values():
        tf = Fraction(t)
        d = tf.denominator
        den = den * (d // _gcd(den, d))
    edge_list = []
    for (u, v), t in edges_dict.items():
        tf = Fraction(t)
        if tf != 0:
            num = tf.numerator * (den // tf.denominator)
            edge_list.append((u, v, den + num, den - num))
    all_states = list(itertools.product((-1, 1), repeat=n))
    weights = []
    for s in all_states:
        w = 1
        for u, v, wp, wm in edge_list:
            w *= wp if s[u] == s[v] else wm
        weights.append(w)
    z_int = sum(weights)
    m = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        m[i][i] = Fraction(1)
        for j in range(i + 1, n):
            acc = 0
            for idx, s in enumerate(all_states):
                acc += weights[idx] * s[i] * s[j]
            c = Fraction(acc, z_int)
            m[i][j] = m[j][i] = c
    return m, weights, all_states


def corr_from_exp_weights(n, weights_by_state, states):
    """Compute exact M from arbitrary positive weights over all 2^n states."""
    z = Fraction(sum(weights_by_state))
    m = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            val = Fraction(
                sum(weights_by_state[k] * states[k][i] * states[k][j] for k in range(len(states)))
            ) / z
            m[i][j] = m[j][i] = val
    return m


def schur_2x2(m, a, b, r_verts):
    mr = [[m[i][j] for j in r_verts] for i in r_verts]
    mri = inv_adjugate(mr)
    verify_inverse(mr, mri)
    sig = {}
    for x in (a, b):
        for y in (a, b):
            sig[(x, y)] = m[x][y] - sum(
                m[x][r_verts[i]] * mri[i][j] * m[y][r_verts[j]]
                for i in range(len(r_verts)) for j in range(len(r_verts))
            )
    return sig


# ---------- Dual numbers over Fraction for exact first derivatives ----------

class Dual:
    __slots__ = ("val", "der")

    def __init__(self, val, der=0):
        self.val = Fraction(val)
        self.der = Fraction(der)

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val + o.val, self.der + o.der)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val - o.val, self.der - o.der)

    def __rsub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o.__sub__(self)

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val * o.val, self.val * o.der + self.der * o.val)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val / o.val, (self.der * o.val - self.val * o.der) / (o.val * o.val))

    def __rtruediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o.__truediv__(self)

    def __neg__(self):
        return Dual(-self.val, -self.der)


# ---------- 4-spin helpers (explicit 16-state ordering) ----------

S_REPS = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
T_REPS = [(-1, 1, 1, 1), (1, -1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1)]
ALL_16 = list(itertools.product((-1, 1), repeat=4))


def probs_from_pair_weights(p_tilde, q_tilde):
    total = sum(p_tilde) + sum(q_tilde)
    pmap = {}
    for k, sv in enumerate(S_REPS):
        prob = Fraction(p_tilde[k], 2) / total
        pmap[sv] = prob
        pmap[tuple(-x for x in sv)] = prob
    for k, tv in enumerate(T_REPS):
        prob = Fraction(q_tilde[k], 2) / total
        pmap[tv] = prob
        pmap[tuple(-x for x in tv)] = prob
    return pmap


def Q_via_8x8_block(pmap):
    feats = []
    for s in ALL_16:
        tau = s[0] * s[1] * s[2] * s[3]
        feats.append(list(s) + [tau * s[i] for i in range(4)])
    g = [[Fraction(0)] * 8 for _ in range(8)]
    for i in range(8):
        for j in range(i, 8):
            val = sum(pmap[ALL_16[idx]] * feats[idx][i] * feats[idx][j] for idx in range(16))
            g[i][j] = g[j][i] = val
    assert is_spd_sylvester(g)
    gi = inv_adjugate(g)
    verify_inverse(g, gi)
    qinv = [[gi[4 + i][4 + j] for j in range(4)] for i in range(4)]
    q = inv_adjugate(qinv)
    verify_inverse(qinv, q)
    return q, qinv


def H_and_six_Q_formulas(p_tilde, q_tilde):
    """Compute H = 64 Q^{-1} and all six closed-form pair formulas."""
    total = sum(p_tilde) + sum(q_tilde)
    r = [total / Fraction(x) for x in p_tilde]
    s = [total / Fraction(x) for x in q_tilde]
    h = [[Fraction(0)] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            h[i][j] = (
                sum(r[k] * S_REPS[k][i] * S_REPS[k][j] for k in range(4))
                + sum(s[k] * T_REPS[k][i] * T_REPS[k][j] for k in range(4))
            )
    dh = det_bareiss(h)
    assert dh > 0

    def q12_formula(rr, ss):
        return Fraction(1024) * (
            (rr[2] + rr[3] + ss[2] + ss[3]) * (ss[0] * ss[1] - rr[0] * rr[1])
            + (rr[0] + rr[1] + ss[0] + ss[1]) * (rr[2] * rr[3] - ss[2] * ss[3])
        ) / dh

    q_form = {
        (0, 1): q12_formula(r, s),
        (2, 3): q12_formula(r, [s[2], s[3], s[0], s[1]]),
        (0, 2): q12_formula([r[0], r[2], r[1], r[3]], [s[0], s[2], s[1], s[3]]),
        (1, 3): q12_formula([r[0], r[2], r[1], r[3]], [s[1], s[3], s[0], s[2]]),
        (0, 3): q12_formula([r[0], r[3], r[2], r[1]], [s[0], s[3], s[2], s[1]]),
        (1, 2): q12_formula([r[0], r[3], r[2], r[1]], [s[1], s[2], s[3], s[0]]),
    }
    return h, q_form, r, s, dh


def marginal_R4_probs(n, edges_dict, r_verts):
    _, weights, states = corr_from_tanh_edges(n, edges_dict)
    z = sum(weights)
    s_idx = {v: k for k, v in enumerate(S_REPS)}
    t_idx = {v: k for k, v in enumerate(T_REPS)}
    p_int = [0] * 4
    q_int = [0] * 4
    for idx, st in enumerate(states):
        sr = tuple(st[v] for v in r_verts)
        if sr in s_idx:
            p_int[s_idx[sr]] += weights[idx]
        elif tuple(-x for x in sr) in s_idx:
            p_int[s_idx[tuple(-x for x in sr)]] += weights[idx]
        elif sr in t_idx:
            q_int[t_idx[sr]] += weights[idx]
        else:
            q_int[t_idx[tuple(-x for x in sr)]] += weights[idx]
    return [Fraction(x, z) for x in p_int], [Fraction(x, z) for x in q_int]


def build_report():
    rng = random.Random(31415926)
    lines = []
    emit = lines.append

    emit("SIX-SPIN PARTIAL CORRELATIONS EXACT VERIFICATION")
    emit("================================================")
    emit("arithmetic=exact int/Fraction/Dual(Fraction), seed=31415926")
    emit("")

    # ------------------------------------------------------------------
    # [1] Refutation of non-ferromagnetic stability at n >= 6
    # ------------------------------------------------------------------
    emit("[1] Refutation family and witnesses (n >= 6, 7 edges)")
    for label, tf, tn, exp_sig, exp_k01, exp_q23 in [
        ("primary", Fraction(1, 2), Fraction(-1, 2), Fraction(-27, 3440), Fraction(64, 2025), Fraction(-1323, 3440)),
        ("secondary", Fraction(1, 3), Fraction(-1, 3), Fraction(-124, 129015), Fraction(183, 99200), Fraction(-4464, 14335)),
    ]:
        edges = {
            (2, 3): tn,
            (0, 3): tf, (0, 4): tf, (0, 5): tf,
            (1, 2): tf, (1, 4): tf, (1, 5): tf,
        }
        m, _, _ = corr_from_tanh_edges(6, edges)
        assert is_spd_sylvester(m)
        kinv = inv_adjugate(m)
        verify_inverse(m, kinv)
        sig = schur_2x2(m, 0, 1, (2, 3, 4, 5))
        det_sig = sig[(0, 0)] * sig[(1, 1)] - sig[(0, 1)] ** 2
        assert sig[(0, 1)] == exp_sig and sig[(0, 1)] < 0
        assert kinv[0][1] == exp_k01 and kinv[0][1] > 0
        assert -sig[(0, 1)] / det_sig == kinv[0][1]
        pt, qt = marginal_R4_probs(6, edges, (2, 3, 4, 5))
        assert pt[0] * pt[1] * pt[2] * pt[3] == qt[0] * qt[1] * qt[2] * qt[3]
        exp_4j23 = ((1 + tn) / (1 - tn)) ** 2
        assert (pt[0] * pt[1]) / (qt[0] * qt[1]) == exp_4j23
        assert (qt[2] * qt[3]) / (pt[2] * pt[3]) == exp_4j23
        qmat, _ = Q_via_8x8_block(probs_from_pair_weights(pt, qt))
        assert qmat[0][1] == exp_q23 and qmat[0][1] < 0
        if label == "primary":
            # Verify Z = 32 with sigma_0 = +1 fixed (64 over all states) in prod (1 + t_e s_u s_v) normalization
            states6 = list(itertools.product((-1, 1), repeat=6))
            z_all = Fraction(0)
            z_half = Fraction(0)
            for st in states6:
                w = Fraction(1)
                for (u, v), tv in edges.items():
                    w *= 1 + tv * st[u] * st[v]
                z_all += w
                if st[0] == 1:
                    z_half += w
            assert z_half == 32 and z_all == 64
        emit(
            f"  {label}: Sigma_01={sig[(0, 1)]}, (M^-1)_01={kinv[0][1]}, "
            f"Q_23={qmat[0][1]}, J^ind_23=0, K^eff=0"
        )

    # General positive even measure on R = {2,3,4,5}
    r4_rep = [(1,) + tail for tail in itertools.product((1, -1), repeat=3)]
    w_list = [50, 1, 2, 10, 1, 2, 10, 1]
    w_map = {r4_rep[k]: w_list[k] for k in range(8)}
    pt3 = [w_map[sv] for sv in S_REPS]
    qt3 = [w_map[tv] if tv[0] == 1 else w_map[tuple(-x for x in tv)] for tv in T_REPS]
    assert pt3 == [50, 10, 2, 10] and qt3 == [1, 1, 2, 1]
    # All 12 distinct local MTP_2 inequalities on an even four-spin law (2 per pair x 6 pairs)
    mtp2_flags = [
        pt3[0] * pt3[1] >= qt3[0] * qt3[1],  # (2,3) at (+,+)
        qt3[2] * qt3[3] >= pt3[2] * pt3[3],  # (2,3) at (-,+)
        pt3[0] * pt3[2] >= qt3[0] * qt3[2],  # (2,4) at (+,+)
        qt3[1] * qt3[3] >= pt3[1] * pt3[3],  # (2,4) at (-,+)
        pt3[0] * pt3[3] >= qt3[0] * qt3[3],  # (2,5) at (+,+)
        qt3[1] * qt3[2] >= pt3[1] * pt3[2],  # (2,5) at (-,+)
        pt3[0] * pt3[1] >= qt3[2] * qt3[3],  # (4,5) at (+,+)
        qt3[0] * qt3[1] >= pt3[2] * pt3[3],  # (4,5) at (+,-)
        pt3[0] * pt3[2] >= qt3[1] * qt3[3],  # (3,5) at (+,+)
        qt3[0] * qt3[2] >= pt3[1] * pt3[3],  # (3,5) at (+,-)
        pt3[0] * pt3[3] >= qt3[1] * qt3[2],  # (3,4) at (+,+)
        qt3[0] * qt3[3] >= pt3[1] * pt3[2],  # (3,4) at (+,-)
    ]
    assert mtp2_flags == [True, False] * 6
    q3, _ = Q_via_8x8_block(probs_from_pair_weights(pt3, qt3))
    assert q3[0][2] == Fraction(-1676, 36729) and q3[0][2] < 0
    states6 = list(itertools.product((-1, 1), repeat=6))
    ws6 = []
    for st in states6:
        sr = st[2:]
        if sr[0] == -1:
            sr = tuple(-x for x in sr)
        w = w_map[sr]
        for v in (3, 4, 5):
            w *= 5 if st[0] == st[v] else 3
        for v in (2, 3, 5):
            w *= 5 if st[1] == st[v] else 3
        ws6.append(w)
    m6_w3 = corr_from_exp_weights(6, ws6, states6)
    assert is_spd_sylvester(m6_w3)
    k6_w3 = inv_adjugate(m6_w3)
    verify_inverse(m6_w3, k6_w3)
    assert k6_w3[0][1] == Fraction(952756, 11756177527) and k6_w3[0][1] > 0
    emit(f"  even_measure_R: (M^-1)_01={k6_w3[0][1]}, MTP_2_fails=6/12, Q_24={q3[0][2]}")

    # Family spot checks, high-temperature check, asymmetric case, and n=7 pendant tree extension
    fam_cases = [
        (Fraction(1, 10), Fraction(-1, 10)),
        (Fraction(1, 5), Fraction(-1, 5)),
        (Fraction(2, 3), Fraction(-2, 3)),
        (Fraction(9, 10), Fraction(-9, 10)),
        (Fraction(9, 10), Fraction(-1, 100)),
        (Fraction(1, 100), Fraction(-1, 100)),
    ]
    for tf, tn in fam_cases:
        edges = {(2, 3): tn, (0, 3): tf, (0, 4): tf, (0, 5): tf, (1, 2): tf, (1, 4): tf, (1, 5): tf}
        m, _, _ = corr_from_tanh_edges(6, edges)
        kinv = inv_adjugate(m)
        verify_inverse(m, kinv)
        assert kinv[0][1] > 0
        if tf == Fraction(1, 100):
            ht_ratio = kinv[0][1] / (tf ** 7)
            assert abs(ht_ratio - 4) < Fraction(1, 100)
            emit(f"  ht_ratio(t=1/100): {ht_ratio}")
    edges_asym = {
        (2, 3): Fraction(-1, 50),
        (0, 3): Fraction(1, 7), (0, 4): Fraction(4, 5), (0, 5): Fraction(2, 3),
        (1, 2): Fraction(5, 6), (1, 4): Fraction(1, 3), (1, 5): Fraction(3, 4),
    }
    m_asym, _, _ = corr_from_tanh_edges(6, edges_asym)
    k_asym = inv_adjugate(m_asym)
    verify_inverse(m_asym, k_asym)
    assert k_asym[0][1] > 0
    edges_n7 = dict(edges_asym)
    edges_n7[(4, 6)] = Fraction(2, 5)
    m_n7, _, _ = corr_from_tanh_edges(7, edges_n7)
    k_n7 = inv_adjugate(m_n7)
    verify_inverse(m_n7, k_n7)
    assert k_n7[0][1] == k_asym[0][1] and k_n7[0][1] > 0
    emit(f"  family_cases=6/6, asym_ok=True, n7_pendant_matches_n6={k_n7[0][1] == k_asym[0][1]}")
    emit("")

    # ------------------------------------------------------------------
    # [2] Cubic-residual covariance matrix Q: inversion, 6 pairs, Q^-1 signs
    # ------------------------------------------------------------------
    emit("[2] Quartic structure: Q^-1 = (1/64) H, 6 pair formulas, Q^-1 mixed signs")
    for _ in range(40):
        pt = [rng.randint(1, 40) for _ in range(4)]
        qt = [rng.randint(1, 40) for _ in range(4)]
        qmat, qinv = Q_via_8x8_block(probs_from_pair_weights(pt, qt))
        hmat, qform, _, _, _ = H_and_six_Q_formulas(pt, qt)
        for i in range(4):
            for j in range(4):
                assert 64 * qinv[i][j] == hmat[i][j]
        for (i, j), val in qform.items():
            assert qmat[i][j] == val

    e_asym_k4 = {
        (0, 1): Fraction(4, 5), (0, 2): Fraction(1, 10), (0, 3): Fraction(4, 5),
        (1, 2): Fraction(4, 5), (1, 3): Fraction(1, 10), (2, 3): Fraction(4, 5),
    }
    pt_k4, qt_k4 = marginal_R4_probs(4, e_asym_k4, (0, 1, 2, 3))
    q_k4, qi_k4 = Q_via_8x8_block(probs_from_pair_weights(pt_k4, qt_k4))
    assert all(q_k4[i][j] > 0 for i in range(4) for j in range(4))
    assert qi_k4[0][1] < 0 and qi_k4[0][2] > 0
    min_qk4 = min(q_k4[i][j] for i in range(4) for j in range(4))
    emit(f"  random_even=40/40, asym_K4: min_Q={min_qk4}, (Q^-1)_01={qi_k4[0][1]}, (Q^-1)_02={qi_k4[0][2]}")
    emit("")

    # ------------------------------------------------------------------
    # [3] Mixed-sign pairwise sign law and Z_16 vs Z_8 normalization
    # ------------------------------------------------------------------
    emit("[3] Pairwise sign law and normalization factors")
    pool_ej = [Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(1), Fraction(3, 2), Fraction(2), Fraction(3)]
    for _ in range(80):
        ej = {(i, j): rng.choice(pool_ej) for i, j in itertools.combinations(range(4), 2)}
        w16 = {}
        for s in ALL_16:
            w = Fraction(1)
            for (i, j), val in ej.items():
                w *= val if s[i] == s[j] else Fraction(1) / val
            w16[s] = w
        z16 = sum(w16.values())
        z8 = z16 / 2
        pt = [2 * w16[sv] / z16 for sv in S_REPS]
        qt = [2 * w16[tv] / z16 for tv in T_REPS]
        _, qform, r, s, _ = H_and_six_Q_formulas(pt, qt)
        sinh_2j12 = (ej[(0, 1)] ** 2 - ej[(0, 1)] ** -2) / 2
        exp_m2j34 = ej[(2, 3)] ** -2
        exp_p2j34 = ej[(2, 3)] ** 2
        assert s[0] * s[1] - r[0] * r[1] == (z16 ** 2 / 2) * exp_m2j34 * sinh_2j12
        assert r[2] * r[3] - s[2] * s[3] == (z16 ** 2 / 2) * exp_p2j34 * sinh_2j12
        assert s[0] * s[1] - r[0] * r[1] == 2 * (z8 ** 2) * exp_m2j34 * sinh_2j12
        for (i, j), val in qform.items():
            sj = (ej[(i, j)] > 1) - (ej[(i, j)] < 1)
            sq = (val > 0) - (val < 0)
            assert sj == sq
    emit("  mixed_sign_models=80/80 (480/480 signs), Z_16^2/2 == 2 Z_8^2 exact")
    emit("")

    # ------------------------------------------------------------------
    # [4] MTP_2, effective coupling 16 J^eff, strictness iff, K_4 with Q > 0
    # ------------------------------------------------------------------
    emit("[4] MTP_2, effective couplings, four-replica strictness iff, K_4 witness")
    e_k4_all = {p: Fraction(1, 2) for p in itertools.combinations(range(4), 2)}
    pt_k4a, qt_k4a = marginal_R4_probs(4, e_k4_all, (0, 1, 2, 3))
    assert pt_k4a[0] * pt_k4a[1] * pt_k4a[2] * pt_k4a[3] == qt_k4a[0] * qt_k4a[1] * qt_k4a[2] * qt_k4a[3]
    q_k4a, _ = Q_via_8x8_block(probs_from_pair_weights(pt_k4a, qt_k4a))
    assert all(q_k4a[i][j] > 0 for i in range(4) for j in range(4))
    min_qk4a = min(q_k4a[i][j] for i in range(4) for j in range(4))

    ej12, ej34, eK = Fraction(2), Fraction(3, 2), Fraction(4, 5)
    w_16j = {
        s: (ej12 if s[0] == s[1] else 1 / ej12)
        * (ej34 if s[2] == s[3] else 1 / ej34)
        * (eK if s[0] * s[1] * s[2] * s[3] == 1 else 1 / eK)
        for s in ALL_16
    }
    prod_4 = Fraction(1)
    for s3, s4 in itertools.product((-1, 1), repeat=2):
        prod_4 *= (w_16j[(1, 1, s3, s4)] * w_16j[(-1, -1, s3, s4)]) / (
            w_16j[(1, -1, s3, s4)] * w_16j[(-1, 1, s3, s4)]
        )
    assert prod_4 == ej12 ** 16 and prod_4 != ej12 ** 8

    tpool = [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)]
    for ntot, trials in [(5, 60), (6, 60)]:
        strict_ct = 0
        eq_ct = 0
        for _ in range(trials):
            edges = {p: rng.choice(tpool) for p in itertools.combinations(range(ntot), 2)}
            pt, qt = marginal_R4_probs(ntot, edges, (0, 1, 2, 3))
            p_num = pt[0] * pt[1] * pt[2] * pt[3]
            p_den = qt[0] * qt[1] * qt[2] * qt[3]
            hid_verts = list(range(4, ntot))
            seen = set()
            touches_all = False
            for h in hid_verts:
                if h in seen:
                    continue
                stack = [h]
                comp = set()
                while stack:
                    u = stack.pop()
                    if u in comp:
                        continue
                    comp.add(u)
                    seen.add(u)
                    for v in hid_verts:
                        if v != u and edges.get((min(u, v), max(u, v)), 0) > 0 and v not in comp:
                            stack.append(v)
                adj_r = {r for r in range(4) if any(edges.get((r, u), 0) > 0 for u in comp)}
                if len(adj_r) == 4:
                    touches_all = True
            assert p_num <= p_den
            assert (p_num < p_den) == touches_all
            if touches_all:
                strict_ct += 1
            else:
                eq_ct += 1
            qmat, _ = Q_via_8x8_block(probs_from_pair_weights(pt, qt))
            for i in range(4):
                for j in range(4):
                    assert qmat[i][j] >= 0
                    if touches_all:
                        assert qmat[i][j] > 0
        emit(f"  K_{ntot}_R4={trials}/{trials} (strict={strict_ct}, eq={eq_ct}, iff_exact=True)")
    emit(f"  K4_no_hidden_min_Q={min_qk4a}, 16_J_eff_exact=True")
    emit("")

    # ------------------------------------------------------------------
    # [5] Non-MTP_2 regime (J >= 0, K <= 0), exact equality iff, K > 0 witness
    # ------------------------------------------------------------------
    emit("[5] Non-MTP_2 regime (K <= 0), equality iff, K > 0 counterexample")
    pool_ge1 = [Fraction(1), Fraction(6, 5), Fraction(3, 2), Fraction(2)]
    ch = lambda x: (x + 1 / x) / 2
    sh = lambda x: (x - 1 / x) / 2
    for _ in range(80):
        eA, eB, eC, eD, eE, eF, eL = [rng.choice(pool_ge1) for _ in range(7)]
        w16 = {
            s: (eA if s[0] * s[1] == 1 else 1 / eA)
            * (eB if s[2] * s[3] == 1 else 1 / eB)
            * (eC if s[0] * s[2] == 1 else 1 / eC)
            * (eD if s[1] * s[3] == 1 else 1 / eD)
            * (eE if s[0] * s[3] == 1 else 1 / eE)
            * (eF if s[1] * s[2] == 1 else 1 / eF)
            * (1 / eL if s[0] * s[1] * s[2] * s[3] == 1 else eL)
            for s in ALL_16
        }
        z16 = sum(w16.values())
        z8 = z16 / 2
        pt = [2 * w16[sv] / z16 for sv in S_REPS]
        qt = [2 * w16[tv] / z16 for tv in T_REPS]
        _, qform, _, _, dh = H_and_six_Q_formulas(pt, qt)
        ep = eC * eD * eE * eF
        eq = eC * eD / (eE * eF)
        eu = eC * eE / (eD * eF)
        ev = eC * eF / (eD * eE)
        esig = (eL * eA) ** 2
        edel = (eL / eA) ** 2
        t1 = eL * ((eB / eA) * sh(esig) * ch(ep) - (eA / eB) * sh(edel) * ch(eq))
        t2 = (1 / eL) * ((eB * eA) * sh(esig) * ch(eu) - (1 / (eA * eB)) * sh(edel) * ch(ev))
        assert qform[(0, 1)] == (Fraction(512) * z16 ** 3 / dh) * (t1 + t2)
        assert qform[(0, 1)] == (Fraction(4096) * z8 ** 3 / dh) * (t1 + t2)
        assert qform[(0, 1)] >= 0
        should_be_zero = (
            (eA == 1)
            if eL == 1
            else (eA == 1 and eB == 1 and ((eC == 1 and eD == 1) or (eE == 1 and eF == 1)))
        )
        assert (qform[(0, 1)] == 0) == should_be_zero

    eE, eF, eL = Fraction(2), Fraction(3), Fraction(5, 2)
    w_aeq = {
        s: (eE if s[0] * s[3] == 1 else 1 / eE)
        * (eF if s[1] * s[2] == 1 else 1 / eF)
        * (1 / eL if s[0] * s[1] * s[2] * s[3] == 1 else eL)
        for s in ALL_16
    }
    z_aeq = sum(w_aeq.values())
    q_aeq, _ = Q_via_8x8_block({s: w / z_aeq for s, w in w_aeq.items()})
    assert q_aeq[0][1] == 0 and q_aeq[2][3] == 0 and q_aeq[0][3] > 0 and q_aeq[1][2] > 0

    w_kp = {
        s: (Fraction(3, 2) if s[0] * s[1] * s[2] * s[3] == 1 else Fraction(1, 2))
        * (Fraction(11, 10) if s[0] * s[1] == 1 else Fraction(9, 10))
        for s in ALL_16
    }
    z_kp = sum(w_kp.values())
    q_kp, _ = Q_via_8x8_block({s: w / z_kp for s, w in w_kp.items()})
    assert q_kp[2][3] == Fraction(-99, 2660) and q_kp[2][3] < 0
    emit(f"  non_MTP2=80/80, asym_eq=(0,0,{q_aeq[0][3]},{q_aeq[1][2]}), K_pos_Q34={q_kp[2][3]}")
    emit("")

    # ------------------------------------------------------------------
    # [6] Obstructions, derivative identity, Gram-Schmidt, T_1<0, separation witness, O(v^2)
    # ------------------------------------------------------------------
    emit("[6] Cubic obstructions, derivative identity, Gram-Schmidt, separation, O(v^2)")

    def cubic_coeffs_from_ts(ts):
        chis = [(s[1] * s[2] * s[3], s[0] * s[2] * s[3], s[0] * s[1] * s[3], s[0] * s[1] * s[2]) for s in ALL_16]
        fs = []
        for s in ALL_16:
            pp, mm = Fraction(1), Fraction(1)
            for si, ti in zip(s, ts):
                pp *= 1 + ti * si
                mm *= 1 - ti * si
            fs.append((pp - mm) / (pp + mm))
        return [sum(chis[i][k] * fs[i] for i in range(16)) / 16 for k in range(4)]

    ka = cubic_coeffs_from_ts([Fraction(19, 20), Fraction(7, 10), Fraction(7, 10), Fraction(7, 10)])
    kb = cubic_coeffs_from_ts([Fraction(0), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)])
    kdot = sum(x * y for x, y in zip(ka, kb))
    assert ka[0] == Fraction(1417962000, 12430754617)
    assert ka[1] == ka[2] == ka[3] == Fraction(-6454084000, 37292263851)
    assert kb == [Fraction(-1, 7), Fraction(0), Fraction(0), Fraction(0)]
    assert kdot == Fraction(-202566000, 12430754617)
    emit(f"  ka_0={ka[0]}, ka_1={ka[1]}, kb_0={kb[0]}, ka.kb={kdot}")

    # Exact dual-number check of kappa_{a,0} = d K^eff_{1234} / d J_{a,0} with a hidden spin
    e_a = [Fraction(3), Fraction(2), Fraction(3, 2), Fraction(2)]
    e_h = [Fraction(2), Fraction(1), Fraction(3, 2), Fraction(5, 4)]
    e_ah = Fraction(3, 2)
    lhs_sum = Fraction(0)
    rhs_sum = Fraction(0)
    for sr in ALL_16:
        z_d = Dual(0, 0)
        num_sa = Fraction(0)
        for sa, sh_sp in itertools.product((-1, 1), repeat=2):
            w = Dual(1, 0)
            for k in range(4):
                ek = Dual(e_a[k], e_a[k]) if k == 0 else Dual(e_a[k], 0)
                w = w * (ek if sa == sr[k] else (1 / ek))
                eh = e_h[k]
                w = w * (eh if sh_sp == sr[k] else (1 / eh))
            w = w * (e_ah if sa == sh_sp else (1 / e_ah))
            z_d = z_d + w
            num_sa += sa * w.val
        tau = sr[0] * sr[1] * sr[2] * sr[3]
        chi0 = sr[1] * sr[2] * sr[3]
        lhs_sum += tau * (z_d.der / z_d.val)
        rhs_sum += chi0 * (num_sa / z_d.val)
    assert lhs_sum / 16 == rhs_sum / 16
    emit(f"  dual_dKeff_dJ={lhs_sum / 16} (matches kappa_a0 exact)")

    # Gram-Schmidt identity on 25 K_6 models
    def gs_quantities(edges):
        m, weights, states = corr_from_tanh_edges(6, edges)
        sig6 = schur_2x2(m, 0, 1, (2, 3, 4, 5))
        sig55 = schur_2x2(m, 5, 5, (2, 3, 4))[(5, 5)]
        m_sub_s = [[m[i][j] for j in (2, 3, 4)] for i in (2, 3, 4)]
        mi_s = inv_adjugate(m_sub_s)
        z = sum(weights)
        s3_list = list(itertools.product((-1, 1), repeat=3))
        c_mat = {(x, y): Fraction(0) for x in (0, 1, 5) for y in (0, 1, 5)}
        alpha = {x: Fraction(0) for x in (0, 1, 5)}
        ps_map = {}
        for ss in s3_list:
            idx_s = [k for k, st in enumerate(states) if (st[2], st[3], st[4]) == ss]
            zs = sum(weights[k] for k in idx_s)
            ps = Fraction(zs, z)
            ex = {x: Fraction(sum(weights[k] * states[k][x] for k in idx_s), zs) for x in (0, 1, 5)}
            chi = ss[0] * ss[1] * ss[2]
            for x in (0, 1, 5):
                alpha[x] += chi * ex[x] / 8
                for y in (0, 1, 5):
                    exy = Fraction(sum(weights[k] * states[k][x] * states[k][y] for k in idx_s), zs)
                    c_mat[(x, y)] += ps * (exy - ex[x] * ex[y])
            ps_map[ss] = ps
        e_chi_s = [sum(ps_map[ss] * ss[0] * ss[1] * ss[2] * ss[j] for ss in s3_list) for j in range(3)]
        v_chi = 1 - sum(e_chi_s[i] * mi_s[i][j] * e_chi_s[j] for i in range(3) for j in range(3))
        t1 = c_mat[(0, 1)] * c_mat[(5, 5)] - c_mat[(0, 5)] * c_mat[(1, 5)]
        f3a = alpha[0] * c_mat[(5, 5)] - alpha[5] * c_mat[(0, 5)]
        f3b = alpha[1] * c_mat[(5, 5)] - alpha[5] * c_mat[(1, 5)]
        rhs = (1 + alpha[5] ** 2 * v_chi / c_mat[(5, 5)]) * t1 + (v_chi / c_mat[(5, 5)]) * f3a * f3b
        assert sig6[(0, 1)] * sig55 == rhs
        return sig6[(0, 1)], t1, f3a, f3b

    for _ in range(25):
        edges = {p: rng.choice([Fraction(0), Fraction(1, 2), Fraction(4, 5)]) for p in itertools.combinations(range(6), 2)}
        for v in range(6):
            edges[(min(v, (v + 1) % 6), max(v, (v + 1) % 6))] = Fraction(1, 2)
        gs_quantities(edges)

    # Explicit 2-cutset {2,5} cancellation witness (Sigma_01 = 0, T_1 < 0, F_3a = F_3b < 0)
    e_cut = {
        (0, 2): Fraction(1, 2), (0, 4): Fraction(1, 2), (0, 5): Fraction(1, 2),
        (1, 2): Fraction(1, 2), (1, 3): Fraction(1, 2), (1, 5): Fraction(1, 2),
        (5, 2): Fraction(1, 2), (5, 3): Fraction(1, 2), (5, 4): Fraction(1, 2),
    }
    sig_cut, t1_cut, f3a_cut, f3b_cut = gs_quantities(e_cut)
    assert sig_cut == 0 and t1_cut < 0 and f3a_cut < 0 and f3b_cut < 0
    # True 2-cutset {2,5} with 0~{2,4,5}, 1~{2,5}: T_1 = T_2 = 0 identically
    e_cut2 = {
        (0, 2): Fraction(1, 2), (0, 4): Fraction(1, 2), (0, 5): Fraction(1, 2),
        (1, 2): Fraction(1, 2), (1, 5): Fraction(1, 2),
        (5, 2): Fraction(1, 2), (5, 3): Fraction(1, 2), (5, 4): Fraction(1, 2),
    }
    sig_cut2, t1_cut2, f3a_cut2, f3b_cut2 = gs_quantities(e_cut2)
    assert sig_cut2 == 0 and t1_cut2 == 0 and f3b_cut2 == 0
    emit(f"  GS=25/25, cutset_cancel=(Sigma={sig_cut}, T1={t1_cut}, F3a={f3a_cut}, F3b={f3b_cut}), cutset_zero=({sig_cut2},{t1_cut2},{f3b_cut2})")

    # Missing-separation witness: V=W, edge (0,1) present, N(1) cap R = {2,3,4}, all four kappa_1 < 0
    e_sep = {
        (0, 1): Fraction(1, 2),
        (0, 2): Fraction(1, 2), (0, 3): Fraction(1, 2), (0, 4): Fraction(1, 2), (0, 5): Fraction(1, 2),
        (1, 2): Fraction(1, 2), (1, 3): Fraction(1, 2), (1, 4): Fraction(1, 2),
    }
    _, w_sep, st_sep = corr_from_tanh_edges(6, e_sep)
    kb_sep = [Fraction(0)] * 4
    for sr in ALL_16:
        idx_r = [k for k, st in enumerate(st_sep) if st[2:] == sr]
        zr = sum(w_sep[k] for k in idx_r)
        eb = Fraction(sum(w_sep[k] * st_sep[k][1] for k in idx_r), zr)
        tau = sr[0] * sr[1] * sr[2] * sr[3]
        for k in range(4):
            kb_sep[k] += (tau * sr[k]) * eb / 16
    assert all(x < 0 for x in kb_sep)
    emit(f"  missing_sep_kappa_1=({kb_sep[0]}, {kb_sep[1]}, {kb_sep[2]}, {kb_sep[3]})")

    # Small-v O(v^2) Walsh expansion identity (with explicit B_0..B_3)
    s3_reps = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    betas = [Fraction(11), Fraction(13), Fraction(17), Fraction(19)]
    b0 = sum(betas)
    b1 = sum(s3_reps[j][0] * betas[j] for j in range(4))
    b2 = sum(s3_reps[j][1] * betas[j] for j in range(4))
    b3 = sum(s3_reps[j][2] * betas[j] for j in range(4))
    for k in (0, 1):
        def coeff(a_i, b_i):
            return sum(
                2 * (s3_reps[k][a_i] * s3_reps[k][b_i] - s3_reps[j][a_i] * s3_reps[j][b_i]) * betas[j]
                for j in range(4)
            )
        if k == 0:
            assert coeff(0, 1) == 2 * (b0 - b3)
            assert coeff(0, 2) == 2 * (b0 - b2)
            assert coeff(1, 2) == 2 * (b0 - b1)
        else:
            assert coeff(0, 1) == -2 * (b0 + b3) == -4 * (betas[0] + betas[3])
            assert coeff(0, 2) == -2 * (b0 + b2) == -4 * (betas[0] + betas[2])
            assert coeff(1, 2) == 2 * (b0 - b1) == 4 * (betas[2] + betas[3])
    emit("  walsh_O_v2_identity=exact")
    emit("")

    # ------------------------------------------------------------------
    # [7] Pointwise cubic-ratio theorem (no extra hidden spins) & non-planar corollary
    # ------------------------------------------------------------------
    emit("[7] Pointwise cubic-ratio theorem and non-planar n=6 corollary")

    def tanh_from_x(x):
        return (1 - x) / (1 + x)

    def alphas_from_x(x1, x2, x3):
        return [
            tanh_from_x(x1 * x2 * x3),
            tanh_from_x(x1 / (x2 * x3)),
            tanh_from_x(x2 / (x1 * x3)),
            tanh_from_x(x3 / (x1 * x2)),
        ]

    for x1, x2, x3 in [
        (Fraction(1, 2), Fraction(2, 3), Fraction(3, 4)),
        (Fraction(1, 3), Fraction(1, 2), Fraction(2, 5)),
        (Fraction(1), Fraction(1, 2), Fraction(1, 3)),
        (Fraction(1, 2), Fraction(1), Fraction(1, 3)),
        (Fraction(1, 2), Fraction(1, 3), Fraction(1)),
    ]:
        al = alphas_from_x(x1, x2, x3)
        p = x1 * x2 * x3
        d = x2 * x3 + x1
        assert (
            al[0] + (al[1] + al[0] ** 2) / (1 + al[1]) + (al[2] - al[0] ** 2) / (1 - al[2])
            + (al[3] - al[0] ** 2) / (1 - al[3])
            == -2 * x1 ** 2 * (1 - x2 ** 2) * (1 - x3 ** 2) / ((1 + p) ** 2)
        )
        assert (
            al[1] + (al[0] + al[1] ** 2) / (1 + al[0]) + (al[2] - al[1] ** 2) / (1 - al[2])
            + (al[3] - al[1] ** 2) / (1 - al[3])
            == -2 * x1 ** 2 * (1 - x2 ** 2) * (1 - x3 ** 2) / (d ** 2)
        )
        assert (
            al[1] + (al[0] + al[1] ** 2) / (1 + al[0]) + (al[2] + al[1] ** 2) / (1 + al[2])
            + (al[3] - al[1] ** 2) / (1 - al[3])
            == -2 * x2 ** 2 * (1 - x1 ** 2) * (1 - x3 ** 2) / (d ** 2)
        )
        assert (
            al[1] + (al[0] + al[1] ** 2) / (1 + al[0]) + (al[2] - al[1] ** 2) / (1 - al[2])
            + (al[3] + al[1] ** 2) / (1 + al[3])
            == -2 * x3 ** 2 * (1 - x1 ** 2) * (1 - x2 ** 2) / (d ** 2)
        )

    for k, eps in [
        (0, (0, 1, -1, -1)),
        (1, (1, 0, -1, -1)),
        (1, (1, 0, 1, -1)),
        (1, (1, 0, -1, 1)),
    ]:
        al = alphas_from_x(Fraction(1, 2), Fraction(2, 3), Fraction(3, 5))
        tau_val = Fraction(3, 7)
        td = Dual(tau_val, 1)
        f_d = Dual(al[k], 0)
        for j in range(4):
            if j != k:
                f_d = f_d + (al[j] + eps[j] * td * (al[k] ** 2)) / (1 + eps[j] * td * al[j])
        d1_d = Dual(0, 0)
        for j in range(4):
            if j != k:
                den = 1 + eps[j] * td * al[j]
                d1_d = d1_d + (eps[j] * (al[k] ** 2 - al[j] ** 2)) / (den * den)
        assert f_d.der == d1_d.val
        formula_half_d2 = sum(
            -(eps[j] * (al[k] ** 2 - al[j] ** 2) / (1 + eps[j] * tau_val * al[j]) ** 2)
            * (eps[j] * al[j] / (1 + eps[j] * tau_val * al[j]))
            for j in range(4) if j != k
        )
        assert d1_d.der == 2 * formula_half_d2

    x_pool = [Fraction(1, 5), Fraction(2, 5), Fraction(2, 3), Fraction(4, 5), Fraction(1)]
    t_pool_01 = [Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)]
    for _ in range(120):
        x1, x2, x3 = [rng.choice(x_pool) for _ in range(3)]
        y1, y2, y3 = [rng.choice(x_pool) for _ in range(3)]
        t = rng.choice(t_pool_01)
        al = alphas_from_x(x1, x2, x3)
        be = alphas_from_x(y1, y2, y3)
        n_pos_v = sum(1 for x in (x1, x2, x3) if x < 1)
        for k in range(4):
            fk = sum((al[j] + t * al[k] ** 2 * be[j]) / (1 + t * al[j] * be[j]) for j in range(4))
            assert fk <= 0
            if n_pos_v == 3:
                assert fk < 0
            if n_pos_v <= 1:
                assert fk == 0

    cor_edges = {
        (2, 3): Fraction(-1, 2), (2, 4): Fraction(-1, 3), (3, 4): Fraction(2, 3),
        (2, 5): Fraction(1, 2), (3, 5): Fraction(2, 5), (4, 5): Fraction(3, 4),
        (0, 2): Fraction(1, 3), (0, 3): Fraction(4, 5), (0, 4): Fraction(1, 2), (0, 5): Fraction(3, 5),
        (1, 2): Fraction(2, 5), (1, 3): Fraction(1, 2), (1, 4): Fraction(7, 10),
    }
    m_cor, _, _ = corr_from_tanh_edges(6, cor_edges)
    assert is_spd_sylvester(m_cor)
    k_cor = inv_adjugate(m_cor)
    verify_inverse(m_cor, k_cor)
    assert k_cor[0][1] < 0
    k_cor_num_digits = len(str(abs(k_cor[0][1].numerator)))
    k_cor_den_digits = len(str(k_cor[0][1].denominator))
    # Also verify exact decimal truncation to 6 places purely via integer arithmetic
    scaled = (-k_cor[0][1].numerator * 1000000) // k_cor[0][1].denominator
    emit(f"  endpoints=4/4, dual_Psi=4/4, tuples=120x4_exact")
    emit(f"  nonplanar_13edge: (M^-1)_01_neg=True, digits={k_cor_num_digits}/{k_cor_den_digits}, approx=-{scaled // 1000000}.{scaled % 1000000:06d}")
    # Also include exact K_6 \ {(0,1),(1,5)} small-denominator witness with mixed-sign S={2,3,4}
    cor_small = {
        (2, 3): Fraction(-1, 2), (2, 4): Fraction(-1, 2), (3, 4): Fraction(1, 2),
        (2, 5): Fraction(1, 2), (3, 5): Fraction(1, 2), (4, 5): Fraction(1, 2),
        (0, 2): Fraction(1, 2), (0, 3): Fraction(1, 2), (0, 4): Fraction(1, 2), (0, 5): Fraction(1, 2),
        (1, 2): Fraction(1, 2), (1, 3): Fraction(1, 2), (1, 4): Fraction(1, 2),
    }
    m_cs, _, _ = corr_from_tanh_edges(6, cor_small)
    assert is_spd_sylvester(m_cs)
    k_cs = inv_adjugate(m_cs)
    verify_inverse(m_cs, k_cs)
    assert k_cs[0][1] < 0
    emit(f"  nonplanar_13edge_half: (M^-1)_01={k_cs[0][1]}")
    # And check the contrast: flip one edge between 4 (vertex 5) and S to -1/2
    cor_flip = dict(cor_small)
    cor_flip[(2, 5)] = Fraction(-1, 2)
    cor_flip[(2, 3)] = Fraction(1, 2)
    cor_flip[(2, 4)] = Fraction(1, 2)
    m_cf, _, _ = corr_from_tanh_edges(6, cor_flip)
    k_cf = inv_adjugate(m_cf)
    verify_inverse(m_cf, k_cf)
    emit(f"  contrast_flip_25: (M^-1)_01={k_cf[0][1]}")
    emit("")
    emit("STATUS: ALL EXACT-ARITHMETIC ASSERTIONS PASSED")
    return "\n".join(lines) + "\n"


def main():
    output = build_report()
    if "--check" in sys.argv[1:]:
        expected = EXPECTED_OUTPUT.read_text()
        if output != expected:
            print("CHECK FAILED: output differs from recorded file", file=sys.stderr)
            sys.exit(1)
        print(f"CHECK OK: {len(output.encode())} bytes exact match")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
