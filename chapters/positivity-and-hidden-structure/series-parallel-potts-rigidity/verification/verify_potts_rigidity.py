#!/usr/bin/env python3
"""Deterministic verification bundle for series-parallel Potts rigidity and multi-terminal gluing.

Pure Python 3 standard library, single-threaded, zero external dependencies.
Supports `--check` to regenerate output in memory and verify byte equality
against `verify_potts_rigidity.txt`.

Sections:
  1. 2-terminal series-parallel algebra: 2D bilinear (B_P, B_S) and F_q^2 = q I,
     q=1 1D polynomial collapse, Kramers-Wannier duality D_q, P^1 cross-ratio CR=1-q,
     exponential decay samples and finite zero at q=3, local 3-jet and 2-jet samples.
  2. Minimal linear covariance projection d_min = rank(Cov(U, V)) via W^T = A^+ U_0
     (including rank-deficient A tests and a rank-deficient Ising rational W_F test).
  3. General pairwise ferromagnetic Ising odd-sector rank = 2^{s-1} (s=1..5)
     and uniform-coupling odd-subset top-Walsh coefficient alpha_{2m+1}(J_0).
  4. Generalized s-terminal even-sector gluing (s=3,4), rimless star K_{1,s} and rimmed
     wheel W_s even-sector rank 2^{s-1} (s=3,4,5), Potts/FK Bell, Catalan, q-restricted
     ranks (including the single-block non-crossing q=2 basis and q=3, s=2..7), and
     electrical Laplacian dimensions.
"""

from contextlib import redirect_stdout
from fractions import Fraction
import hashlib
import io
import itertools
import math
import pathlib
import random
import sys

MOD1 = 1000000007
MOD2 = 998244353


# =====================================================================
# Exact linear algebra helpers (Fraction and mod p)
# =====================================================================

def mat_T(X):
    if not X:
        return []
    return [[X[i][j] for i in range(len(X))] for j in range(len(X[0]))]


def frac_matmul(A, B):
    r, k, c = len(A), len(B), len(B[0])
    out = [[Fraction(0)] * c for _ in range(r)]
    for i in range(r):
        for m in range(k):
            aim = A[i][m]
            if aim:
                for j in range(c):
                    bmj = B[m][j]
                    if bmj:
                        out[i][j] += aim * bmj
    return out


def frac_inv(A):
    n = len(A)
    M = [
        [Fraction(A[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        assert piv is not None, "Singular matrix"
        M[i], M[piv] = M[piv], M[i]
        inv = Fraction(1) / M[i][i]
        M[i] = [x * inv for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                fac = M[r][i]
                M[r] = [M[r][c] - fac * M[i][c] for c in range(2 * n)]
    return [row[n:] for row in M]


def frac_rref(A):
    rn, cn = len(A), len(A[0])
    R = [[Fraction(x) for x in row] for row in A]
    pivs = []
    r = 0
    for c in range(cn):
        piv = next((i for i in range(r, rn) if R[i][c] != 0), None)
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        inv = Fraction(1) / R[r][c]
        R[r] = [x * inv for x in R[r]]
        for i in range(rn):
            if i != r and R[i][c] != 0:
                fac = R[i][c]
                R[i] = [R[i][j] - fac * R[r][j] for j in range(cn)]
        pivs.append(c)
        r += 1
        if r == rn:
            break
    return R, pivs


def frac_rank_and_pivs(A):
    _, pivs = frac_rref(A)
    return len(pivs), pivs


def frac_pinv(A):
    """Exact Moore-Penrose pseudoinverse over Q via full-rank factorization A = L R."""
    R_all, pivs = frac_rref(A)
    t = len(pivs)
    if t == 0:
        return [[Fraction(0)] * len(A) for _ in range(len(A[0]))]
    L = [[A[i][c] for c in pivs] for i in range(len(A))]
    R = R_all[:t]
    Lt = mat_T(L)
    Rt = mat_T(R)
    L_left = frac_matmul(frac_inv(frac_matmul(Lt, L)), Lt)
    R_right = frac_matmul(Rt, frac_inv(frac_matmul(R, Rt)))
    Aplus = frac_matmul(R_right, L_left)
    # Check all four Moore-Penrose axioms exactly over Q.
    AAp = frac_matmul(A, Aplus)
    ApA = frac_matmul(Aplus, A)
    assert frac_matmul(AAp, A) == A
    assert frac_matmul(ApA, Aplus) == Aplus
    assert mat_T(AAp) == AAp
    assert mat_T(ApA) == ApA
    return Aplus


def mod_rank(A, mod=MOD1):
    rn, cn = len(A), len(A[0])
    R = [[int(x) % mod for x in row] for row in A]
    rk = 0
    for c in range(cn):
        piv = next((r for r in range(rk, rn) if R[r][c] != 0), None)
        if piv is None:
            continue
        R[rk], R[piv] = R[piv], R[rk]
        inv = pow(R[rk][c], mod - 2, mod)
        row_rk = R[rk]
        for cc in range(c, cn):
            row_rk[cc] = (row_rk[cc] * inv) % mod
        for r in range(rn):
            if r != rk and R[r][c] != 0:
                fac = R[r][c]
                rr = R[r]
                for cc in range(c, cn):
                    rr[cc] = (rr[cc] - fac * row_rk[cc]) % mod
        rk += 1
        if rk == rn:
            break
    return rk


def frac_mat_to_mod(A, mod):
    return [[(x.numerator * pow(x.denominator, -1, mod)) % mod for x in row] for row in A]


def walsh_odd_masks(s):
    return [m for m in range(1, 1 << s) if m.bit_count() % 2 == 1]


def walsh_even_masks(s):
    return [m for m in range(1 << s) if m.bit_count() % 2 == 0]


def chi(bits, mask):
    return -1 if (bits & mask).bit_count() % 2 == 1 else 1


def ising_weights_frac(n, edges):
    weights = []
    Z = Fraction(0)
    for bits in range(1 << n):
        s = [1 if (bits >> i) & 1 else -1 for i in range(n)]
        w = Fraction(1)
        for u, v, t in edges:
            w *= 1 + t * s[u] * s[v]
        weights.append(w)
        Z += w
    return weights, Z


def cov_matrix_frac(weights, Z, obs_a, obs_b):
    na, nb = len(obs_a), len(obs_b)
    ma = [Fraction(0)] * na
    mb = [Fraction(0)] * nb
    eab = [[Fraction(0)] * nb for _ in range(na)]
    for bits, w in enumerate(weights):
        if not w:
            continue
        va = [chi(bits, m) for m in obs_a]
        vb = [chi(bits, m) for m in obs_b]
        for i, x in enumerate(va):
            ma[i] += w * x
        for j, y in enumerate(vb):
            mb[j] += w * y
        for i, x in enumerate(va):
            wx = w * x
            for j, y in enumerate(vb):
                eab[i][j] += wx * y
    return [
        [eab[i][j] / Z - (ma[i] / Z) * (mb[j] / Z) for j in range(nb)]
        for i in range(na)
    ]


# =====================================================================
# Section 1: 2-terminal series-parallel minimal enrichment & morphisms
# =====================================================================

def run_section1():
    print("=== SECTION 1: 2-Terminal Series-Parallel Minimal Enrichment & Morphisms ===")

    def bp_ab(u, w):
        return (u[0] * w[0], u[1] * w[1])

    def bs_ab(u, w, q):
        return (
            u[0] * w[0] + (q - 1) * u[1] * w[1],
            u[0] * w[1] + u[1] * w[0] + (q - 2) * u[1] * w[1],
        )

    def bp_vb(u, w):
        return (u[0] * w[0] + u[0] * w[1] + u[1] * w[0], u[1] * w[1])

    def bs_vb(u, w, q):
        return (u[0] * w[0], u[0] * w[1] + u[1] * w[0] + q * u[1] * w[1])

    def bp_sd(u, w, q):
        return (
            (u[0] * w[0] + (q - 1) * u[1] * w[1]) / q,
            (u[0] * w[1] + u[1] * w[0] + (q - 2) * u[1] * w[1]) / q,
        )

    def bs_sd(u, w):
        return (u[0] * w[0], u[1] * w[1])

    # Exact Fraction checks for (B_P, B_S) across q = 0, 1, 2, 3, 5
    u1, u2, u3 = (Fraction(3), Fraction(1)), (Fraction(5, 2), Fraction(1)), (Fraction(7, 3), Fraction(1))
    for q in [Fraction(0), Fraction(1), Fraction(2), Fraction(3), Fraction(5)]:
        assert bp_ab(u1, u2) == bp_ab(u2, u1)
        assert bp_ab(bp_ab(u1, u2), u3) == bp_ab(u1, bp_ab(u2, u3))
        assert bs_ab(u1, u2, q) == bs_ab(u2, u1, q)
        assert bs_ab(bs_ab(u1, u2, q), u3, q) == bs_ab(u1, bs_ab(u2, u3, q), q)
        pa, pb = bp_ab(u1, u2)
        sa, sb = bs_ab(u1, u2, q)
        y1, y2 = u1[0], u2[0]
        assert pa / pb == y1 * y2
        assert sa / sb == (y1 * y2 + q - 1) / (y1 + y2 + q - 2)
        v1, v2, v3 = (u1[0] - u1[1], u1[1]), (u2[0] - u2[1], u2[1]), (u3[0] - u3[1], u3[1])
        assert bp_vb(v1, v2) == (pa - pb, pb)
        assert bs_vb(v1, v2, q) == (sa - sb, sb)
        assert bs_vb(bs_vb(v1, v2, q), v3, q) == bs_vb(v1, bs_vb(v2, v3, q), q)
        if q != 0:
            sd1 = (u1[0] + (q - 1) * u1[1], u1[0] - u1[1])
            sd2 = (u2[0] + (q - 1) * u2[1], u2[0] - u2[1])
            assert bp_sd(sd1, sd2, q) == (pa + (q - 1) * pb, pa - pb)
            assert bs_sd(sd1, sd2) == (sa + (q - 1) * sb, sa - sb)
            Fq = [[Fraction(1), q - 1], [Fraction(1), Fraction(-1)]]
            assert frac_matmul(Fq, Fq) == [[q, Fraction(0)], [Fraction(0), q]]
        for y in [Fraction(2), Fraction(7, 3), Fraction(11, 5)]:
            lhs = (2 * y + q - 2) * y * y - (2 * y - 1) * (y * y + q - 1)
            assert lhs == (q - 1) * (y - 1) * (y - 1)

    F0 = [[Fraction(1), Fraction(-1)], [Fraction(1), Fraction(-1)]]
    assert frac_matmul(F0, F0) == [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]
    F1 = [[Fraction(1), Fraction(0)], [Fraction(1), Fraction(-1)]]
    assert F1[0][1] == 0 and frac_matmul(F1, F1) == [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]

    # Electrical 2D bilinear algebra (p, r) with G = p/r, swap J, and scaling limit q = eps^2, v = eps*G
    def bp_el(u, w):
        return (u[0] * w[1] + u[1] * w[0], u[1] * w[1])

    def bs_el(u, w):
        return (u[0] * w[0], u[0] * w[1] + u[1] * w[0])

    g1, g2, g3 = (Fraction(2), Fraction(1)), (Fraction(3), Fraction(1)), (Fraction(5, 2), Fraction(1))
    assert bp_el(bp_el(g1, g2), g3) == bp_el(g1, bp_el(g2, g3))
    assert bs_el(bs_el(g1, g2), g3) == bs_el(g1, bs_el(g2, g3))
    assert bp_el(g1, g2)[0] / bp_el(g1, g2)[1] == g1[0] + g2[0]
    assert bs_el(g1, g2)[0] / bs_el(g1, g2)[1] == (g1[0] * g2[0]) / (g1[0] + g2[0])
    # Swap involution J exchanges B_P^elec and B_S^elec
    swap = lambda u: (u[1], u[0])
    assert swap(bp_el(swap(g1), swap(g2))) == bs_el(g1, g2)
    # Scaling limit (exact Fraction evaluation at eps = 1/100000, float tolerance 1e-4)
    eps = Fraction(1, 100000)
    pe_v, pe_b = bp_vb((eps * g1[0], g1[1]), (eps * g2[0], g2[1]))
    se_v, se_b = bs_vb((eps * g1[0], g1[1]), (eps * g2[0], g2[1]), eps * eps)
    assert abs(float((pe_v / pe_b) / eps) - float(g1[0] + g2[0])) < 1e-4
    assert abs(float((se_v / se_b) / eps) - float(g1[0] * g2[0] / (g1[0] + g2[0]))) < 1e-4
    print("1a. Exact 2D bilinear (B_P, B_S) in (a,b) and (v,b) for q=0,1,2,3,5 and in (s,d) for q=1,2,3,5. F_0^2=0, F_1 triangular, electrical swap & limit (tol 1e-4).")

    # q = 1 exact 1D polynomial realization, D_q duality, and P^1 cross-ratio
    y1, y2 = Fraction(7, 3), Fraction(11, 5)
    u_a, u_b = 1 / y1, 1 / y2
    assert u_a * u_b == 1 / (y1 * y2)
    assert u_a + u_b - u_a * u_b == 1 / ((y1 * y2) / (y1 + y2 - 1))
    for q in [Fraction(1), Fraction(2), Fraction(3), Fraction(5)]:
        D = lambda y, q=q: (y + q - 1) / (y - 1)
        assert D(D(y1)) == y1
        assert D(y1 * y2) == (D(y1) * D(y2) + q - 1) / (D(y1) + D(y2) + q - 2)
        assert D((y1 * y2 + q - 1) / (y1 + y2 + q - 2)) == D(y1) * D(y2)
        # D_q swaps (infty, 0) <-> (1, 1-q)
        assert D(Fraction(0)) == 1 - q and D(1 - q) == Fraction(0)
    for q in [Fraction(0), Fraction(1), Fraction(2), Fraction(3), Fraction(5)]:
        z2, z3, z4 = Fraction(0), Fraction(1), 1 - q
        assert (z2 - z4) / (z2 - z3) == 1 - q
    # Electrical collision cross-ratio CR(infty, -1/eps; 0, -eps) = 1 - eps^2
    assert ((-1 / eps) - (-eps)) / ((-1 / eps) - 0) == 1 - eps * eps
    print("1b. Exact q=1 1D poly (u=1-p), D_q duality (q=1,2,3,5), CR=1-q (harmonic -1 at q=2), and electrical limit CR=1-eps^2.")

    # Exponential decay (float) and unique finite zero for q=3
    for q in [0.0, 1.0, 2.0, 3.0]:
        J = 10.0
        gq = math.log((math.exp(2 * J) + q - 1) / (2 * math.exp(J) + q - 2))
        hq = gq - J + math.log(2.0)
        pred = math.exp(-2 * J) if q == 2.0 else (2.0 - q) / 2.0 * math.exp(-J)
        assert abs(hq / pred - 1.0) < 1e-3, (q, hq, pred)
        print(f"1c. Decay (float) q={q:.0f}, J=10: h_q(J)={hq:+.6e}, leading={pred:+.6e}, ratio={hq/pred:.6f}")
    J_zero = math.log(4.0)  # e^J = 2(q-1)/(q-2) = 4 at q = 3
    hq_zero = math.log((math.exp(2 * J_zero) + 2.0) / (2 * math.exp(J_zero) + 1.0)) - J_zero + math.log(2.0)
    assert abs(hq_zero) < 1e-15

    # Exact 3-jet coefficients at y=1 for four parameter pairs, explicit rational evaluation at (u1, u2)=(1/100, 1/70),
    # 2-jet at y=infty, and constant finite morphisms
    u1_s, u2_s = Fraction(1, 100), Fraction(1, 70)
    for q, qp in [(Fraction(2), Fraction(3)), (Fraction(2), Fraction(2)),
                  (Fraction(1), Fraction(4)), (Fraction(3), Fraction(5))]:
        k = qp / q
        c2 = k * (k - 1) / 2
        lhs2, rhs2 = k / q, k * k / qp
        lhs3, rhs3 = -k / (q * q), (k * c2 - k * k * k / qp) / qp
        assert lhs2 == rhs2 and rhs3 - lhs3 == k * (k - 1) / (2 * q)
        # Explicit rational evaluation comparing f(1 + u1 *_S u2) - 1 vs (f(1+u1)-1) *_S (f(1+u2)-1)
        f_quad = lambda u, k=k, c2=c2: k * u + c2 * u * u
        u_s = (u1_s * u2_s) / (q + u1_s + u2_s)
        lhs_val = f_quad(u_s)
        fu1, fu2 = f_quad(u1_s), f_quad(u2_s)
        rhs_val = (fu1 * fu2) / (qp + fu1 + fu2)
        predicted_diff = (k * (k - 1) / (2 * q)) * u1_s * u2_s * (u1_s + u2_s)
        rem = (rhs_val - lhs_val) - predicted_diff
        # Remainder is O((u1+u2)^4)
        assert abs(rem) < Fraction(1, 10**6)
        # Substantive rational 2-jet check at y = inf (w = 1/y): w1 *_S^(q) w2 = w1 + w2 + (q-2)*w1*w2 + O((w1+w2)^3)
        w1_s, w2_s = Fraction(1, 1000), Fraction(1, 700)
        lhs_w = (w1_s + w2_s + (q - 2) * w1_s * w2_s) / (1 + (q - 1) * w1_s * w2_s)
        rhs_w = (w1_s + w2_s + (qp - 2) * w1_s * w2_s) / (1 + (qp - 1) * w1_s * w2_s)
        rem_w = (rhs_w - lhs_w) - (qp - q) * w1_s * w2_s
        assert abs(rem_w) < Fraction(1, 10**6)
    for qp in [Fraction(0), Fraction(1), Fraction(2), Fraction(3)]:
        if qp == 2:
            assert (qp - 1) != 0 and (qp - 2) == 0
        else:
            assert ((qp - 1) / (qp - 2) == 0) == (qp == 1)
        if qp != 0:
            assert (1 + qp - 1) / (1 + 1 + qp - 2) == 1
    print("1d. Four parameter pairs: exact 3-jet coefficients at y=1 (rational check at u1=1/100, u2=1/70), 2-jet at y=inf, q=3 zero, and constant morphisms.")
    print()


# =====================================================================
# Section 2: Minimal linear covariance projection d_min = rank(Cov(U,V))
# =====================================================================

def run_section2():
    print("=== SECTION 2: Minimal Linear Covariance Projection d_min = rank(Cov(U, V)) ===")

    def verify_formula(label, A, B):
        M = frac_matmul(A, mat_T(B))
        r, pivs = frac_rank_and_pivs(M)
        rk_A, _ = frac_rank_and_pivs(A)
        U0 = [[M[i][c] for c in pivs] for i in range(len(M))]
        Aplus = frac_pinv(A)
        Wt = frac_matmul(Aplus, U0)
        W = mat_T(Wt)
        WWt = frac_matmul(W, Wt)
        assert frac_matmul(A, Wt) == U0
        pred = frac_matmul(frac_matmul(frac_matmul(A, Wt), frac_inv(WWt)), frac_matmul(W, mat_T(B)))
        assert pred == M, f"{label}: mismatch"
        print(f"2. {label}: rk(A)={rk_A}/{len(A)}, rk(M)={r}, W^T=A^+ U_0 recovers M exactly (residual = 0)")

    # 2a. Full-row-rank synthetic 3x4 (rank 2, A A^T != I); naive W_0 = U_0^T A fails
    A3 = [
        [Fraction(2), Fraction(0), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(0)],
    ]
    B3 = [
        [Fraction(1), Fraction(1), Fraction(0), Fraction(5)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(7)],
        [Fraction(1), Fraction(1), Fraction(1), Fraction(12)],
    ]
    M3 = frac_matmul(A3, mat_T(B3))
    verify_formula("synthetic 3x4 full-row-rank A", A3, B3)
    _, pivs3 = frac_rank_and_pivs(M3)
    U0_3 = [[M3[i][c] for c in pivs3] for i in range(len(M3))]
    W_naive = frac_matmul(mat_T(U0_3), A3)
    pred_naive = frac_matmul(
        frac_matmul(frac_matmul(A3, mat_T(W_naive)), frac_inv(frac_matmul(W_naive, mat_T(W_naive)))),
        frac_matmul(W_naive, mat_T(B3)),
    )
    assert pred_naive != M3
    print("   (confirmed: naive W_0 = U_0^T A fails on the same instance)")

    # 2b. Rank-deficient A synthetic 4x5 cases (rk(A) = 2 < 4, and rk(A) = 3 < 4 with rk(M) = 2)
    A_def1 = [
        [Fraction(1), Fraction(2), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(1), Fraction(1), Fraction(0), Fraction(1)],
        [Fraction(1), Fraction(3), Fraction(1), Fraction(1), Fraction(1)],
        [Fraction(2), Fraction(3), Fraction(-1), Fraction(2), Fraction(-1)],
    ]
    B_def1 = [
        [Fraction(1), Fraction(0), Fraction(2), Fraction(1), Fraction(3)],
        [Fraction(0), Fraction(1), Fraction(1), Fraction(-1), Fraction(2)],
        [Fraction(2), Fraction(1), Fraction(0), Fraction(3), Fraction(1)],
    ]
    verify_formula("synthetic 4x5 rank-deficient A (rk(A)=rk(M)=2)", A_def1, B_def1)

    A_def2 = [
        [Fraction(1), Fraction(0), Fraction(1), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(1), Fraction(0), Fraction(1), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(1), Fraction(0)],
        [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(1)],
    ]
    B_def2 = [
        [Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(2)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(1), Fraction(-1)],
        [Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(1)],
        [Fraction(2), Fraction(2), Fraction(1), Fraction(1), Fraction(3)],
    ]
    rk_def2_a, _ = frac_rank_and_pivs(A_def2)
    rk_def2_m, _ = frac_rank_and_pivs(frac_matmul(A_def2, mat_T(B_def2)))
    assert rk_def2_a == 3 and rk_def2_m == 2
    verify_formula("synthetic 4x5 rank-deficient A (rk(A)=3, rk(M)=2)", A_def2, B_def2)

    # 2c. Ising s=3 graph with |U|=3 (including isolated spin 7 so Cov(U, F) is rank-deficient!), |V|=2
    edges_k5 = [
        (0, 1, Fraction(1, 2)), (0, 2, Fraction(2, 5)), (0, 3, Fraction(1, 3)),
        (4, 1, Fraction(1, 2)), (4, 2, Fraction(1, 3)), (4, 3, Fraction(2, 5)),
        (1, 2, Fraction(1, 3)), (2, 3, Fraction(1, 4)), (1, 3, Fraction(1, 5)),
        (5, 1, Fraction(1, 2)), (5, 2, Fraction(1, 2)),
        (6, 2, Fraction(1, 2)), (6, 3, Fraction(1, 2)),
    ]
    # Vertex 7 is isolated (no edges), making Cov(U, F) a 3x4 matrix of rank 2!
    w, Z = ising_weights_frac(8, edges_k5)
    U, V = [1 << 0, 1 << 5, 1 << 7], [1 << 4, 1 << 6]
    F = [
        sum(1 << (i + 1) for i in range(3) if (sub >> i) & 1)
        for sub in range(1, 1 << 3)
        if sub.bit_count() % 2 == 1
    ]
    c_uv = cov_matrix_frac(w, Z, U, V)
    c_uf = cov_matrix_frac(w, Z, U, F)
    c_ff = cov_matrix_frac(w, Z, F, F)
    c_fv = cov_matrix_frac(w, Z, F, V)
    rk_uf, _ = frac_rank_and_pivs(c_uf)
    assert rk_uf == 2
    assert c_uv == frac_matmul(frac_matmul(c_uf, frac_inv(c_ff)), c_fv)
    r, pivs = frac_rank_and_pivs(c_uv)
    assert r == 2
    U0 = [[c_uv[i][c] for c in pivs] for i in range(len(c_uv))]
    c_ff_inv = frac_inv(c_ff)
    c_fu = mat_T(c_uf)
    gram_pinv = frac_pinv(frac_matmul(frac_matmul(c_uf, c_ff_inv), c_fu))
    WF = frac_matmul(frac_matmul(frac_matmul(mat_T(U0), gram_pinv), c_uf), c_ff_inv)
    c_ug = frac_matmul(c_uf, mat_T(WF))
    c_gg = frac_matmul(frac_matmul(WF, c_ff), mat_T(WF))
    c_gv = frac_matmul(WF, c_fv)
    assert c_uv == frac_matmul(frac_matmul(c_ug, frac_inv(c_gg)), c_gv)
    print(f"2. Ising s=3 (dim F=4, |U|=3 with isolated spin, |V|=2): rk(Cov(U,F))={rk_uf}/3, rational W_F (dim {r}) recovers Cov(U,V) exactly (residual = 0)")
    print()


# =====================================================================
# Section 3: General pairwise ferromagnetic Ising odd-sector rank
# =====================================================================

def run_section3():
    print("=== SECTION 3: General Pairwise Ferromagnetic Ising Odd-Sector Rank ===")

    # 3a. Exact telescoping identity + small-J0 leading coefficient check + float sign check
    for m in range(9):
        lhs = sum(((-1) ** k) * math.comb(2 * m + 1, k) for k in range(m + 1))
        assert lhs == ((-1) ** m) * math.comb(2 * m, m)
    # Exact leading J0^{2m+1} coefficients of alpha_{2m+1}(J0) for m=0..3: 1, -2, 16, -272
    expected_lead = [1, -2, 16, -272]
    for m, exp_c in enumerate(expected_lead):
        T = 2 * m + 1
        # Evaluate the binomial power sum sum_{k=0}^T (-1)^k C(T,k) (T-2k)^T / 2^T directly (equals T!)
        pow_sum = sum(Fraction((-1) ** k * math.comb(T, k) * ((T - 2 * k) ** T), 2 ** T) for k in range(T + 1))
        assert pow_sum == Fraction(math.factorial(T))
        # Times the (2m+1)-th Taylor coefficient of tanh(z): 1, -1/3, 2/15, -17/315
        tanh_c = [Fraction(1), Fraction(-1, 3), Fraction(2, 15), Fraction(-17, 315)][m]
        coeff = tanh_c * pow_sum
        assert coeff == Fraction(exp_c)
    for m in range(9):
        T = 2 * m + 1
        vals = [
            sum(((-1) ** k) * math.comb(T, k) * math.tanh(J0 * (T - 2 * k)) for k in range(T + 1)) / (2 ** T)
            for J0 in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]
        ]
        for x in vals:
            assert ((-1) ** m) * x > 0
        lim = math.comb(2 * m, m) / (2 ** (2 * m))
        assert abs(((-1) ** m) * vals[-1] - lim) < 1e-3
    print("3a. Exact telescoping identity (m=0..8), small-J0 leading coeffs [1,-2,16,-272] (m=0..3), and float sign/limit checks (m=0..8, J0 in {0.05..5}).")

    # 3b. Exact lower-triangular odd-subset uniform-coupling construction (t0 = 1/2) for s = 1..5
    for s in range(1, 6):
        odd_m = walsh_odd_masks(s)
        odd_m.sort(key=lambda m: (m.bit_count(), m))
        M = len(odd_m)
        t0 = Fraction(1, 2)
        BA = [[Fraction(0)] * M for _ in range(M)]
        scale = Fraction(1, 1 << s)
        for i, T in enumerate(odd_m):
            bits_T = [b for b in range(s) if (T >> b) & 1]
            vals = [Fraction(0)] * (1 << s)
            for x in range(1 << s):
                wp, wm = Fraction(1), Fraction(1)
                for b in bits_T:
                    sx = 1 if (x >> b) & 1 else -1
                    wp *= 1 + t0 * sx
                    wm *= 1 - t0 * sx
                vals[x] = (wp - wm) / (wp + wm)
            for j, U in enumerate(odd_m):
                acc = sum(vals[x] * chi(x, U) for x in range(1 << s)) * scale
                BA[i][j] = acc
                if j > i:
                    assert acc == 0, f"Not lower triangular at s={s}, i={i}, j={j}"
                elif i == j:
                    assert acc != 0, f"Zero diagonal at s={s}, T={bin(T)}"
        if s <= 4:
            rk, _ = frac_rank_and_pivs(BA)
            assert rk == M
        rk1 = mod_rank(frac_mat_to_mod(BA, MOD1), MOD1)
        rk2 = mod_rank(frac_mat_to_mod(BA, MOD2), MOD2)
        assert rk1 == M and rk2 == M
        tag = "Q, mod p1, p2" if s <= 4 else "mod p1, p2"
        print(f"3b. Uniform t0=1/2, s={s}: lower-triangular {M}x{M} B_A, exact rank = {M}/{M} ({tag})")
    print()


# =====================================================================
# Section 4: Even-sector gluing, star/wheel rank, Potts/FK & electrical
# =====================================================================

def noncrossing_partitions(n):
    def gen(elems):
        if not elems:
            yield ()
            return
        first = elems[0]
        rest = elems[1:]
        for r in range(len(rest) + 1):
            for chosen in itertools.combinations(rest, r):
                blk = (first,) + chosen
                pts = list(blk)
                segs = [[x for x in rest if a < x < b] for a, b in zip(pts, pts[1:])]
                segs.append([x for x in rest if x > pts[-1]])

                def prod_segs(i):
                    if i == len(segs):
                        yield ()
                        return
                    for p in gen(segs[i]):
                        for q in prod_segs(i + 1):
                            yield p + q

                for sub in prod_segs(0):
                    yield (blk,) + sub

    return list(gen(list(range(n))))


def all_partitions_maxk(n, k):
    if n == 0:
        return [()]
    res = []
    for p in all_partitions_maxk(n - 1, k):
        for i in range(len(p)):
            res.append(p[:i] + (p[i] + (n - 1,),) + p[i + 1:])
        if len(p) < k:
            res.append(p + ((n - 1,),))
    return res


def join_blocks(p1, p2, s):
    par = list(range(s))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for p in (p1, p2):
        for blk in p:
            for x in blk[1:]:
                par[find(blk[0])] = find(x)
    return len({find(x) for x in range(s)})


def run_section4():
    print("=== SECTION 4: Even-Sector Gluing & Potts / FK / Electrical Connection-Matrix Ranks ===")

    # 4a. Exact Fraction check of generalized s-terminal even-sector gluing (s=3, 4)
    for s in [3, 4]:
        n1 = 2 + s
        n2 = s + 1
        ntot = 2 + s + 1
        edges1 = [(0, 1, Fraction(1, 3)), (0, 2, Fraction(1, 2)), (1, 3, Fraction(2, 5))]
        edges1 += [(2 + i, 2 + ((i + 1) % s), Fraction(1, 4)) for i in range(s)]
        edges1 += [(0, 2 + s - 1, Fraction(1, 3)), (1, 2, Fraction(1, 5))]
        edges2_local = [(s, i, Fraction(1, 2 + (i % 3))) for i in range(s)]
        edges2_global = [(2 + s, 2 + i, Fraction(1, 2 + (i % 3))) for i in range(s)]
        w1, Z1 = ising_weights_frac(n1, edges1)
        w2, Z2 = ising_weights_frac(n2, edges2_local)
        wt, Zt = ising_weights_frac(ntot, edges1 + edges2_global)
        even_m = walsh_even_masks(s)
        O_mask = (1 << 0) | (1 << 1)
        num_pred, den_pred = Fraction(0), Fraction(0)
        for em in even_m:
            S1_mask = em << 2
            u2 = sum(w2[b] * chi(b, em) for b in range(1 << n2)) / Z2
            m1 = sum(w1[b] * chi(b, S1_mask) for b in range(1 << n1)) / Z1
            n1_o = sum(w1[b] * chi(b, O_mask ^ S1_mask) for b in range(1 << n1)) / Z1
            num_pred += u2 * n1_o
            den_pred += u2 * m1
        pred = num_pred / den_pred
        actual = sum(wt[b] * chi(b, O_mask) for b in range(1 << ntot)) / Zt
        assert pred == actual
        print(f"4a. Generalized even-sector gluing at s={s} (|E_S|={len(even_m)}): <s_0 s_1> = {actual}, exact residual = 0")

    # 4b. Rimless planar star K_{1,s} and rimmed planar wheel W_s even-sector rank = 2^{s-1} (s=3,4,5)
    for s in [3, 4, 5]:
        even_m = walsh_even_masks(s)
        M = len(even_m)
        rng = random.Random(20261226 + s)
        star_mat = []
        wheel_mat = []
        t_rim = [Fraction(1, 3 + (i % 3)) for i in range(s)]
        rim_factor = []
        for x in range(1 << s):
            rf = Fraction(1)
            for i in range(s):
                si = 1 if (x >> i) & 1 else -1
                sj = 1 if (x >> ((i + 1) % s)) & 1 else -1
                rf *= 1 + t_rim[i] * si * sj
            rim_factor.append(rf)
        scale = Fraction(1, 1 << s)
        for _ in range(M):
            ts = [Fraction(rng.randint(1, 7), rng.randint(8, 13)) for _ in range(s)]
            row_star = []
            for em in even_m:
                p = Fraction(2)
                for i in range(s):
                    if (em >> i) & 1:
                        p *= ts[i]
                row_star.append(p)
            star_mat.append(row_star)
            # Pointwise multiplication of Z_1(x) by positive rim factor preserves rank 2^{s-1}
            z_wheel = []
            for x in range(1 << s):
                zx = sum(row_star[j] * chi(x, em) for j, em in enumerate(even_m))
                z_wheel.append(zx * rim_factor[x])
            row_wheel = [sum(z_wheel[x] * chi(x, em) for x in range(1 << s)) * scale for em in even_m]
            wheel_mat.append(row_wheel)
        rk_s1 = mod_rank(frac_mat_to_mod(star_mat, MOD1), MOD1)
        rk_s2 = mod_rank(frac_mat_to_mod(star_mat, MOD2), MOD2)
        rk_w1 = mod_rank(frac_mat_to_mod(wheel_mat, MOD1), MOD1)
        rk_w2 = mod_rank(frac_mat_to_mod(wheel_mat, MOD2), MOD2)
        assert rk_s1 == M and rk_s2 == M and rk_w1 == M and rk_w2 == M
        print(f"4b. Rimless star K_{{1,{s}}} & rimmed wheel W_{s} even-sector Z_1 rank = {rk_s1}/{M}, {rk_w1}/{M} (mod p1, p2)")

    # 4c. Potts/FK connection-matrix ranks (s=2..6, plus s=7 at q=3) and q=2 single-block NC basis
    print("4c. Potts/FK connection-matrix ranks (H_ap general vs H_nc / M_nc planar):")
    for s in [2, 3, 4, 5, 6]:
        nc = noncrossing_partitions(s)
        # Verify the explicit single-block non-crossing basis for q = 2 has exact rank 2^{s-1}
        cols2 = all_partitions_maxk(s, 2)
        col2_m = [[sum(1 << v for v in blk) for blk in p] for p in cols2]
        even_m = walsh_even_masks(s)
        sb_nc_m = []
        for em in even_m:
            blk = [v for v in range(s) if (em >> v) & 1]
            part = [em] if blk else []
            part += [1 << v for v in range(s) if not ((em >> v) & 1)]
            sb_nc_m.append(part)
        M_sb = [[1 if all(any((bm & c) == bm for c in cm) for bm in pm) else 0 for cm in col2_m] for pm in sb_nc_m]
        assert mod_rank(M_sb, MOD1) == (1 << (s - 1)) and mod_rank(M_sb, MOD2) == (1 << (s - 1))

        for q in [2, 3, 4, 17]:
            if q <= 4:
                cols = all_partitions_maxk(s, q)
                nc_m = [[sum(1 << v for v in blk) for blk in p] for p in nc]
                col_m = [[sum(1 << v for v in blk) for blk in p] for p in cols]
                M_nc = [[1 if all(any((bm & c) == bm for c in cm) for bm in pm) else 0 for cm in col_m] for pm in nc_m]
                rk_nc = mod_rank(M_nc, MOD1)
                rk_nc2 = mod_rank(M_nc, MOD2)
                assert rk_nc == rk_nc2
                expected = min(len(nc), len(cols))
                assert rk_nc == expected, (s, q, rk_nc, expected)
                if s <= 4:
                    ap = all_partitions_maxk(s, s)
                    H_ap = [[pow(q, join_blocks(p1, p2, s)) for p2 in ap] for p1 in ap]
                    assert mod_rank(H_ap, MOD1) == len(cols) and mod_rank(H_ap, MOD2) == len(cols)
                    H_nc = [[pow(q, join_blocks(p1, p2, s)) for p2 in nc] for p1 in nc]
                    assert mod_rank(H_nc, MOD1) == rk_nc and mod_rank(H_nc, MOD2) == rk_nc
                if s == 6 or (s == 5 and q in (2, 3, 4)):
                    print(f"    s={s}, q={q}: |NC_s|={len(nc)}, B_s(<={q})={len(cols)}, rk(H_nc)={rk_nc}")
            elif s <= 4:
                H_nc = [[pow(q, join_blocks(p1, p2, s)) for p2 in nc] for p1 in nc]
                ap = all_partitions_maxk(s, s)
                H_ap = [[pow(q, join_blocks(p1, p2, s)) for p2 in ap] for p1 in ap]
                rn, ra = mod_rank(H_nc, MOD1), mod_rank(H_ap, MOD1)
                rn2, ra2 = mod_rank(H_nc, MOD2), mod_rank(H_ap, MOD2)
                assert rn == rn2 == len(nc) and ra == ra2 == len(ap)
                print(f"    s={s}, q={q} (generic): rk(H_nc)={rn}=C_{s}, rk(H_ap)={ra}=B_{s}")
    print("    q=2 single-block non-crossing basis verified for s=2..6: exact rank = 2^{s-1} (mod p1, p2).")

    nc7 = noncrossing_partitions(7)
    cols7_3 = all_partitions_maxk(7, 3)
    nc7_m = [[sum(1 << v for v in blk) for blk in p] for p in nc7]
    col7_m = [[sum(1 << v for v in blk) for blk in p] for p in cols7_3]
    M7 = [[1 if all(any((bm & c) == bm for c in cm) for bm in pm) else 0 for cm in col7_m] for pm in nc7_m]
    rk7_1 = mod_rank(M7, MOD1)
    rk7_2 = mod_rank(M7, MOD2)
    assert rk7_1 == rk7_2 == len(cols7_3) == (3 ** 6 + 1) // 2 == 365 and len(nc7) == 429
    print(f"    s=7, q=3: |NC_7|={len(nc7)}, B_7(<=3)={len(cols7_3)}, rk(M_nc)={rk7_1} (mod p1, p2; full column rank => exact rk(H_nc)=365)")

    for s in [2, 3, 4, 5]:
        assert math.comb(s, 2) == s * (s - 1) // 2 and math.comb(s + 1, 2) == s * (s + 1) // 2
    print("    Electrical groundless Laplacian dim = C(s,2); grounded = C(s+1,2) (s=2..5).")
    print()


def main():
    buf = io.StringIO()
    if "--check" in sys.argv:
        with redirect_stdout(buf):
            run_section1()
            run_section2()
            run_section3()
            run_section4()
            print("ALL CHECKS PASSED.")
        got = buf.getvalue()
        out_path = pathlib.Path(__file__).with_suffix(".txt")
        exp = out_path.read_text(encoding="utf-8")
        if got != exp:
            sys.stderr.write("MISMATCH against verify_potts_rigidity.txt\n")
            sys.exit(1)
        h = hashlib.sha256(got.encode("utf-8")).hexdigest()
        print(f"CHECK OK: byte-identical to {out_path.name} (sha256={h})")
    else:
        run_section1()
        run_section2()
        run_section3()
        run_section4()
        print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
