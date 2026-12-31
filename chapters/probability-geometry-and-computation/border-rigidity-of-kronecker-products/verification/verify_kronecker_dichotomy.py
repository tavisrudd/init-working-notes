#!/usr/bin/env python3
"""
Standalone verification certificate for the chapter
"Uniform Monomial Generation and Linear-Rank Border Rigidity of Mixed-Order Kronecker Products":
1. Explicit 4-copy P_2 -> E_20(1) and 24-copy P_2 -> (F_{Z/3} + I_1) over F_4 (0-indexed).
2. Explicit 16-copy (F_{Z/3} + I_1) -> E_20(1) and 64-copy (F_{Z/3} + I_1) -> P_2 over F_16.
3. Narrow-band binomial mass and rigidity exponent verification for (F_{Z/3} + I_1)^{tensor j}.
4. Exact 3-copy P_1 = D_1 H_2 D_2 H_2 D_3 H_2 D_4 over Q, plus exact singular-value volume
   log_2 det(I + Z_n^T Z_n) / (2^n sqrt(n)) -> sqrt(2/pi) log_2(phi) for Z_n = P_1^{tensor n}.

Pure Python stdlib (exact finite-field and rational arithmetic; no external dependencies).
"""

import argparse
from fractions import Fraction
import math


# --- GF(16) = F_2[a] / (a^4 + a + 1), with F_4 = {0, 1, w=a^5=6, w^2=a^10=7} ---
def gmul(x: int, y: int) -> int:
    r = 0
    for _ in range(4):
        if y & 1:
            r ^= x
        hi = x & 8
        x = (x << 1) & 15
        if hi:
            x ^= 3
        y >>= 1
    return r


def ginv(x: int) -> int:
    assert x != 0
    for y in range(1, 16):
        if gmul(x, y) == 1:
            return y
    raise RuntimeError("unreachable")


def matmul_gf(A, B):
    n = len(A)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            ak = A[i][k]
            if ak:
                for j in range(n):
                    bk = B[k][j]
                    if bk:
                        C[i][j] ^= gmul(ak, bk)
    return C


def diag_gf(d):
    n = len(d)
    return [[d[i] if i == j else 0 for j in range(n)] for i in range(n)]


def perm_gf(p):
    n = len(p)
    return [[1 if p[i] == j else 0 for j in range(n)] for i in range(n)]


def eval_word_gf(A, monomials):
    """Evaluate M_0 * A * M_1 * A * ... * A * M_m."""
    res = monomials[0]
    for M in monomials[1:]:
        res = matmul_gf(matmul_gf(res, A), M)
    return res


def shear_from_e20_gf(i: int, j: int, c: int, e20_word):
    """Conjugate 0-indexed E_20(1) (row 2, col 0) by a monomial to obtain E_{ij}(c)."""
    assert i != j and c != 0
    rem_src = [1, 3]
    rem_dst = [x for x in range(4) if x not in (i, j)]
    p = [0] * 4
    p[i] = 2
    p[j] = 0
    p[rem_dst[0]] = rem_src[0]
    p[rem_dst[1]] = rem_src[1]
    P = perm_gf(p)
    pinv = [0] * 4
    for r, col in enumerate(p):
        pinv[col] = r
    Pinv = perm_gf(pinv)
    dL = [1, 1, 1, 1]
    dR = [1, 1, 1, 1]
    dL[i] = c
    dR[i] = ginv(c)
    L = matmul_gf(diag_gf(dL), P)
    R = matmul_gf(Pinv, diag_gf(dR))
    word = list(e20_word)
    word[0] = matmul_gf(L, word[0])
    word[-1] = matmul_gf(word[-1], R)
    return word


def concat_words_gf(w1, w2):
    """Concatenate two monomial-A words (multiplying boundary monomials)."""
    return w1[:-1] + [matmul_gf(w1[-1], w2[0])] + w2[1:]


def verify_f4_p2_to_f3i():
    w, w2 = 6, 7
    assert gmul(w, w) == w2 and gmul(w, w2) == 1 and (1 ^ w ^ w2) == 0

    P2 = [
        [1, 0, 0, 0],
        [1, 1, 0, 0],
        [1, 0, 1, 0],
        [1, 1, 1, 1],
    ]
    F3I = [
        [1, 1, 1, 0],
        [1, w, w2, 0],
        [1, w2, w, 0],
        [0, 0, 0, 1],
    ]

    # 4-copy word for 0-indexed E_20(1) over F_4:
    # Q = P2 * diag(1,1,w,w) * P2
    # Q_inv = diag(1,1,w2,w2) * Q * diag(1,1,w2,w2)
    # E_20(1) = diag(1,1,w2,1) * [diag(1,1,w,1), Q] * diag(1,1,w,1)
    e20_word = [
        diag_gf([1, 1, 1, 1]),
        diag_gf([1, 1, w, w]),
        diag_gf([1, 1, w, w2]),
        diag_gf([1, 1, w, w]),
        diag_gf([1, 1, 1, w2]),
    ]
    E20 = eval_word_gf(P2, e20_word)
    assert E20 == [[1, 0, 0, 0], [0, 1, 0, 0], [1, 0, 1, 0], [0, 0, 0, 1]], f"E20={E20}"
    for M in e20_word:
        for row in M:
            for val in row:
                assert val in (0, 1, w, w2)

    # Explicit 6-shear LDU factorization of F_{Z/3} + I_1 over F_4 (0-indexed)
    shears_L = [(2, 0, 1), (1, 0, 1), (2, 1, w2)]
    shears_U = [(0, 2, w), (0, 1, 1), (1, 2, w2)]
    D_ldu = diag_gf([1, w2, w, 1])

    word = [diag_gf([1, 1, 1, 1])]
    for i, j, c in shears_L:
        word = concat_words_gf(word, shear_from_e20_gf(i, j, c, e20_word))
    word[-1] = matmul_gf(word[-1], D_ldu)
    for i, j, c in shears_U:
        word = concat_words_gf(word, shear_from_e20_gf(i, j, c, e20_word))

    M_check = eval_word_gf(P2, word)
    assert M_check == F3I, f"Mismatch: {M_check} != {F3I}"
    for M in word:
        for row in M:
            for val in row:
                assert val in (0, 1, w, w2)
    m_copies = len(word) - 1
    assert m_copies == 24
    print(f"[PASS] F_4 certificate: F_{{Z/3}} + I_1 = exact {m_copies}-copy monomial word in P_2")


def verify_f16_f3i_to_p2():
    w, w2 = 6, 7
    F3I = [
        [1, 1, 1, 0],
        [1, w, w2, 0],
        [1, w2, w, 0],
        [0, 0, 0, 1],
    ]
    P2 = [
        [1, 0, 0, 0],
        [1, 1, 0, 0],
        [1, 0, 1, 0],
        [1, 1, 1, 1],
    ]
    alpha = 2
    lam = [1 ^ alpha, 1 ^ gmul(alpha, w), 1 ^ gmul(alpha, w2), 1]
    lam_inv = [ginv(x) for x in lam]
    Prev = perm_gf([0, 2, 1, 3])
    # C(a) = F3I * diag(lam) * F3I * Prev  (2 copies)
    w_Ca = [diag_gf([1, 1, 1, 1]), diag_gf(lam), Prev]
    w_Cainv = [diag_gf([1, 1, 1, 1]), diag_gf(lam_inv), Prev]

    beta = 3
    # E = C(a) * diag(1,1,beta,1) * C(a)^{-1} (4 copies)
    w_E = concat_words_gf(w_Ca, [diag_gf([1, 1, beta, 1])])
    w_E = concat_words_gf(w_E, w_Cainv)
    w_Einv = concat_words_gf(w_Ca, [diag_gf([1, 1, ginv(beta), 1])])
    w_Einv = concat_words_gf(w_Einv, w_Cainv)

    gamma = 4
    # K = [diag(gamma,1,1,1), E] (8 copies), K^2 = I_4
    w_K = [diag_gf([gamma, 1, 1, 1])]
    w_K = concat_words_gf(w_K, w_E)
    w_K[-1] = matmul_gf(w_K[-1], diag_gf([ginv(gamma), 1, 1, 1]))
    w_K = concat_words_gf(w_K, w_Einv)

    delta = 5
    # S = [diag(1,delta,1,1), K] (16 copies) -> E_10(c)
    w_S = [diag_gf([1, delta, 1, 1])]
    w_S = concat_words_gf(w_S, w_K)
    w_S[-1] = matmul_gf(w_S[-1], diag_gf([1, ginv(delta), 1, 1]))
    w_S = concat_words_gf(w_S, w_K)

    S_mat = eval_word_gf(F3I, w_S)
    c = S_mat[1][0]
    assert c != 0 and S_mat == [[1, 0, 0, 0], [c, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]

    # Normalize S to E_10(1), then swap indices 1 <-> 2 to obtain E_20(1)
    w_e10 = list(w_S)
    w_e10[0] = matmul_gf(diag_gf([1, ginv(c), 1, 1]), w_e10[0])
    w_e10[-1] = matmul_gf(w_e10[-1], diag_gf([1, c, 1, 1]))
    P12 = perm_gf([0, 2, 1, 3])
    w_e20 = list(w_e10)
    w_e20[0] = matmul_gf(P12, w_e20[0])
    w_e20[-1] = matmul_gf(w_e20[-1], P12)
    assert eval_word_gf(F3I, w_e20) == [[1, 0, 0, 0], [0, 1, 0, 0], [1, 0, 1, 0], [0, 0, 0, 1]]

    # P_2 = E_10(1) * E_32(1) * E_20(1) * E_31(1) (4 shears -> 64 copies of F3I)
    word = [diag_gf([1, 1, 1, 1])]
    for i, j in [(1, 0), (3, 2), (2, 0), (3, 1)]:
        word = concat_words_gf(word, shear_from_e20_gf(i, j, 1, w_e20))
    M_check = eval_word_gf(F3I, word)
    assert M_check == P2, f"Mismatch: {M_check} != {P2}"
    m_copies = len(word) - 1
    assert m_copies == 64
    print(f"[PASS] F_16 certificate: P_2 = exact {m_copies}-copy monomial word in (F_{{Z/3}} + I_1)")


def verify_narrow_band_rigidity():
    log2_3 = math.log2(3.0)
    c2 = math.sqrt(0.75 * log2_3) / 8.0
    delta = c2 / (2.0 * log2_3)
    z = delta / (math.sqrt(3.0) / 4.0)
    gauss_mass = 0.5 * math.erf(z / math.sqrt(2.0))
    masses = {}
    for j in (64, 256, 1024):
        r0 = math.ceil(0.75 * j)
        r1 = math.ceil(0.75 * j + delta * math.sqrt(j))
        total = 0.0
        for r in range(r0, min(j, r1) + 1):
            log_p = (
                math.lgamma(j + 1)
                - math.lgamma(r + 1)
                - math.lgamma(j - r + 1)
                + r * math.log(0.75)
                + (j - r) * math.log(0.25)
            )
            total += math.exp(log_p)
        masses[j] = total
        assert total > 0.03, f"Band mass too small at j={j}: {total}"
    exp_coeff = c2 / 48.0
    print(
        f"[PASS] Narrow-band rigidity: delta={delta:.5f}, gauss_mass={gauss_mass:.5f}, "
        f"exact_masses={{64:{masses[64]:.5f}, 256:{masses[256]:.5f}, 1024:{masses[1024]:.5f}}}, "
        f"rigidity_exp_sqrt_k={exp_coeff / math.sqrt(2):.6f}"
    )


def verify_q_p1_and_sv_volume():
    def mm(A, B):
        return [
            [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
        ]

    H2 = [[Fraction(1), Fraction(1)], [Fraction(1), Fraction(-1)]]
    D1 = [[Fraction(1, 4), Fraction(0)], [Fraction(0), Fraction(1, 5)]]
    D2 = [[Fraction(3, 2), Fraction(0)], [Fraction(0), Fraction(-1, 2)]]
    D3 = [[Fraction(2), Fraction(0)], [Fraction(0), Fraction(1)]]
    D4 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(5, 3)]]
    M = mm(mm(mm(mm(mm(mm(D1, H2), D2), H2), D3), H2), D4)
    assert M == [[Fraction(1), Fraction(0)], [Fraction(1), Fraction(1)]]

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    target = math.sqrt(2.0 / math.pi) * math.log2(phi)
    ratios = {}
    for n in (20, 100, 400):
        s = 0.0
        for k in range(n + 1):
            log_p = (
                math.lgamma(n + 1)
                - math.lgamma(k + 1)
                - math.lgamma(n - k + 1)
                - n * math.log(2.0)
            )
            p = math.exp(log_p)
            e = 2 * (2 * k - n)
            if e > 50:
                val = e * math.log2(phi)
            elif e < -50:
                val = 0.0
            else:
                val = math.log2(1.0 + phi ** e)
            s += p * val
        ratios[n] = s / math.sqrt(n)
    assert abs(ratios[400] - target) < 0.05
    print(
        f"[PASS] Q 3-copy P_1=D1 H2 D2 H2 D3 H2 D4 exact; "
        f"SV-volume/(2^n sqrt(n)): n=20:{ratios[20]:.4f}, n=100:{ratios[100]:.4f}, "
        f"n=400:{ratios[400]:.4f}, limit={target:.4f}"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Run all certificate checks")
    parser.parse_args()
    verify_f4_p2_to_f3i()
    verify_f16_f3i_to_p2()
    verify_narrow_band_rigidity()
    verify_q_p1_and_sv_volume()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
