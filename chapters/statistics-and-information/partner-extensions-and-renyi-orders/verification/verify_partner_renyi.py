#!/usr/bin/env python3
"""Exact and high-precision verification script for the chapter:
Partner Extensions, Arimoto-Renyi Less-Noisy Orders, and Marginals Modulo Prime Powers.
Pure Python 3 standard library only (deterministic, zero external dependencies).
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import io
import itertools
import math
import pathlib
import sys


def run_all(out):
    def emit(line=""):
        out.write(line + "\n")

    # --- Theorem 1(b): Coupled zero-increment P_MAP witness ---
    pi = [Fraction(4, 5), Fraction(1, 5)]
    Y_ch = [[Fraction(3, 4), Fraction(1, 4)], [Fraction(1, 4), Fraction(3, 4)]]
    pmap_X = max(pi)
    pmap_XY = sum(max(pi[t] * Y_ch[t][y] for t in range(2)) for y in range(2))
    assert pmap_X == Fraction(4, 5) and pmap_XY == Fraction(4, 5)

    E_bin = [[Fraction(1, 4), Fraction(3, 4)], [Fraction(1, 1), Fraction(0, 1)]]
    for row in E_bin:
        assert sum(row) == 1 and all(x >= 0 for x in row)
    pmap_XE = sum(max(pi[t] * E_bin[t][z] for t in range(2)) for z in range(2))
    pmap_XYE = sum(
        max(pi[t] * Y_ch[t][y] * E_bin[t][z] for t in range(2))
        for y in range(2)
        for z in range(2)
    )
    assert pmap_XE == Fraction(4, 5) and pmap_XYE == Fraction(9, 10)
    assert pmap_XYE - pmap_XE == Fraction(1, 10)
    emit("[PASS] Theorem 1(b): coupled zero-increment P_MAP witness")
    emit(f"       fixed pi=(4/5,1/5): inc=0; with 2-outcome partner E: inc={pmap_XYE - pmap_XE}")

    # --- Theorem 1(c): Exact 3x3 circulant family ---
    K = [
        [Fraction(2, 3), Fraction(1, 3), Fraction(0, 3)],
        [Fraction(0, 3), Fraction(2, 3), Fraction(1, 3)],
        [Fraction(1, 3), Fraction(0, 3), Fraction(2, 3)],
    ]
    KT = [[K[j][i] for j in range(3)] for i in range(3)]

    def L_of(t):
        return [
            [t * KT[i][j] + (1 - t) * Fraction(1, 3) for j in range(3)]
            for i in range(3)
        ]

    M_half = [
        [Fraction(1, 2), Fraction(0, 1), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(0, 1)],
        [Fraction(0, 1), Fraction(1, 2), Fraction(1, 2)],
    ]
    for i in range(3):
        assert sum(M_half[i]) == 1 and all(x >= 0 for x in M_half[i])
    KM = [
        [sum(K[i][k] * M_half[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]
    assert KM == L_of(Fraction(1, 2))

    U = [[3 * KT[i][a] for a in range(3)] for i in range(3)]

    def bayes_val_uniform(ch, payoff):
        total = Fraction(0)
        for y in range(3):
            total += max(
                sum(Fraction(1, 3) * ch[theta][y] * payoff[theta][a] for theta in range(3))
                for a in range(3)
            )
        return total

    vK = bayes_val_uniform(K, U)
    assert vK == Fraction(4, 3)
    for t in [Fraction(1, 2), Fraction(7, 12), Fraction(2, 3), Fraction(1, 1)]:
        vLt = bayes_val_uniform(L_of(t), U)
        assert vLt == 1 + Fraction(2, 3) * t
        assert vLt - vK == Fraction(2 * t - 1, 3)

    planes = [
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(2), Fraction(0), Fraction(-1)),
        (Fraction(1), Fraction(-2), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(-2)),
    ]

    def intersect(p1, p2):
        a1, b1, c1 = p1
        a2, b2, c2 = p2
        x = b1 * c2 - c1 * b2
        y = c1 * a2 - a1 * c2
        z = a1 * b2 - b1 * a2
        s = x + y + z
        if s == 0:
            return None
        q = (x / s, y / s, z / s)
        return q if all(v >= 0 for v in q) else None

    verts = sorted({q for p1, p2 in itertools.combinations(planes, 2) if (q := intersect(p1, p2)) is not None})
    assert len(verts) == 9

    def pmap(q, ch):
        return sum(max(q[i] * ch[i][x] for i in range(3)) for x in range(3))

    L_twothirds = L_of(Fraction(2, 3))
    for q in verts:
        assert pmap(q, K) == pmap(q, L_twothirds)

    q0 = (Fraction(4, 7), Fraction(2, 7), Fraction(1, 7))
    assert pmap(q0, K) == Fraction(2, 3)
    for t in [Fraction(2, 3), Fraction(3, 4), Fraction(5, 6), Fraction(1, 1)]:
        assert pmap(q0, L_of(t)) - pmap(q0, K) == Fraction(2, 7) * (t - Fraction(2, 3))

    lam = Fraction(7, 12)
    c_vert = [Fraction(0), Fraction(1, 6), Fraction(1, 4)]
    assert lam + sum(c_vert) == 1
    for i in range(3):
        assert lam * q0[i] + c_vert[i] == Fraction(1, 3)
    E = [
        [lam * q0[0] * 3, Fraction(0), Fraction(0)],
        [lam * q0[1] * 3, c_vert[1] * 3, Fraction(0)],
        [lam * q0[2] * 3, Fraction(0), c_vert[2] * 3],
    ]
    for i in range(3):
        assert sum(E[i]) == 1 and all(x >= 0 for x in E[i])

    def pmap_partner(ch, partner):
        tot = Fraction(0)
        for x in range(len(ch[0])):
            for z in range(len(partner[0])):
                tot += max(Fraction(1, 3) * ch[i][x] * partner[i][z] for i in range(3))
        return tot

    gap_partner = pmap_partner(K, E) - pmap_partner(L_of(Fraction(3, 4)), E)
    assert gap_partner == -Fraction(1, 72)

    p_int = [Fraction(1, 30), Fraction(28, 30), Fraction(1, 30)]
    v_tan = [Fraction(1), Fraction(1), Fraction(-2)]
    assert sum(p_int) == 1 and sum(v_tan) == 0

    def fisher_dir(ch, p, v):
        return sum(
            (sum(ch[i][x] * v[i] for i in range(3))) ** 2
            / sum(ch[i][x] * p[i] for i in range(3))
            for x in range(len(ch[0]))
        )

    fK = fisher_dir(K, p_int, v_tan)
    fL = fisher_dir(L_twothirds, p_int, v_tan)
    assert fK == Fraction(87, 19) and fL == Fraction(14, 3)
    assert fK - fL == -Fraction(5, 57)

    emit("[PASS] Theorem 1(c): exact 3x3 circulant witness")
    emit("       t_Blk = 1/2 (garbling M_half & U=3K^T), t_PMAP = 2/3 (9/9 vertices exact 0)")
    emit(f"       3-outcome partner E at t=3/4: P_MAP(K x E) - P_MAP(L_3/4 x E) = {gap_partner}")
    emit(f"       1-LN violation at t=2/3, p=(1/30,28/30,1/30), v=(1,1,-2): F_K - F_L = {fK - fL}")

    # --- Theorems 2 & 3: Arimoto alpha-less-noisy, BISO extremality at alpha=2, breakdown on (1,2) ---
    def eps_mc(alpha, p):
        q = 1.0 - p
        return (1.0 - (q ** alpha + p ** alpha) ** (1.0 / alpha)) / (1.0 - 2.0 ** (1.0 / alpha - 1.0))

    def eps2(p):
        return (2.0 + math.sqrt(2.0)) * (1.0 - math.sqrt(1.0 - 2.0 * p * (1.0 - p)))

    def h2(p):
        return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)

    for k in range(1, 50):
        p = k / 100.0
        q = 1.0 - p
        e2 = eps2(p)
        assert abs(e2 - eps_mc(2.0, p)) < 1e-15
        assert 2.0 * p < e2 < 4.0 * p * q < h2(p)
        s = 2.0 * p
        lhs_sq = (1.0 - (1.0 - 1.0 / math.sqrt(2.0)) * s) ** 2 - (1.0 - s + 0.5 * s * s)
        rhs_sq = (math.sqrt(2.0) - 1.0) * s * (1.0 - s)
        assert abs(lhs_sq - rhs_sq) < 1e-15

    for p in [0.05, 0.15, 0.3, 0.45]:
        q = 1.0 - p
        s = (q - p) ** 2
        e2 = eps2(p)
        for a in [0.1, 0.4, 0.8, 1.5, 3.0]:
            for b in [0.1, 0.7, 1.0, 2.3]:
                for rho in [0.0, 0.25, 0.5, 0.75, 1.0]:
                    R = math.sqrt(a * a + b * b + 2.0 * rho * a * b)
                    w = (a + b) / R
                    delta = (a - b) / R
                    X = math.sqrt(q * q * a * a + p * p * b * b + 2.0 * p * q * rho * a * b)
                    Y = math.sqrt(p * p * a * a + q * q * b * b + 2.0 * p * q * rho * a * b)
                    S = (X * X + Y * Y) / (2.0 * R * R)
                    S0 = (1.0 - s + s * w * w) / 4.0
                    D = ((X * X - Y * Y) / (2.0 * R * R)) ** 2
                    assert abs((D - 4.0 * S0 * (S - S0)) - 0.25 * s * delta * delta * (1.0 - s) * (w * w - 1.0)) < 1e-14
                    assert (X + Y) / R <= math.sqrt(4.0 * p * q + s * w * w) + 1e-14
                    assert (1.0 - e2) * (a + b) + e2 * R >= X + Y - 1e-14

    getcontext().prec = 60

    def dpow(x, y):
        return (y * x.ln()).exp()

    def eps_mc_dec(a, p):
        q = Decimal(1) - p
        inv_a = Decimal(1) / a
        return (Decimal(1) - dpow(dpow(q, a) + dpow(p, a), inv_a)) / (Decimal(1) - dpow(Decimal(2), inv_a - Decimal(1)))

    def C1_dec(a, p):
        q = Decimal(1) - p
        inv_a = Decimal(1) / a
        S0 = dpow(q, a) + dpow(p, a)
        return eps_mc_dec(a, p) * dpow(Decimal(2), inv_a - Decimal(1)) - dpow(S0, inv_a - Decimal(1)) * (
            dpow(q, a - Decimal(1)) * p + dpow(p, a - Decimal(1)) * q
        )

    for alpha_str in ["1.1", "1.3", "1.5", "1.7", "1.85", "1.95"]:
        a = Decimal(alpha_str)
        inv_a = Decimal(1) / a
        p_crit = dpow((dpow(Decimal(2), Decimal(1) - inv_a) - Decimal(1)) / Decimal(2), Decimal(1) / (Decimal(2) - a))
        p_test = min(Decimal("0.25"), p_crit / Decimal(2))
        assert C1_dec(a, p_test) < 0
        r = min(Decimal("1e-4"), p_test / Decimal(10))
        q = Decimal(1) - p_test
        e = eps_mc_dec(a, p_test)
        s_id = Decimal(2) * dpow(Decimal(1) + dpow(r, a), inv_a)
        s_er = dpow(Decimal(2), inv_a) * (Decimal(1) + r)
        s_bsc = Decimal(2) * dpow(dpow(q + p_test * r, a) + dpow(p_test + q * r, a), inv_a)
        assert (Decimal(1) - e) * s_id + e * s_er - s_bsc < 0

    lo, hi = 1.5, 1.6
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if (mid + 1.0) * (2.0 ** (1.0 / mid)) < 4.0:
            lo = mid
        else:
            hi = mid
    alpha_star = 0.5 * (lo + hi)
    assert abs((alpha_star + 1.0) * (2.0 ** (1.0 / alpha_star)) - 4.0) < 1e-14
    assert eps_mc(1.5, 0.45) > 4.0 * 0.45 * 0.55

    weights = [(0.3, 0.1), (0.5, 0.25), (0.2, 0.5)]
    eps_bar = sum(w * eps2(p) for w, p in weights)
    dC_W = sum(w * math.sqrt((1.0 - p) ** 2 + p ** 2) for w, p in weights)
    assert abs(eps_bar - (2.0 + math.sqrt(2.0)) * (1.0 - dC_W)) < 1e-15

    emit("[PASS] Theorems 2 & 3: Arimoto alpha-less-noisy, BISO extremality at alpha=2, and breakdown on (1,2)")
    emit(f"       alpha_* = {alpha_star:.10f} ((alpha_*+1)*2^(1/alpha_*) = 4)")
    emit(f"       p=0.20 chain: 2p={2*0.2:.5f} < eps_2={eps2(0.2):.5f} < 4pq={4*0.2*0.8:.5f} < h_2={h2(0.2):.5f}")

    # --- Theorem 4: Exact Smith normal form diag(1,1,1,2) and mod-p^k kernel counts ---
    A = [
        [1, 1, 1, 1],
        [0, 0, 1, 1],
        [0, 1, 0, 1],
        [0, 1, 1, 0],
    ]
    P = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 1, -1],
    ]
    Q = [
        [1, -1, -1, 1],
        [0, 0, 1, -1],
        [0, 1, 0, -1],
        [0, 0, 0, 1],
    ]

    def matmul(X, Y):
        n = len(X)
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def det_int(M):
        n = len(M)
        if n == 1:
            return M[0][0]
        return sum(((-1) ** c) * M[0][c] * det_int([row[:c] + row[c + 1 :] for row in M[1:]]) for c in range(n))

    assert det_int(P) == -1 and det_int(Q) == -1 and det_int(A) == 2
    assert matmul(matmul(P, A), Q) == [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 2]]

    for p, k in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)]:
        mod = p ** k
        ker = []
        for x3 in range(mod):
            x1 = (-x3) % mod
            x2 = (-x3) % mod
            x0 = (-(x1 + x2 + x3)) % mod
            x = [x0, x1, x2, x3]
            if all(sum(A[r][c] * x[c] for c in range(4)) % mod == 0 for r in range(4)):
                ker.append(tuple(x))
        assert len(ker) == (2 if p == 2 else 1)

    emit("[PASS] Theorem 4: exact Smith normal form diag(1,1,1,2) and mod-p^k kernel counts")
    emit("       |ker(A mod 2^k)| = 2 for k=1,2,3; |ker(A mod p^k)| = 1 for p=3,5")
    emit("")
    emit("ALL PARTNER-EXTENSIONS AND RENYI-ORDERS CHECKS PASSED.")


def main():
    buf = io.StringIO()
    run_all(buf)
    text = buf.getvalue()
    if "--check" in sys.argv:
        ref_path = pathlib.Path(__file__).with_name("verify_partner_renyi.txt")
        expected = ref_path.read_text(encoding="utf-8")
        if text != expected:
            sys.stderr.write("MISMATCH against verify_partner_renyi.txt\n")
            sys.exit(1)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
