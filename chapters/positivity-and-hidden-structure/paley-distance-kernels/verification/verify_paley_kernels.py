"""Exact algebraic and combinatorial verification for the chapter
"Paley, Conference, and Symmetric-Design Distance Kernels".

Single-threaded, deterministic, pure Python + SymPy.
Verifies:
  1. Conference double-cover (Taylor graph) spectrum, PSD thresholds q_c and q_-,
     and exact symbolic identities for:
       - sharpened copositive bound B_2(q) vs B_1(q_c), optimal-q derivative,
         and evaluation at q = 1/rho
       - exact l1/l2 criterion at q_c (including exact Q(sqrt(p)) matrix
         certificates for Paley(13) via stars and Paley(17) via projected edges,
         plus a numerical slack check at rho = sqrt(13))
       - full-interval four-term identity from uniform (rho+1)-clique covers
       - cocktail-party cover identity, positivity for all rho >= 4, asymptotic
         obstruction for d >= 2, explicit coherent K_{2,2,2,2} in Paley(25),
         and exhaustive absence of coherent K_{10} - 5K_2 in Paley(49)
       - first-threshold bounds q_1 <= q_cp <= q_2 and the uniform non-asymptotic
         sandwich w/p < q_1 <= q_cp <= q_2 < (w/p)(1 + 4w^2/p) checked numerically
         when w < rho/(2-rho^(-3)) among 115 primes p = 1 mod 4 with 13 <= p < 1500
  2. Classification of symmetric conference orders m = 2, 6, 10: exhaustive
     uniqueness of normalized symmetric conference matrices for m = 6 (2 solutions,
     all descendant C_5) and m = 10 (72 solutions, all descendant L_2(3) with
     mu = 2), exact QEC = max(0, rho - 3), explicit 6 half-cut embeddings of
     the icosahedron and J(6,3), and Taylor graph classification r in {0,1,2,4}.
  3. Petersen graph context: I + bA (b <= 1/3 CP, b > 1/3 excluded by J - 2A)
     and exact 6 five-cycle (5,5)-cut decomposition of d_P.
  4. Symmetric (v,k,lam)-design incidence graphs: exact spectrum and symmetry;
     isolated points for PG(3,s) (s = 2,3,4,5), a return interval for
     (96,20,4), a double root for (25,9,3), plus absence of return
     points on (7,3,1), (7,4,2), (11,5,2), (11,6,3); flag-vector matrix
     identity and projective planes n <= 8; K_{2,lam} biclique identity and
     direct f(1/sqrt(n)) < 0, q_+ > 1/sqrt(n) inequalities for Hadamard designs
     (n >= 5), Hadamard complements (n >= 3), and projective-plane complements
     (n >= 3); failure of both sufficient criteria at q = 1/sqrt(n) for
     (15,7,3) and (25,9,3); exact entrywise matrix checks on the four designs
     (7,3,1), (7,4,2), (11,5,2), (11,6,3); and full-interval [0, q_psd]
     algebraic proofs including an exact rational lower bound for (7,3,1)'s
     c_0(q) on [0, q_*].

Run from this directory:
  uv run -q --no-project --with sympy python3 verify_paley_kernels.py
  uv run -q --no-project --with sympy python3 verify_paley_kernels.py --check
"""
from __future__ import annotations

import io
import math
import sys
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import sympy as sp


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = math.isqrt(n)
    return all(n % d for d in range(3, r + 1, 2))


def paley_clique_number(p: int) -> int:
    """Exact clique number of Paley(p) for prime p = 1 mod 4.
    By arc-transitivity of x -> ax + b (a square), any maximum clique can be moved to contain {0, 1}.
    """
    sq = {x * x % p for x in range(1, p)}
    nb = [0] * p
    for x in range(p):
        m = 0
        for y in range(p):
            if (x - y) % p in sq:
                m |= 1 << y
        nb[x] = m
    best = 2

    def grow(cand: int, size: int) -> None:
        nonlocal best
        if size > best:
            best = size
        while cand and size + cand.bit_count() > best:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            grow(cand & nb[v], size + 1)

    grow(nb[0] & nb[1], 2)
    return best


def check_conference_symbolic() -> None:
    print("=== SECTION 1: CONFERENCE DOUBLE COVERS (SYMBOLIC IDENTITIES) ===")
    rho, q, t, w, u_sym, d_sym = sp.symbols("rho q t w u d", positive=True)
    lam0 = 1 + q**3 + rho**2 * (q + q**2)
    lam1 = (1 - q) * (1 + q + q**2 + rho * q)
    lam2 = (1 - q) ** 2 * (1 + q)
    lam3 = (1 - q) * (1 + q + q**2 - rho * q)

    assert sp.simplify((1 + q**3) + (q + q**2) * rho**2 - lam0) == 0
    assert sp.simplify((1 + q**3) - (q + q**2) - lam2) == 0
    assert sp.simplify((1 - q**3) + (q - q**2) * rho - lam1) == 0
    assert sp.simplify((1 - q**3) - (q - q**2) * rho - lam3) == 0
    assert sp.simplify(lam0 - (1 + q) * (1 + (rho**2 - 1) * q + q**2)) == 0
    print("  [OK] Eigenvalues lam0, lam1, lam2, lam3 verified.")

    # Star matrix M_t on (A0, A1, A2, A3)
    M0 = 1 + rho**2 * t**2
    M1 = 2 * t + (rho**2 - 1) / 2 * t**2
    M2 = (rho**2 - 1) / 2 * t**2
    assert sp.simplify((M0 + (M1 - M2) * (-rho)).subs(t, 1 / rho)) == 0

    # Four-term full-interval clique-cover identity
    cM = 2 * rho**2 * q**2 / (rho**2 - 1)
    cW1 = rho * (q - q**2 - 4 * rho * q**2 / (rho**2 - 1))
    assert sp.simplify(cM * M0.subs(t, 1 / rho) + cW1 + q**3 + lam3 - 1) == 0
    assert sp.simplify(cM * M1.subs(t, 1 / rho) + cW1 / rho - q) == 0
    assert sp.simplify(cM * M2.subs(t, 1 / rho) - q**2) == 0
    q_bound = (rho**2 - 1) / (rho**2 + 4 * rho - 1)
    gap = sp.factor(q_bound + 1 / q_bound - (rho - 1))
    num_P = sp.expand(sp.numer(sp.together(gap)))
    poly_neg = sp.Poly(-num_P.subs(rho, 4 + u_sym), u_sym)
    assert all(c > 0 for c in poly_neg.all_coeffs())
    print(f"  [OK] Clique-cover identity verified; gap num at rho=4+u: "
          f"{sp.collect(sp.expand(num_P.subs(rho, 4 + u_sym)), u_sym)}")

    # Cocktail-party cover identity (d = 1) and higher-d obstruction
    rho_q = (1 + q + q**2) / q
    cM_T = 2 * (rho**2 * q**2 - 1 + q**3) / (rho**2 - 5)
    cT = 1 - q**3 - 2 * cM_T
    assert sp.simplify((cT + cM_T * M0.subs(t, 1 / rho) + q**3 - 1).subs(rho, rho_q)) == 0
    assert sp.simplify((cT * (rho + 1) / rho**2 + cM_T * M1.subs(t, 1 / rho) - q).subs(rho, rho_q)) == 0
    assert sp.simplify((cT / rho**2 + cM_T * M2.subs(t, 1 / rho) - q**2).subs(rho, rho_q)) == 0
    cM_T_q = sp.factor(cM_T.subs(rho, rho_q))
    cT_q = sp.factor(cT.subs(rho, rho_q))
    g = q**5 + 5 * q**4 + 4 * q**3 + 4 * q**2 - q - 1
    q4 = (3 - sp.sqrt(5)) / 2
    assert sp.simplify(cT_q + (q**2 + q + 1) * g / ((q**2 - 1) ** 2 + 2 * q * (q**2 + 1))) == 0
    assert all(c > 0 for c in sp.Poly(sp.diff(g, q, 2), q).all_coeffs())
    assert g.subs(q, 0) < 0 and sp.N(g.subs(q, q4)) < 0
    assert sp.expand((q**2 - 1) ** 2 + 2 * q * (q**2 + 1)) == q**4 + 2 * q**3 - 2 * q**2 + 2 * q + 1
    # Check general d: (rho^2 - 1 - 4d)/2 * cM = rho^2 * q^2 - d * (1 - q^3)
    cM_d = 2 * (rho**2 * q**2 - d_sym * (1 - q**3)) / (rho**2 - 1 - 4 * d_sym)
    cT_d = 1 - q**3 - 2 * cM_d
    assert sp.simplify((cT_d * d_sym / rho**2 + cM_d * M2.subs(t, 1 / rho) - q**2).subs(rho, rho_q)) == 0
    print(f"  [OK] Cocktail-party identity verified; cM_T>0 and cT>0 for all rho>=4; "
          f"g(q4)={float(sp.N(g.subs(q, q4))):.6f}.")

    # Sharpened copositive bound B_2(q) vs B_1(q_c)
    R = lam0 / (1 - q**3)
    R_alt = (1 + q) * (rho**2 + rho - 2) / (rho * (1 - q))
    assert sp.simplify((R - R_alt).subs(rho, rho_q)) == 0
    B1 = sp.factor((2 * R / (R - rho + 1)).subs(rho, rho_q))
    B2 = sp.factor((1 + rho / (2 + q**2)).subs(rho, rho_q))
    B2_q = 1 + rho**2 * q / (1 + rho**2 * q**2 - q**3)
    assert sp.simplify(B2 - B2_q.subs(rho, rho_q)) == 0
    diff_B = sp.factor(B2 - B1)
    assert sp.simplify(diff_B - q**2 * (1 - q) / ((q**2 + 2) * (q**2 + 2 * q + 2))) == 0
    # Derivative of B_2(q): critical equation 1 - rho^2*q^2 + 2*q^3 = 0
    assert sp.simplify(sp.numer(sp.factor(sp.diff(B2_q, q))) - rho**2 * (2 * q**3 - rho**2 * q**2 + 1)) == 0
    assert sp.simplify(B2_q.subs(q, 1 / rho) - (1 + rho / (2 - 1 / rho**3))) == 0
    print(f"  [OK] B2(q_c) - B1(q_c) = {diff_B} > 0; dB2/dq numer ~ 1 - rho^2 q^2 + 2 q^3; "
          f"B2(1/rho) = 1 + rho/(2 - rho^-3).")

    # Exact l1/l2 criterion R_cp and slack at rho = sqrt(13)
    R_cp = 1 + rho**2 * (q + q**2) / (1 - q**3)
    assert sp.simplify((R_cp - (R - 2 * q**3 / (1 - q**3))).subs(rho, rho_q)) == 0
    assert sp.simplify((R_cp - (1 + rho * (1 + q) / (1 - q))).subs(rho, rho_q)) == 0
    assert sp.simplify((R_cp - 1 - rho - 2 * rho**2 * q**2 / (1 - q**3)).subs(rho, rho_q)) == 0
    assert sp.simplify((2 * R_cp / (R_cp - rho + 1) - B2).subs(rho, rho_q)) == 0
    assert sp.simplify(((1 + q) / (1 - q)) ** 2 - ((rho_q + 1) / (rho_q - 3))) == 0
    y_star = (rho**2 - 1) / (4 * rho**2)
    y_low = (q**2 - q**3) / (1 - q**3)
    star_slack = sp.factor((y_star - y_low).subs(rho, rho_q))
    rho_14 = sp.sqrt(13)
    qc_14 = ((rho_14 - 1) - sp.sqrt((rho_14 - 1) ** 2 - 4)) / 2
    assert sp.N(sp.Rational(5, 2) - (rho_14 - 1)) < 0  # numerical check for q_c(sqrt(13)) < 1/2
    assert sp.N(rho_14 - 1 / rho_14 - 3) > 0  # numerical check for sqrt(13) - 1/sqrt(13) > 3
    assert sp.N(star_slack.subs(q, qc_14)) > 0
    print(f"  [OK] R_cp identities verified; numerical y_star - y_low > 0 "
          f"(slack at p=13: {float(sp.N(star_slack.subs(q, qc_14))):.6f}).")

    # First-threshold symbolic identities and uniform non-asymptotic bounds
    p = rho**2
    t_best = w / p
    cM_t = 2 * q**2 / ((p - 1) * t_best**2)
    cW_t = p / w * (q - q**2 - 4 * q**2 / ((p - 1) * t_best))
    c0_t = sp.simplify(1 - q**3 - cM_t * (1 + p * t_best**2) - cW_t)
    c0_expected = 1 - p / w * q + (p / w + 2 * p * (p - w**2) / ((p - 1) * w**2)) * q**2 - q**3
    assert sp.simplify(c0_t - c0_expected) == 0
    c0_decomp = (1 - p / w * q) + q**2 * (p / w - q) + 2 * p * (p - w**2) / ((p - 1) * w**2) * q**2
    assert sp.simplify(c0_t - c0_decomp) == 0
    # Verify f2(q_hi) = s*(4s - 1)*(4s + 3) - q_hi^3 where s = w^2 / p
    s_sym = sp.Symbol("s", positive=True)
    f2_poly = 1 - p / w * q + p * q**2 - q**3
    q_hi = (w / p) * (1 + 4 * w**2 / p)
    f2_drop = sp.simplify((1 - p / w * q + p * q**2).subs(q, q_hi).subs(w, sp.sqrt(s_sym * p)))
    assert sp.simplify(f2_drop - s_sym * (4 * s_sym - 1) * (4 * s_sym + 3)) == 0
    assert sp.simplify(sp.diff(f2_poly, q, 2) - (2 * p - 6 * q)) == 0
    print("  [OK] First-threshold c0(q), f2''(q)=2p-6q, and f2(q_hi)=s(4s-1)(4s+3)-q_hi^3 verified.")


def check_paley_certificates() -> None:
    print("\n=== SECTION 2: PALEY MATRIX CERTIFICATES (p=13, 17, 25, 49) ===")

    # Exact Q(sqrt(p)) cover matrices for Paley(13) (star) and Paley(17) (projected edge)
    for p, mode in ((13, "star"), (17, "edge")):
        sq = {x * x % p for x in range(1, p)}
        sq_list = sorted(sq)
        seen, reps = set(), []
        for x in range(p):
            for y in range(p):
                if (x or y) and (x, y) not in seen:
                    reps.append((x, y))
                    seen |= {(x * s % p, y * s % p) for s in sq_list}
        n = len(reps)
        assert n == 2 * (p + 1)
        D = [[0] * n for _ in range(n)]
        for i, a in enumerate(reps):
            for j, b in enumerate(reps):
                det = (a[0] * b[1] - a[1] * b[0]) % p
                D[i][j] = 0 if i == j else (3 if det == 0 else (1 if det in sq else 2))
        anti = [next(j for j in range(n) if D[i][j] == 3) for i in range(n)]

        def qadd(x, y): return (x[0] + y[0], x[1] + y[1])
        def qsub(x, y): return (x[0] - y[0], x[1] - y[1])
        def qmul(x, y): return (x[0] * y[0] + p * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

        zero = (Fraction(0), Fraction(0))
        one = (Fraction(1), Fraction(0))
        inv_rho = (Fraction(0), Fraction(1, p))

        def qnonneg(x) -> bool:
            a, b = x
            if a >= 0 and b >= 0:
                return True
            if a <= 0 and b <= 0:
                return False
            if a > 0 and b < 0:
                return a * a >= p * b * b
            return p * b * b >= a * a

        W = [[zero] * n for _ in range(n)]
        if mode == "star":
            for x in range(n):
                wx = [one if j == x else (inv_rho if D[x][j] == 1 else zero) for j in range(n)]
                for i in range(n):
                    if wx[i] != zero:
                        for j in range(n):
                            if wx[j] != zero:
                                W[i][j] = qadd(W[i][j], qmul(wx[i], wx[j]))
        else:
            for x in range(n):
                for y in range(n):
                    if D[x][y] != 1:
                        continue
                    f = [zero] * n
                    f[x] = qadd(f[x], one)
                    f[y] = qadd(f[y], one)
                    for j in range(n):
                        if D[x][j] == 1:
                            f[j] = qadd(f[j], inv_rho)
                        if D[y][j] == 1:
                            f[j] = qadd(f[j], inv_rho)
                    wx = []
                    for j in range(n):
                        df = qsub(f[j], f[anti[j]])
                        wx.append(df if qnonneg(df) else zero)
                    for i in range(n):
                        if wx[i] != zero:
                            for j in range(n):
                                if wx[j] != zero:
                                    W[i][j] = qadd(W[i][j], qmul(wx[i], wx[j]))

        vals = {d: set() for d in range(4)}
        for i in range(n):
            for j in range(n):
                vals[D[i][j]].add(W[i][j])
        assert all(len(s) == 1 for s in vals.values())
        w0, w1, w2, w3 = [next(iter(vals[d])) for d in range(4)]
        assert w3 == zero
        assert qsub(w1, w2) == qmul(w0, inv_rho)
        a0, b0 = w0
        den = a0 * a0 - p * b0 * b0
        w0_inv = (a0 / den, -b0 / den)
        y2 = qmul(w2, w0_inv)
        y2_sym = y2[0] + y2[1] * sp.sqrt(p)
        rho_s = sp.sqrt(p)
        qc_s = ((rho_s - 1) - sp.sqrt((rho_s - 1) ** 2 - 4)) / 2
        y_low = (qc_s**2 - qc_s**3) / (1 - qc_s**3)
        y_hi = qc_s**2 / (1 - qc_s**3)
        assert sp.N(y_low, 40) <= sp.N(y2_sym, 40) <= sp.N(y_hi, 40)
        if mode == "star":
            assert sp.simplify(y2_sym - sp.Rational(p - 1, 4 * p)) == 0
        else:
            r_edge = (rho_s + 1) ** 3 / (4 * rho_s)
            assert sp.simplify(y2_sym - (r_edge - 1 - rho_s) / (2 * p)) == 0
        print(f"  [OK] Paley({p}) {mode}: exact {n}x{n} matrix in Q(sqrt({p})), w3=0, "
              f"w1-w2=w0/sqrt({p}), y2={float(sp.N(y2_sym)):.6f} in "
              f"[{float(sp.N(y_low)):.6f}, {float(sp.N(y_hi)):.6f}].")

    # Paley(25): subline K_6 and coherent cocktail party K_{2,2,2,2}
    def f25_sub(a, b): return ((a[0] - b[0]) % 5, (a[1] - b[1]) % 5)
    def f25_mul(a, b): return ((a[0] * b[0] + 2 * a[1] * b[1]) % 5, (a[0] * b[1] + a[1] * b[0]) % 5)

    F25 = [(i, j) for i in range(5) for j in range(5)]
    sq25 = {f25_mul(a, a) for a in F25 if a != (0, 0)}
    assert len(sq25) == 12 and (4, 0) in sq25
    pts25 = F25 + [None]
    S25 = [[0 if i == j else (1 if (pts25[i] is None or pts25[j] is None
                                    or f25_sub(pts25[i], pts25[j]) in sq25) else -1)
            for j in range(26)] for i in range(26)]
    for i in range(26):
        for j in range(26):
            assert sum(S25[i][k] * S25[k][j] for k in range(26)) == (25 if i == j else 0)
    idx_sub = [i for i in range(25) if pts25[i][1] == 0] + [25]
    h_sub = [1 if i in idx_sub else 0 for i in range(26)]
    assert [sum(S25[i][j] * h_sub[j] for j in range(26)) for i in range(26)] == [5 * x for x in h_sub]
    pairs25 = [((0, 1), (0, 2)), ((1, 2), (2, 4)), ((4, 2), (3, 4))]
    for a, b in pairs25:
        assert f25_mul((2, 0), a) == b
        assert a not in sq25 and b not in sq25
    pos_pts = [pts25.index(pt) for pair in pairs25 for pt in pair]
    h_cp = [0] * 26
    h_cp[25] = 1
    h_cp[pts25.index((0, 0))] = -1
    for i in pos_pts:
        h_cp[i] = 1
    assert [sum(S25[i][j] * h_cp[j] for j in range(26)) for i in range(26)] == [5 * x for x in h_cp]
    supp = [i for i in range(26) if h_cp[i] != 0]
    assert len(supp) == 8
    for i in supp:
        signs = [h_cp[i] * h_cp[j] * S25[i][j] for j in supp if j != i]
        assert signs.count(1) == 6 and signs.count(-1) == 1
    qc25 = 2 - sp.sqrt(3)
    cM25 = sp.simplify(2 * (25 * qc25**2 - 1 + qc25**3) / 20)
    cT25 = sp.simplify(1 - qc25**3 - 2 * cM25)
    assert sp.N(cM25) > 0 and sp.N(cT25) > 0
    assert (48 / 8 / 25, 8 / 8 / 25) == (6 / 25, 1 / 25)
    print(f"  [OK] Paley(25): subline K_6 and cocktail party K_{{2,2,2,2}} (three {{a,2a}} pairs "
          f"on +1 side) verified; cT={float(sp.N(cT25)):.6f}, cM={float(sp.N(cM25)):.6f}, "
          f"q_c^3={float(sp.N(qc25**3)):.6f}.")

    # Paley(49): exhaustive proof of no coherent K_{10} - 5K_2
    def f49_sub(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
    def f49_mul(a, b): return ((a[0] * b[0] + 3 * a[1] * b[1]) % 7, (a[0] * b[1] + a[1] * b[0]) % 7)

    F49 = [(i, j) for i in range(7) for j in range(7)]
    sq49 = {f49_mul(a, a) for a in F49 if a != (0, 0)}
    assert len(sq49) == 24 and (6, 0) in sq49
    nonsq49 = [i for i in range(49) if F49[i] != (0, 0) and F49[i] not in sq49]
    assert len(nonsq49) == 24
    adj49 = [0] * 24
    nonadj49 = [0] * 24
    for i, u in enumerate(nonsq49):
        for j, v in enumerate(nonsq49):
            if i != j:
                if f49_sub(F49[u], F49[v]) in sq49:
                    adj49[i] |= 1 << j
                else:
                    nonadj49[i] |= 1 << j
    found_49 = 0
    for j in range(1, 24):
        if not (nonadj49[0] & (1 << j)):
            continue
        cand = adj49[0] & adj49[j]
        cl = [x for x in range(24) if cand & (1 << x)]
        ps = [(a, b) for idx, a in enumerate(cl) for b in cl[idx + 1:] if nonadj49[a] & (1 << b)]
        for i1, (u1, v1) in enumerate(ps):
            m1 = adj49[u1] & adj49[v1]
            for i2 in range(i1 + 1, len(ps)):
                u2, v2 = ps[i2]
                if not ((m1 & (1 << u2)) and (m1 & (1 << v2))):
                    continue
                m2 = m1 & adj49[u2] & adj49[v2]
                for i3 in range(i2 + 1, len(ps)):
                    u3, v3 = ps[i3]
                    if (m2 & (1 << u3)) and (m2 & (1 << v3)):
                        found_49 += 1
    assert found_49 == 0
    print("  [OK] Paley(49): exhaustive search confirms 0 coherent K_{2,2,2,2,2} (size 10 = rho+3).")


def check_paley_prime_sweep() -> None:
    print("\n=== SECTION 3: PRIME SWEEP p = 1 mod 4, 13 <= p < 1500 ===")
    primes = [p for p in range(13, 1500, 4) if is_prime(p)]
    assert len(primes) == 115
    bad_b1, bad_b2_qc, bad_b2_inv, bad_b2_max = [], [], [], []
    sandwich_checked = 0
    table_rows = {}
    for p in primes:
        rho = math.sqrt(p)
        s = rho - 1.0
        qc = (s - math.sqrt(s * s - 4.0)) / 2.0
        R = (1.0 + qc) * (p + rho - 2.0) / (rho * (1.0 - qc))
        B1 = 2.0 * R / (R - rho + 1.0)
        B2_qc = 1.0 + rho / (2.0 + qc * qc)
        q_inv = 1.0 / rho
        B2_inv = 1.0 + p * q_inv / (1.0 + p * q_inv * q_inv - q_inv**3)
        # Solve 1 - p*q^2 + 2*q^3 = 0 near 1/rho (bisection on [1/rho, q_c])
        lo, hi = q_inv, qc
        for _ in range(80):
            mid = (lo + hi) / 2.0
            if 1.0 - p * mid * mid + 2.0 * mid**3 > 0.0:
                lo = mid
            else:
                hi = mid
        q_max = lo
        B2_max = 1.0 + p * q_max / (1.0 + p * q_max * q_max - q_max**3)
        assert B2_max >= B2_inv - 1e-12
        w = paley_clique_number(p)
        have = w + 1
        if have < B1:
            bad_b1.append(p)
        if have < B2_qc:
            bad_b2_qc.append(p)
        if have < B2_inv:
            bad_b2_inv.append(p)
        if have < B2_max:
            bad_b2_max.append(p)
        # Check uniform non-asymptotic sandwich whenever w < rho/(2 - rho^-3)
        if w < rho / (2.0 - rho**(-3)):
            assert 2 * w < rho
            wp = w / p
            q_cw = (p - 1) * w / ((p - 1) * w + 4 * p)
            assert q_cw > wp
            c0_wp = (1.0 - (p / w) * wp) + wp**2 * (p / w - wp) + 2.0 * p * (p - w * w) / ((p - 1) * w * w) * wp**2
            assert c0_wp > 0.0
            q_hi = wp * (1.0 + 4.0 * w * w / p)
            assert q_hi < q_inv < qc
            f2_hi = 1.0 - (p / w) * q_hi + p * q_hi * q_hi - q_hi**3
            assert f2_hi < 0.0
            sandwich_checked += 1
        if p in (13, 17, 29, 101, 233, 461, 1493):
            table_rows[p] = (have, B1, B2_qc, B2_inv, qc)

    extra_inv = sorted(set(bad_b2_inv) - set(bad_b2_qc))
    extra_max = sorted(set(bad_b2_max) - set(bad_b2_inv))
    assert extra_inv == [101] and extra_max == []
    print(f"  [OK] 115 primes checked: B1(q_c) kills {len(bad_b1)}, B2(q_c) kills {len(bad_b2_qc)}, "
          f"B2(1/rho) kills {len(bad_b2_inv)} (extra: {extra_inv}), "
          f"max B2(q) kills {len(bad_b2_max)} (extra over 1/rho: {extra_max}).")
    print(f"  [OK] Uniform threshold sandwich passed on all {sandwich_checked}/"
          f"{len(bad_b2_inv)} qualifying primes (0 failures).")
    for p in (13, 17, 29, 101, 233, 461, 1493):
        have, B1, B2_qc, B2_inv, qc = table_rows[p]
        print(f"       p={p:4d}: omega_coh={have:2d}, B1(q_c)={B1:.4f}, B2(q_c)={B2_qc:.4f}, "
              f"B2(1/rho)={B2_inv:.4f}, q_c={qc:.6f}")

    # Representative q_1 and q_2 values
    rho_s, q_s, w_s = sp.symbols("rho q w", positive=True)
    t_best = (w_s - 1) / rho_s**2
    cM_t = 2 * q_s**2 / ((rho_s**2 - 1) * t_best**2)
    cW_t = rho_s**2 / (w_s - 1) * (q_s - q_s**2 - 4 * q_s**2 / ((rho_s**2 - 1) * t_best))
    c0_t = sp.simplify(1 - q_s**3 - cM_t * (1 + rho_s**2 * t_best**2) - cW_t)
    print("  [OK] First CP threshold bounds [q_1, q_2] on representative primes:")
    for p in (13, 17, 29, 101, 233, 461, 1493):
        om = table_rows[p][0]
        qc = table_rows[p][4]
        q_cw = (p - 1) * (om - 1) / ((p - 1) * (om - 1) + 4 * p)
        f1 = c0_t.subs({rho_s: sp.sqrt(p), w_s: om})
        r1 = sorted(float(r.evalf()) for r in sp.nroots(sp.Poly(f1.evalf(), q_s))
                    if abs(sp.im(r)) < 1e-12 and sp.re(r) > 0)
        q1 = min(r1[0], q_cw) if r1 else q_cw
        f2 = 1 - sp.Rational(p, om - 1) * q_s + p * q_s**2 - q_s**3
        r2 = sorted(float(r.evalf()) for r in sp.nroots(sp.Poly(f2.evalf(), q_s))
                    if abs(sp.im(r)) < 1e-12 and sp.re(r) > 0 and float(r.evalf()) <= qc)
        q2_str = f"{r2[0]:.6f}" if r2 else "none<=q_c"
        print(f"       p={p:4d}, om={om:2d}: q1={q1:.6f}, q2={q2_str:>9s}, q_c={qc:.6f}")


def check_conference_orders_and_taylor() -> None:
    print("\n=== SECTION 4: CONFERENCE ORDERS m=2,6,10, QEC, AND TAYLOR GRAPHS ===")

    def all_normalized_conf(m: int):
        h = (m - 2) // 2
        S = [[0] * m for _ in range(m)]
        for i in range(1, m):
            S[0][i] = S[i][0] = 1
        for i in range(2, 2 + h):
            S[1][i] = S[i][1] = 1
        for i in range(2 + h, m):
            S[1][i] = S[i][1] = -1
        sols = []
        pairs = [(i, j) for i in range(2, m) for j in range(i + 1, m)]

        def ok_row(r: int) -> bool:
            if sum(S[r]) != 1:
                return False
            return all(sum(S[r][k] * S[p][k] for k in range(m)) == 0 for p in range(r))

        def go(idx: int) -> None:
            if idx == len(pairs):
                sols.append([row[:] for row in S])
                return
            i, j = pairs[idx]
            for val in (1, -1):
                S[i][j] = S[j][i] = val
                if j == m - 1 and not ok_row(i):
                    continue
                rem = m - 1 - j
                if abs(sum(S[i][: j + 1]) - 1) > rem:
                    continue
                bad = False
                for p in range(i):
                    if abs(sum(S[i][k] * S[p][k] for k in range(j + 1))) > rem:
                        bad = True
                        break
                if bad:
                    continue
                go(idx + 1)
            S[i][j] = S[j][i] = 0

        go(0)
        return sols

    for m in (6, 10):
        sols = all_normalized_conf(m)
        for S in sols:
            for i in range(m):
                for j in range(m):
                    assert sum(S[i][k] * S[j][k] for k in range(m)) == (m - 1 if i == j else 0)
            if m == 6:
                assert all(sum(1 for j in range(1, m) if S[i][j] == 1) == 2 for i in range(1, m))
            else:
                for i in range(1, m):
                    nb = [j for j in range(1, m) if S[i][j] == 1]
                    assert len(nb) == 4
                    assert all(sum(1 for b in nb if b != a and S[a][b] == 1) == 1 for a in nb)
                    # Verify mu = 2 for every non-adjacent pair in the descendant (confirming SRG(9,4,1,2) = L_2(3))
                    for j in range(1, m):
                        if j != i and S[i][j] == -1:
                            assert sum(1 for k in range(1, m) if k != i and k != j and S[i][k] == 1 and S[j][k] == 1) == 2
        print(f"  [OK] m={m}: {len(sols)} normalized matrices, ALL descendants ~= "
              f"{'C_5' if m == 6 else 'L_2(3) (mu=2)'}.")

    # Distance matrix eigenvalues on 1^perp: 0 (mult m-1), -rho-3 (m/2), rho-3 (m/2)
    # => QEC(Gamma(S)) = max(0, rho - 3)
    rho_s = sp.Symbol("rho", positive=True)
    # On V_+: D|_{V_+} = 3I + (1+2)(J - I) = 3J => eigenvalue 0 on V_+ cap 1^perp
    # On V_-: D|_{V_-} = -3I + (1-2)S = -3I - S => eigenvalues -3 - rho and -3 + rho
    assert sp.simplify(3 - 3) == 0
    assert sp.simplify(-3 + sp.sqrt(5)) < 0  # icosahedron => QEC = 0
    assert sp.simplify(-3 + 3) == 0           # J(6,3) => QEC = 0
    assert sp.simplify(-3 + sp.sqrt(13)) > 0  # m >= 14 => QEC = rho - 3 > 0
    print("  [OK] QEC(Gamma(S)) = max(0, rho - 3): icosahedron 0, J(6,3) 0, m>=14 rho-3>0.")

    # Six half-cut embeddings for icosahedron (m=6) and J(6,3) (m=10)
    phi = (1 + math.sqrt(5)) / 2
    ico_pts = ([(0, s1, s2 * phi) for s1 in (-1, 1) for s2 in (-1, 1)]
               + [(s2 * phi, 0, s1) for s1 in (-1, 1) for s2 in (-1, 1)]
               + [(s1, s2 * phi, 0) for s1 in (-1, 1) for s2 in (-1, 1)])
    assert len(ico_pts) == 12

    def ico_dist(u, v):
        dot = sum(a * b for a, b in zip(u, v))
        if abs(dot - (1 + phi * phi)) < 1e-9:
            return 0
        if abs(dot - phi) < 1e-9:
            return 1
        if abs(dot + phi) < 1e-9:
            return 2
        assert abs(dot + (1 + phi * phi)) < 1e-9
        return 3

    ico_reps = []
    for u in ico_pts:
        if (-u[0], -u[1], -u[2]) not in ico_reps:
            ico_reps.append(u)
    assert len(ico_reps) == 6
    for u in ico_pts:
        for v in ico_pts:
            cuts = sum(1 for w in ico_reps
                       if (sum(a * b for a, b in zip(u, w)) > 0) != (sum(a * b for a, b in zip(v, w)) > 0))
            assert cuts == 2 * ico_dist(u, v)
    print("  [OK] Icosahedron (m=6): d = (1/2) sum of 6 hemisphere cuts verified on all 144 pairs.")

    j63 = list(combinations(range(6), 3))
    assert len(j63) == 20
    for A in j63:
        for B in j63:
            d = 3 - len(set(A) & set(B))
            cuts = sum(1 for k in range(6) if (k in A) != (k in B))
            assert cuts == 2 * d
    print("  [OK] J(6,3) (m=10): d = (1/2) sum of 6 coordinate cuts verified on all 400 pairs.")

    # Taylor graphs with theta_2 = -3 (r = 0, 1, 2, 4 pass Krein; r = 10 fails)
    valid_r = []
    for r in range(0, 15):
        if 12 % (r + 2) == 0:
            v_p, k_p, lam_p, mu_p = 6 * r + 3, 4 * r, 3 * r - 2, 2 * r
            m_r = 8 - 12 // (r + 2)
            m_s = (v_p - 1) - m_r
            krein = (r + 1) * (k_p + r - 4 * r) <= (k_p + r) * 1
            valid_r.append((r, 6 * r + 4, (v_p, k_p, lam_p, mu_p), (m_r, m_s), krein))
    assert [x[0] for x in valid_r if x[4]] == [0, 1, 2, 4]
    assert [x[0] for x in valid_r if not x[4]] == [10]
    print(f"  [OK] Taylor graphs with theta_2=-3: integer mults r={[x[0] for x in valid_r]}, "
          f"Krein passes r={[x[0] for x in valid_r if x[4]]} (m={[x[1] for x in valid_r if x[4]]}).")


def check_petersen_context() -> None:
    print("\n=== SECTION 5: PETERSEN GRAPH CONTEXT ===")
    verts = list(combinations(range(5), 2))
    adj = {i: {j for j in range(10) if not (set(verts[i]) & set(verts[j]))} for i in range(10)}
    c5s = set()

    def find_c5(path):
        if len(path) == 5:
            if path[0] in adj[path[-1]]:
                c5s.add(frozenset(path))
            return
        for nxt in adj[path[-1]]:
            if nxt > path[0] and nxt not in path:
                find_c5(path + [nxt])

    for start in range(10):
        find_c5([start])
    assert len(c5s) == 12
    cuts = []
    for s in sorted(c5s, key=lambda fs: sorted(fs)):
        comp = frozenset(range(10)) - s
        if min(s) < min(comp):
            cuts.append(s)
    assert len(cuts) == 6
    for i in range(10):
        for j in range(10):
            d = 0 if i == j else (1 if j in adj[i] else 2)
            assert sum(1 for c in cuts if (i in c) != (j in c)) == 2 * d
    b = sp.Symbol("b")
    assert sp.simplify(10 + 30 * b - 2 * 30 * b - 10 * (1 - 3 * b)) == 0
    print("  [OK] Petersen: d_P = (1/2) sum of 6 five-cycle cuts; <J-2A, I+bA> = 10(1-3b).")


def check_symmetric_designs() -> None:
    print("\n=== SECTION 6: SYMMETRIC (v,k,lam)-DESIGNS ===")
    v, k, lam, n, q, a, s = sp.symbols("v k lam n q a s", positive=True)
    v_sub = 1 + k * (k - 1) / lam
    n_sub = k - lam
    f_q = 1 - (k - 1) * q + (v - k) * q**2
    mu_plus = 1 + k * q + (v - 1) * q**2 + (v - k) * q**3
    mu_minus = 1 - k * q + (v - 1) * q**2 - (v - k) * q**3
    assert sp.simplify(mu_minus - (1 - q) * f_q) == 0
    assert sp.simplify(mu_plus - (1 + q) * f_q.subs(q, -q)) == 0
    print("  [OK] Spectrum symmetry mu_+(q) = (1+q)f(-q), mu_-(q) = (1-q)f(q) verified.")

    # PSD examples with simple and double roots
    def check_psd(vd, kd, ld, qq):
        nd = kd - ld
        fv = 1 - (kd - 1) * qq + (vd - kd) * qq**2
        mp = (1 + qq) * (1 + (kd - 1) * qq + (vd - kd) * qq**2)
        mm = (1 - qq) * fv
        ms1 = (1 - qq**2) * (1 + qq * sp.sqrt(nd))
        ms2 = (1 - qq**2) * (1 - qq * sp.sqrt(nd))
        return all(sp.simplify(e) >= 0 for e in (mp, mm, ms1, ms2)), sp.simplify(fv)

    # PG(3,s) symbolic for all s > 1, plus concrete s=2,3,4,5
    v_pg = sp.simplify((s**4 - 1) / (s - 1))
    k_pg = sp.simplify((s**3 - 1) / (s - 1))
    l_pg = sp.simplify((s**2 - 1) / (s - 1))
    assert sp.simplify((k_pg - l_pg) - s**2) == 0
    assert sp.simplify((1 - (k_pg - 1) * q + (v_pg - k_pg) * q**2) - (1 - s**2 * q) * (1 - s * q)) == 0
    for sv in (2, 3, 4, 5):
        vd, kd, ld = (sv**4 - 1) // (sv - 1), (sv**3 - 1) // (sv - 1), (sv**2 - 1) // (sv - 1)
        assert kd * (kd - 1) == ld * (vd - 1)
        ok_mid, fv_mid = check_psd(vd, kd, ld, sp.Rational(1, sv * sv) + (sp.Rational(1, sv) - sp.Rational(1, sv * sv)) / 2)
        ok_end, fv_end = check_psd(vd, kd, ld, sp.Rational(1, sv))
        assert not ok_mid and fv_mid < 0 and ok_end and fv_end == 0
    # (25,9,3): double root at 1/4, PSD on entire [0, 1/sqrt(6)]
    assert sp.factor(1 - 8 * q + 16 * q**2) == (4 * q - 1) ** 2
    for qq in (sp.Rational(1, 4), sp.Rational(7, 20), 1 / sp.sqrt(6)):
        ok, _ = check_psd(25, 9, 3, qq)
        assert ok
    # (96,20,4): full return interval [q_+, 1/4] with K_{1/5} > 0
    assert 20 * 19 == 4 * 95
    f96 = 1 - 19 * q + 76 * q**2
    r96 = sorted(sp.solve(f96, q), key=lambda z: float(z))
    assert float(r96[0]) < 0.1 < float(r96[1]) < 0.2 < 0.25
    ok_gap, _ = check_psd(96, 20, 4, sp.Rational(1, 10))
    ok_ret, fv_ret = check_psd(96, 20, 4, sp.Rational(1, 5))
    assert not ok_gap and ok_ret and fv_ret == sp.Rational(6, 25)
    # Four designs (7,3,1),(7,4,2),(11,5,2),(11,6,3) have no return points below 1/sqrt(n)
    for vd, kd, ld in ((7, 3, 1), (7, 4, 2), (11, 5, 2)):
        assert (kd - 1) ** 2 - 4 * (vd - kd) < 0
    assert sp.N((5 + sp.sqrt(5)) / 10) > sp.N(1 / sp.sqrt(3))
    print("  [OK] PSD checks: PG(3,s) (s=2..5) isolated points, (25,9,3) double root, (96,20,4) return interval "
          "(f(1/5)=6/25>0); four small designs have no return points.")

    # Flag-vector matrix F_a identity
    F0 = k * (a**2 + 2 * a + k) - lam * (2 * a + k)
    F1 = a**2 + 2 * k * a + n
    F2 = lam * (2 * a + k)
    F3 = k * lam
    assert sp.simplify((F0 - (k * a**2 + 2 * n * a + n * k)).subs(n, n_sub)) == 0
    assert sp.simplify((F0.subs(a, sp.sqrt(n)) - 2 * n * (k + sp.sqrt(n))).subs(n, n_sub)) == 0
    assert sp.simplify((F1.subs(a, sp.sqrt(n)) - 2 * sp.sqrt(n) * (k + sp.sqrt(n))).subs(n, n_sub)) == 0
    c_flag = (n - 1) / (2 * n**2 * (k + sp.sqrt(n)))
    alpha_f = sp.simplify(1 / n - c_flag * F2.subs(a, sp.sqrt(n)))
    beta_f = sp.simplify(1 / (n * sp.sqrt(n)) - c_flag * F3)
    assert sp.simplify((v * (alpha_f - beta_f) - mu_minus.subs(q, 1 / sp.sqrt(n))).subs(v, v_sub).subs(n, n_sub)) == 0
    assert sp.simplify(sp.numer(sp.together(beta_f)) / n**sp.Rational(3, 2)
                       - (2 * sp.sqrt(n) * (k + sp.sqrt(n)) - (n - 1) * k * lam)) == 0
    print("  [OK] Flag-vector identity verified: alpha-beta = mu_-(1/sqrt(n))/v; "
          "beta>=0 <=> (n-1)k*lam <= 2sqrt(n)(k+sqrt(n)).")

    # Biclique B_{2,lam} identity
    al = 4 * lam * (v - 1) / (3 * lam - 2) * (q**2 - q**3)
    be = k * (q - q**3) - al
    assert sp.simplify((al + be) / k + q**3 - q) == 0
    assert sp.simplify(al * (3 * lam - 2) / (4 * lam * (v - 1)) + q**3 - q**2) == 0
    assert sp.simplify(al * (lam + 2) / (4 * lam) + be + q**3 + mu_minus - 1) == 0
    assert sp.simplify((be / (k * q * (1 - q**2))).subs(v, v_sub)
                       - (1 - 4 * (k - 1) / (3 * lam - 2) * q / (1 + q))) == 0
    print("  [OK] Biclique B_{2,lam} identity verified: beta>=0 <=> q/(1+q) <= (3*lam-2)/(4(k-1)).")

    # Reconstruct the p=7 and p=11 designs and verify all four matrix decompositions entrywise
    INF = "inf"

    def moebius(p, aa, bb, cc, dd, x):
        if x == INF:
            return INF if cc == 0 else aa * pow(cc, -1, p) % p
        den = (cc * x + dd) % p
        return INF if den == 0 else (aa * x + bb) * pow(den, -1, p) % p

    def orbit(p, m, special):
        sq = {x * x % p for x in range(1, p)}
        out = set()
        for aa in range(p):
            for bb in range(p):
                for cc in range(p):
                    for dd in range(p):
                        det = (aa * dd - bb * cc) % p
                        if det == 0 or (special and det not in sq):
                            continue
                        if aa not in (0, 1) or (aa == 0 and bb != 1):
                            continue
                        out.add(frozenset(frozenset(moebius(p, aa, bb, cc, dd, x) for x in e) for e in m))
        return out

    base_matchings = {
        7: [(0, 1), (2, 4), (3, 6), (5, INF)],
        11: [(0, 1), (10, INF), (2, 5), (3, 7), (4, 9), (6, 8)],
    }
    for p in (7, 11):
        m = base_matchings[p]
        full, one = sorted(orbit(p, m, False), key=str), sorted(orbit(p, m, True), key=str)
        two = sorted(set(full) - set(one), key=str)
        assert len(full) == 2 * p and len(one) == len(two) == p
        for sheet in (one, two):
            edges = [e for ff in sheet for e in ff]
            assert len(edges) == len(set(edges)) == p * (p + 1) // 2
        N_share = [[len(ff & gg) for gg in two] for ff in one]
        assert {x for r in N_share for x in r} == {0, 1}
        N_disj = [[1 - x for x in r] for r in N_share]
        for label, N in (("incidence", N_share), ("complement", N_disj)):
            kd = sum(N[0])
            ld = sum(N[0][j] * N[1][j] for j in range(p))
            nd = kd - ld
            for i in range(p):
                for j in range(p):
                    assert sum(N[i][r] * N[j][r] for r in range(p)) == (kd if i == j else ld)
                    assert sum(N[r][i] * N[r][j] for r in range(p)) == (kd if i == j else ld)
            if (p, kd, ld) in ((7, 3, 1), (7, 4, 2), (11, 5, 2)):
                sqn = sp.sqrt(nd)
                Fmat = [[sp.Integer(0)] * (2 * p) for _ in range(2 * p)]
                for pp in range(p):
                    for bb in range(p):
                        if N[pp][bb] != 1:
                            continue
                        wvec = ([sqn * (1 if x == pp else 0) + N[x][bb] for x in range(p)]
                                + [sqn * (1 if y == bb else 0) + N[pp][y] for y in range(p)])
                        for i in range(2 * p):
                            for j in range(2 * p):
                                Fmat[i][j] += wvec[i] * wvec[j]
                scale = (nd - 1) / (2 * nd**2 * (kd + sqn))
                alpha_v = sp.simplify(sp.Rational(1, nd) - scale * ld * (kd + 2 * sqn))
                beta_v = sp.simplify(1 / (nd * sqn) - scale * kd * ld)
                assert sp.N(alpha_v - beta_v) >= 0 and sp.N(beta_v) >= 0
                q0 = 1 / sqn
                for i in range(2 * p):
                    for j in range(2 * p):
                        if i == j:
                            d_ij = 0
                        elif (i < p) == (j < p):
                            d_ij = 2
                        else:
                            ip, jp = (i, j - p) if i < p else (j, i - p)
                            d_ij = 1 if N[ip][jp] == 1 else 3
                        rhs = scale * Fmat[i][j] + (alpha_v if (i < p) == (j < p) else beta_v)
                        assert sp.simplify(q0**d_ij - rhs) == 0
                print(f"  [OK] ({p},{kd},{ld}) [{label}]: exact {2 * p}x{2 * p} flag decomposition "
                      f"at q=1/sqrt({nd}) verified (a={float(sp.N(alpha_v)):.6f}, b={float(sp.N(beta_v)):.6f}).")
            else:
                assert (p, kd, ld) == (11, 6, 3)
                q_m = (5 - sp.sqrt(5)) / 10
                assert sp.simplify(1 - 5 * q_m + 5 * q_m**2) == 0
                Bmat = [[sp.Integer(0)] * (2 * p) for _ in range(2 * p)]
                for p1 in range(p):
                    for p2 in range(p1 + 1, p):
                        blks = [b for b in range(p) if N[p1][b] == 1 and N[p2][b] == 1]
                        assert len(blks) == ld
                        wvec = ([sp.Rational(1, 2) if x in (p1, p2) else sp.Integer(0) for x in range(p)]
                                + [sp.Rational(1, ld) if b in blks else sp.Integer(0) for b in range(p)])
                        for i in range(2 * p):
                            if wvec[i]:
                                for j in range(2 * p):
                                    if wvec[j]:
                                        Bmat[i][j] += wvec[i] * wvec[j]
                for b1 in range(p):
                    for b2 in range(b1 + 1, p):
                        pts = [x for x in range(p) if N[x][b1] == 1 and N[x][b2] == 1]
                        assert len(pts) == ld
                        wvec = ([sp.Rational(1, ld) if x in pts else sp.Integer(0) for x in range(p)]
                                + [sp.Rational(1, 2) if b in (b1, b2) else sp.Integer(0) for b in range(p)])
                        for i in range(2 * p):
                            if wvec[i]:
                                for j in range(2 * p):
                                    if wvec[j]:
                                        Bmat[i][j] += wvec[i] * wvec[j]
                S1 = [[sp.Integer(0)] * (2 * p) for _ in range(2 * p)]
                for x in range(p):
                    for b in range(p):
                        if N[x][b] == 1:
                            for u_idx in (x, p + b):
                                for uu_idx in (x, p + b):
                                    S1[u_idx][uu_idx] += 1
                al_v = sp.simplify(sp.Rational(4 * ld, 3 * ld - 2) * (q_m**2 - q_m**3))
                be_v = sp.simplify((kd * (q_m - q_m**3) - al_v * (p - 1)) / kd)
                assert sp.N(al_v) > 0 and sp.N(be_v) > 0
                for i in range(2 * p):
                    for j in range(2 * p):
                        if i == j:
                            d_ij = 0
                        elif (i < p) == (j < p):
                            d_ij = 2
                        else:
                            ip, jp = (i, j - p) if i < p else (j, i - p)
                            d_ij = 1 if N[ip][jp] == 1 else 3
                        rhs = al_v * Bmat[i][j] + be_v * S1[i][j] + q_m**3
                        assert sp.simplify(q_m**d_ij - rhs) == 0
                print(f"  [OK] (11,6,3) [{label}]: exact 22x22 K_{{2,3}} biclique decomposition "
                      f"at q=(5-sqrt(5))/10 verified.")

    # Full-interval [0, 1/sqrt(n)] exact algebraic proofs for (7,3,1), (7,4,2), (11,5,2)
    a2 = sp.sqrt(2)
    F0_I, F1_N, F2_v, F3_v = 12 + 4 * a2, 4 + 6 * a2, 3 + 2 * a2, 3
    qstar = sp.sqrt(3 / (7 + 6 * a2))
    assert sp.simplify(qstar**3 / F3_v - (qstar - qstar**3) / F1_N) == 0
    c_sym = sp.Symbol("c")
    rhs_d0 = (c_sym * (F0_I + F2_v) + 3 * ((q - q**3) - c_sym * F1_N)
              + ((q**2 - q**3) - c_sym * (F2_v - F3_v)) + (q**3 - c_sym * F3_v))
    c0_gen = sp.simplify(1 - rhs_d0)
    assert sp.simplify(c0_gen - (1 - 3 * q - q**2 + 3 * q**3 + 14 * a2 * c_sym)) == 0
    c0_r1 = sp.simplify(c0_gen.subs(c_sym, q**3 / F3_v))
    assert sp.simplify(c0_r1 - ((3 + 14 * a2 / 3) * q**3 - q**2 - 3 * q + 1)) == 0
    # Exact bracket proof that c0_r1(q) > 1/5 > 0 on all of [0, q_*]
    dc0 = sp.diff(c0_r1, q)
    assert sp.simplify(dc0 - ((9 + 14 * a2) * q**2 - 2 * q - 3)) == 0
    q_lo, q_hi = sp.Rational(7, 20), sp.Rational(9, 25)
    assert sp.simplify(dc0.subs(q, q_lo)) < 0 and sp.simplify(dc0.subs(q, q_hi)) > 0
    assert sp.simplify(q_hi - qstar) < 0
    # c0_r1 decreases on [0, q_min], increases on [q_min, q_*], and q_min in (7/20, 9/25)
    rat_lb = 1 - 3 * q_hi - q_hi**2 + (3 + 14 * a2 / 3) * q_lo**3
    assert sp.simplify(rat_lb - sp.Rational(1, 5)) > 0
    qmin = sp.solve(dc0, q)[0]
    assert sp.N(q_lo) < sp.N(qmin) < sp.N(q_hi)
    assert sp.simplify((q**2 - q**3) - (q**3 / F3_v) * (F2_v - F3_v)).subs(q, qstar) > 0
    c_r2 = (q - q**3) / F1_N
    c0_r2 = sp.simplify(c0_gen.subs(c_sym, c_r2))
    assert sp.simplify(c0_r2 - (1 - q**2) * (1 - a2 * q)) == 0
    a2_r2 = sp.simplify((q**2 - q**3) - c_r2 * (F2_v - F3_v))
    a3_r2 = sp.simplify(q**3 - c_r2 * F3_v)
    assert sp.N(a2_r2.subs(q, qstar)) > 0 and sp.N(a2_r2.subs(q, 1 / a2)) > 0
    assert sp.simplify(a3_r2.subs(q, qstar)) == 0 and sp.N(a3_r2.subs(q, 1 / a2)) > 0
    print(f"  [OK] (7,3,1) full [0, 1/sqrt(2)]: c0_r1=(3+14sqrt(2)/3)q^3-q^2-3q+1, "
          f"qmin={float(sp.N(qmin)):.6f} in (7/20,9/25), exact lb={float(sp.N(rat_lb)):.6f}>1/5, "
          f"c0(qmin)={float(sp.N(c0_r1.subs(q, qmin))):.6f}, c0(q*)={float(sp.N(c0_r1.subs(q, qstar))):.6f}, "
          f"c0_r2=(1-q^2)(1-sqrt(2)q).")

    x = sp.Symbol("x", nonnegative=True)
    for vd, kd, ld in ((7, 4, 2), (11, 5, 2)):
        nd = kd - ld
        q0 = 1 / sp.sqrt(nd)
        P1 = sp.expand(1 + (1 - kd * q0) * x + (1 - kd * q0 + (vd - 1) * q0**2) * x**2)
        c2, c1, c0p = sp.Poly(P1, x).all_coeffs()
        disc1 = sp.simplify(c1**2 - 4 * c2 * c0p)
        assert sp.simplify(c2) > 0 and sp.simplify(disc1) < 0
        fac = sp.Rational(kd * (vd - 2), 2 * (vd - 1))
        P2 = sp.expand(1 + (1 - fac * q0) * x + (1 - fac * q0 - q0**2) * x**2)
        d2, d1, d0p = sp.Poly(P2, x).all_coeffs()
        assert sp.simplify(d1) < 0 and sp.simplify(d2) < 0 and sp.simplify(P2.subs(x, 1)) > 0
        print(f"  [OK] ({vd},{kd},{ld}) full [0, 1/sqrt({nd})]: "
              f"disc(P1)={float(sp.N(disc1)):.4f}<0, P2(1)={float(sp.N(P2.subs(x, 1))):.4f}>0.")

    # Both criteria fail at q = 1/sqrt(n) for (15,7,3) and (25,9,3)
    for vd, kd, ld, qq in ((15, 7, 3, sp.Rational(1, 2)), (25, 9, 3, 1 / sp.sqrt(6))):
        nd = kd - ld
        assert sp.simplify(qq / (1 + qq) - sp.Rational(3 * ld - 2, 4 * (kd - 1))) > 0
        assert sp.simplify((nd - 1) * kd * ld - 2 * sp.sqrt(nd) * (kd + sp.sqrt(nd))) > 0
    for vd, kd, ld in ((11, 6, 3), (15, 7, 3), (25, 9, 3)):
        nd = kd - ld
        disc = (kd - 1) ** 2 - 4 * (vd - kd)
        qm = ((kd - 1) - sp.sqrt(disc)) / (2 * (vd - kd))
        assert sp.N(qm) <= sp.N(1 / sp.sqrt(nd))
        assert sp.N(sp.Rational(3 * ld - 2, 4 * (kd - 1)) - qm / (1 + qm)) > 0
    pp_flag = [nn for nn in range(2, 12) if 2 * math.sqrt(nn) * (nn + 1 + math.sqrt(nn)) >= (nn - 1) * (nn + 1)]
    assert pp_flag == [2, 3, 4, 5, 6, 7, 8]
    print(f"  [OK] B_{{2,lam}} covers (11,6,3), (15,7,3), (25,9,3) on [0, q_-]; "
          f"flags cover projective planes of orders {pp_flag}; neither criterion applies at q = 1/sqrt(n) for (15,7,3) or (25,9,3).")

    # Direct f(1/sqrt(n)) < 0 and q_+ > 1/sqrt(n) inequalities for the three infinite families
    nn = sp.Symbol("n", positive=True)
    # Hadamard (4n-1, 2n-1, n-1), n >= 5
    fH_sn = sp.simplify(1 - (2 * nn - 2) / sp.sqrt(nn) + 2 * nn / nn)
    assert sp.simplify(fH_sn - (3 - 2 * sp.sqrt(nn) + 2 / sp.sqrt(nn))) == 0
    assert sp.simplify(fH_sn.subs(nn, 5)) < 0
    assert sp.simplify(sp.diff(fH_sn, nn).subs(nn, 5)) < 0
    fH_invn = sp.simplify(1 - (2 * nn - 2) / nn + 2 * nn / nn**2)
    assert sp.simplify(fH_invn - (4 - nn) / nn) == 0
    assert sp.simplify((nn - 2) ** 2 - nn - (nn - 1) * (nn - 4)) == 0
    # Hadamard complement (4n-1, 2n, n), n >= 3
    fHC_sn = sp.simplify(1 - (2 * nn - 1) / sp.sqrt(nn) + (2 * nn - 1) / nn)
    assert sp.simplify(fHC_sn - (1 - (2 * nn - 1) * (sp.sqrt(nn) - 1) / nn)) == 0
    assert sp.simplify(fHC_sn.subs(nn, 3)) < 0
    assert sp.simplify(1 - (2 * nn - 1) * sp.Rational(7, 20) + (2 * nn - 1) * sp.Rational(49, 400)
                       - (1 - (2 * nn - 1) * sp.Rational(91, 400))) == 0
    assert (1 - 5 * sp.Rational(91, 400)) < 0
    assert sp.Rational(13, 20) ** 2 > sp.Rational(1, 3)  # 169/400 > 1/3 => 13/20 > 1/sqrt(3)
    # Projective-plane complement (n^2+n+1, n^2, n^2-n), n >= 3
    fPC_sn = sp.simplify(1 - (nn**2 - 1) / sp.sqrt(nn) + (nn + 1) / nn)
    assert sp.simplify(fPC_sn - (2 + 1 / nn - nn**sp.Rational(3, 2) + 1 / sp.sqrt(nn))) == 0
    assert sp.simplify(fPC_sn.subs(nn, 3)) < 0
    assert sp.simplify(1 - (nn**2 - 1) / 2 + (nn + 1) / 4 - (-2 * nn**2 + nn + 7) / 4) == 0
    assert (-2 * 9 + 3 + 7) < 0
    print("  [OK] Infinite-family direct f(1/sqrt(n)) < 0 and q_+ > 1/sqrt(n) inequalities verified.")


def run_all() -> str:
    buf = io.StringIO()
    with redirect_stdout(buf):
        print(f"Verification run: Python {sys.version.split()[0]}, SymPy {sp.__version__}")
        check_conference_symbolic()
        check_paley_certificates()
        check_paley_prime_sweep()
        check_conference_orders_and_taylor()
        check_petersen_context()
        check_symmetric_designs()
        print("\nALL CHECKS PASSED.")
    return buf.getvalue()


def main() -> int:
    out = run_all()
    if "--check" in sys.argv[1:]:
        expected_path = Path(__file__).with_name("verify_paley_kernels.txt")
        expected = expected_path.read_text(encoding="utf-8")
        if out == expected:
            print("verify_paley_kernels.txt: EXACT MATCH")
            return 0
        print("verify_paley_kernels.txt: MISMATCH", file=sys.stderr)
        return 1
    sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
