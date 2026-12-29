#!/usr/bin/env python3
"""
Exact stdlib-only certificate verification for the chapter
"Harmonic Four-Direction Support Spectrum Dichotomy and Permutation X-Rays".

Checks (all exact, zero external solvers, < 1 s):
  1. Exhaustive verification of the 8 orbit linear identities (B1, B2, A1-A6)
     covering all 24 Type-B (4+6) and 36 Type-A (10-cycle) valid disjoint matching
     pairs for U_4 = {(1,0),(0,1),(1,1),(1,-1)}, proving no K-valued U_4-ghost
     of support 10 exists over any field of characteristic not in {2, 3, 5} with
     all line sizes 2.
  2. Exact verification of the 1-parameter 5+5 10-cycle family and the 6+6 and
     7+7 families for non-harmonic U_mu at six rational cross-ratios mu.
  3. Exact verification of the 4 permutation-pair witnesses (d_H = 4, 6, 7, 9)
     generating the full U_4 Hamming-distance spectrum Z_{>=4} \\ {5}.
  4. Exact verification of the positive-characteristic 5+5 U_4-ghosts in
     F_5^2 (char 5) and F_9^2 (char 3).
  5. Exact verification of the n=7 binary ghost for Alpers--Larman U_5 on 8x8.

Replay:
  python3 verify_harmonic_45.py --check
"""

import itertools
import sys
from collections import defaultdict
from fractions import Fraction


def check_8_orbit_identities():
    # Type B (4+6): P_i = (x_i, y_i), Q_0=(x0,y1), Q_1=(x1,y0), Q_2=(x2,y3), Q_3=(x3,y4), Q_4=(x4,y2)
    P_B = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4)]
    Q_B = [(0, 1), (1, 0), (2, 3), (3, 4), (4, 2)]
    valid_B = [
        p for p in itertools.permutations(range(5))
        if all(P_B[i][0] != Q_B[p[i]][0] and P_B[i][1] != Q_B[p[i]][1] for i in range(5))
    ]
    assert len(valid_B) == 12
    pairs_B = [
        (sp, sm) for sp in valid_B for sm in valid_B
        if all(sp[i] != sm[i] for i in range(5))
    ]
    assert len(pairs_B) == 24

    # Check symmetry reduction of Type B to B1 and B2:
    # Symmetry group: swap 0<->1, cyclic 3-cycle on {2,3,4}, swap sp<->sm.
    def act_B(sp, sm, swap01, rot3, swap_pm):
        # map indices: 0,1 -> swap01; 2,3,4 -> (2 + (k-2+rot3)%3)
        def m(k):
            if k < 2:
                return (1 - k) if swap01 else k
            return 2 + (k - 2 + rot3) % 3
        inv = [0] * 5
        for k in range(5):
            inv[m(k)] = k
        sp2 = tuple(m(sp[inv[i]]) for i in range(5))
        sm2 = tuple(m(sm[inv[i]]) for i in range(5))
        return (sm2, sp2) if swap_pm else (sp2, sm2)

    B1 = ((2, 3, 0, 4, 1), (3, 4, 1, 0, 2))
    B2 = ((2, 3, 1, 4, 0), (3, 4, 0, 1, 2))
    covered_B = set()
    for rep in (B1, B2):
        for s01 in (False, True):
            for r3 in range(3):
                for spm in (False, True):
                    covered_B.add(act_B(rep[0], rep[1], s01, r3, spm))
    assert covered_B == set(pairs_B), f"Type B orbit mismatch: {len(covered_B)} vs {len(pairs_B)}"

    # Type A (10-cycle): P_i=(x_i,y_i), Q_i=(x_i, y_{i+1 mod 5})
    P_A = [(i, i) for i in range(5)]
    Q_A = [(i, (i + 1) % 5) for i in range(5)]
    valid_A = [
        p for p in itertools.permutations(range(5))
        if all((p[i] - i) % 5 in (1, 2, 3) for i in range(5))
    ]
    assert len(valid_A) == 13
    pairs_A = [
        (sp, sm) for sp in valid_A for sm in valid_A
        if all(sp[i] != sm[i] for i in range(5))
    ]
    assert len(pairs_A) == 36

    A_reps = [
        ("A1", (1, 2, 3, 4, 0), (2, 3, 4, 0, 1)),
        ("A2", (1, 2, 3, 4, 0), (3, 4, 0, 1, 2)),
        ("A3", (1, 3, 0, 4, 2), (2, 4, 3, 0, 1)),
        ("A4", (1, 3, 0, 4, 2), (2, 4, 3, 1, 0)),
        ("A5", (1, 3, 0, 4, 2), (3, 2, 4, 0, 1)),
        ("A6", (2, 3, 4, 0, 1), (3, 4, 0, 1, 2)),
    ]
    covered_A = set()
    for _, sp, sm in A_reps:
        for s in range(5):
            a = tuple((sp[(i + s) % 5] - s) % 5 for i in range(5))
            b = tuple((sm[(i + s) % 5] - s) % 5 for i in range(5))
            covered_A.add((a, b))
            covered_A.add((b, a))
    assert covered_A == set(pairs_A), f"Type A orbit mismatch: {len(covered_A)} vs {len(pairs_A)}"

    # Verify the exact integer linear identity for each of the 8 orbits:
    # vars: [x0..x4, y0..y4]
    def verify_lin_id(P_idx, Q_idx, sp, sm, terms, expected_vec):
        acc = [0] * 10
        for sgn_char, idx, coeff in terms:
            ix, iy = P_idx[idx]
            jx, jy = Q_idx[sp[idx] if sgn_char == "+" else sm[idx]]
            sy = 1 if sgn_char == "+" else -1
            acc[ix] += coeff
            acc[5 + iy] += coeff * sy
            acc[jx] -= coeff
            acc[5 + jy] -= coeff * sy
        assert acc == expected_vec, f"Identity mismatch: got {acc}, expected {expected_vec}"

    # B1: E+_1 + E+_2 + E-_0 + E-_2 = 2(x2 - x3)
    verify_lin_id(P_B, Q_B, B1[0], B1[1], [("+", 1, 1), ("+", 2, 1), ("-", 0, 1), ("-", 2, 1)],
                  [0, 0, 2, -2, 0, 0, 0, 0, 0, 0])
    # B2: E+_1 + E+_2 - E-_0 - E-_2 = 2(y2 - y4)
    verify_lin_id(P_B, Q_B, B2[0], B2[1], [("+", 1, 1), ("+", 2, 1), ("-", 0, -1), ("-", 2, -1)],
                  [0, 0, 0, 0, 0, 0, 0, 2, 0, -2])
    # A1: -E+_0 - E+_3 + E-_0 + E-_2 = x1 - x3
    verify_lin_id(P_A, Q_A, A_reps[0][1], A_reps[0][2], [("+", 0, -1), ("+", 3, -1), ("-", 0, 1), ("-", 2, 1)],
                  [0, 1, 0, -1, 0, 0, 0, 0, 0, 0])
    # A2: 2E+_0 + E+_1 + 2E+_2 + 2E-_0 - E-_2 - E-_3 = 5(x0 - x3)
    verify_lin_id(P_A, Q_A, A_reps[1][1], A_reps[1][2],
                  [("+", 0, 2), ("+", 1, 1), ("+", 2, 2), ("-", 0, 2), ("-", 2, -1), ("-", 3, -1)],
                  [5, 0, 0, -5, 0, 0, 0, 0, 0, 0])
    # A3: -E+_0 - E+_2 - E-_0 - E-_3 = x1 - x3
    verify_lin_id(P_A, Q_A, A_reps[2][1], A_reps[2][2], [("+", 0, -1), ("+", 2, -1), ("-", 0, -1), ("-", 3, -1)],
                  [0, 1, 0, -1, 0, 0, 0, 0, 0, 0])
    # A4: -E+_2 - E+_3 - E-_0 + E-_1 + E-_3 = 3(y0 - y3)
    verify_lin_id(P_A, Q_A, A_reps[3][1], A_reps[3][2],
                  [("+", 2, -1), ("+", 3, -1), ("-", 0, -1), ("-", 1, 1), ("-", 3, 1)],
                  [0, 0, 0, 0, 0, 3, 0, 0, -3, 0])
    # A5: -E+_3 - E+_4 - E-_2 - E-_4 = x1 - x3
    verify_lin_id(P_A, Q_A, A_reps[4][1], A_reps[4][2], [("+", 3, -1), ("+", 4, -1), ("-", 2, -1), ("-", 4, -1)],
                  [0, 1, 0, -1, 0, 0, 0, 0, 0, 0])
    # A6: -E+_1 - E+_3 - E-_0 - E-_3 = y0 - y2
    verify_lin_id(P_A, Q_A, A_reps[5][1], A_reps[5][2], [("+", 1, -1), ("+", 3, -1), ("-", 0, -1), ("-", 3, -1)],
                  [0, 0, 0, 0, 0, 1, 0, -1, 0, 0])
    print("[PASS] 8-orbit linear identities verified (24 Type-B + 36 Type-A = 60 pairs exhausted).")


def verify_ghost(pos, neg, invs):
    ps, ns = set(pos), set(neg)
    assert len(ps) == len(pos) and len(ns) == len(neg)
    assert len(ps) == len(ns) and ps.isdisjoint(ns)
    for fn in invs:
        cnt = defaultdict(int)
        for p in ps:
            cnt[fn(p)] += 1
        for p in ns:
            cnt[fn(p)] -= 1
        assert all(v == 0 for v in cnt.values())


def check_nonharmonic_families():
    # Directions: (1,0), (0,1), (1,1), (1, mu) with mu = 1 - lam
    # Line invariants: y, x, y - x, y - mu*x = (lam-1)*x + y
    for mu in [Fraction(-2), Fraction(3), Fraction(-3), Fraction(1, 3), Fraction(2, 3), Fraction(5, 2)]:
        lam = 1 - mu
        invs = [
            lambda p: p[1],
            lambda p: p[0],
            lambda p: p[1] - p[0],
            lambda p, m=mu: p[1] - m * p[0],
        ]
        # 5+5 explicit 10-cycle
        X = [Fraction(0), lam, Fraction(1), Fraction(2), lam + 1]
        Y = [Fraction(0), lam - 1, lam, 1 - lam, Fraction(1)]
        P5 = [(X[i], Y[i]) for i in range(5)]
        Q5 = [(X[i], Y[(i + 1) % 5]) for i in range(5)]
        verify_ghost(P5, Q5, invs)

        # 6+6: (3+3 for {u1,u2,u3}) * (1 - T_{c*u4}) with c = 100
        # (1-x)(1-y)(1-xy) = 1 - x - y + xy - xy + x^2y + xy^2 - x^2y^2 -> +(0,0),(2,1),(1,2) and -(1,0),(0,1),(2,2)
        G3p = [(Fraction(0), Fraction(0)), (Fraction(2), Fraction(1)), (Fraction(1), Fraction(2))]
        G3m = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(2), Fraction(2))]
        c = Fraction(100)
        P6 = G3p + [(x + c, y + c * mu) for x, y in G3m]
        Q6 = G3m + [(x + c, y + c * mu) for x, y in G3p]
        verify_ghost(P6, Q6, invs)

        # 7+7: permutation-inversion 4+4 ghost G minus T_{(1, mu)} G with p = [0, mu, 1, 100]
        p = [Fraction(0), mu, Fraction(1), Fraction(100)]
        G4p = [(p[i] + p[(i + 1) % 4], p[i]) for i in range(4)]
        G4m = [(p[i] + p[(i + 1) % 4], p[(i + 1) % 4]) for i in range(4)]
        F = defaultdict(int)
        for pt in G4p:
            F[pt] += 1
            F[(pt[0] + 1, pt[1] + mu)] -= 1
        for pt in G4m:
            F[pt] -= 1
            F[(pt[0] + 1, pt[1] + mu)] += 1
        P7 = [k for k, v in F.items() if v == 1]
        Q7 = [k for k, v in F.items() if v == -1]
        assert len(P7) == 7 and len(Q7) == 7 and all(v in (-1, 0, 1) for v in F.values())
        verify_ghost(P7, Q7, invs)
    print("[PASS] Non-harmonic 5+5, 6+6, 7+7 families verified for 6 cross-ratios.")


def check_u4_permutation_witnesses():
    invs = [lambda p: p[0], lambda p: p[1], lambda p: p[0] + p[1], lambda p: p[0] - p[1]]
    cases = [
        (4, [1, 3, 0, 2], [2, 0, 3, 1]),
        (6, [1, 2, 0, 5, 3, 4], [2, 0, 1, 4, 5, 3]),
        (7, [1, 2, 4, 7, 0, 5, 3, 6], [1, 5, 2, 0, 6, 4, 7, 3]),
        (9, [1, 5, 2, 0, 7, 3, 9, 6, 4, 8], [4, 0, 1, 3, 7, 8, 2, 5, 9, 6]),
    ]
    for k, pi, sig in cases:
        n = len(pi)
        assert sorted(pi) == list(range(n)) and sorted(sig) == list(range(n))
        diff = [i for i in range(n) if pi[i] != sig[i]]
        assert len(diff) == k
        pos = [(i, pi[i]) for i in diff]
        neg = [(i, sig[i]) for i in diff]
        verify_ghost(pos, neg, invs)
    print("[PASS] U_4 permutation witnesses verified for d_H = 4, 6, 7, 9 (generates Z_{>=4} \\ {5}).")


def check_char_p_witnesses():
    # Char 5 (F_5^2): two parallel lines of slope 2
    P5 = [(t, (2 * t) % 5) for t in range(5)]
    Q5 = [(t, (2 * t + 2) % 5) for t in range(5)]
    invs5 = [
        lambda p: p[0] % 5,
        lambda p: p[1] % 5,
        lambda p: (p[0] + p[1]) % 5,
        lambda p: (p[0] - p[1]) % 5,
    ]
    verify_ghost(P5, Q5, invs5)

    # Char 3 (F_9^2): represent F_9 = F_3[a] / (a^2 + 1) as pairs (c0, c1) mod 3
    def add9(u, v):
        return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)

    def sub9(u, v):
        return ((u[0] - v[0]) % 3, (u[1] - v[1]) % 3)

    # x = (0, a, 1, 1-a, -1-a), y = (0, 1-a, -a, 1, a)
    xs = [(0, 0), (0, 1), (1, 0), (1, 2), (2, 2)]
    ys = [(0, 0), (1, 2), (0, 2), (1, 0), (0, 1)]
    P9 = [(xs[i], ys[i]) for i in range(5)]
    Q9 = [(xs[i], ys[(i + 1) % 5]) for i in range(5)]
    invs9 = [
        lambda p: p[0],
        lambda p: p[1],
        lambda p: add9(p[0], p[1]),
        lambda p: sub9(p[0], p[1]),
    ]
    verify_ghost(P9, Q9, invs9)
    print("[PASS] Positive-characteristic 5+5 U_4-ghosts verified in F_5^2 (char 5) and F_9^2 (char 3).")


def check_u5_n7_refutation():
    P = [(0, 6), (1, 3), (2, 3), (3, 7), (5, 4), (6, 2), (7, 4)]
    M = [(0, 4), (1, 7), (2, 4), (3, 2), (5, 6), (6, 3), (7, 3)]
    invs = [
        lambda p: p[1],
        lambda p: p[0],
        lambda p: p[1] - p[0],
        lambda p: p[1] + p[0],
        lambda p: p[0] + 2 * p[1],
    ]
    verify_ghost(P, M, invs)
    print("[PASS] Alpers--Larman U_5 n=7 binary ghost on 8x8 verified (refutes U_5 n=7 gap).")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] != "--check":
        sys.exit(f"Usage: {sys.argv[0]} [--check]")
    check_8_orbit_identities()
    check_nonharmonic_families()
    check_u4_permutation_witnesses()
    check_char_p_witnesses()
    check_u5_n7_refutation()
    print("ALL CHECKS PASSED.")
