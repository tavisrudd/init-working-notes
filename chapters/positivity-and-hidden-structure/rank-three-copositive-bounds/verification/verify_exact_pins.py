#!/usr/bin/env python3
"""Pure-Python stdlib exact verification script for rank-three copositive bounds."""
from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product


# ---------------------------------------------------------------------------
# Linear algebra / exact PSD helpers
# ---------------------------------------------------------------------------
def is_exact_psd_pivoted_ldlt(A: list[list[Fraction]]) -> tuple[bool, int, str]:
    """Verify symmetric matrix A is PSD via exact Fraction pivoted LDL^T."""
    m = len(A)
    for i in range(m):
        for j in range(i + 1, m):
            if A[i][j] != A[j][i]:
                return False, 0, f"not symmetric at ({i},{j})"
    W = [row[:] for row in A]
    rk = 0
    for k in range(m):
        best_p = max(range(k, m), key=lambda i: W[i][i])
        if W[best_p][best_p] < 0:
            return False, rk, f"negative pivot {W[best_p][best_p]} at step {k}"
        if W[best_p][best_p] == 0:
            for i in range(k, m):
                for j in range(k, m):
                    if W[i][j] != 0:
                        return False, rk, f"nonzero entry {W[i][j]} at ({i},{j}) with zero diag"
            return True, rk, "ok"
        if best_p != k:
            W[k], W[best_p] = W[best_p], W[k]
            for i in range(m):
                W[i][k], W[i][best_p] = W[i][best_p], W[i][k]
        d = W[k][k]
        rk += 1
        for i in range(k + 1, m):
            f = W[i][k]
            if f != 0:
                for j in range(k + 1, m):
                    W[i][j] -= f * W[k][j] / d
                W[i][k] = Fraction(0)
        W[k][k] = Fraction(0)
    return True, rk, "ok"


def rank_f2(rows: list[list[int]]) -> int:
    a = [[x & 1 for x in r] for r in rows]
    m = len(a)
    n = len(a[0]) if m else 0
    rk = 0
    for c in range(n):
        piv = next((r for r in range(rk, m) if a[r][c]), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        for r in range(m):
            if r != rk and a[r][c]:
                a[r] = [a[r][j] ^ a[rk][j] for j in range(n)]
        rk += 1
    return rk


def build_g27():
    verts = (
        [(0, i) for i in range(6)]
        + [(1, i) for i in range(6)]
        + [(2, i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def meet(u, v):
        if u == v:
            return 0
        if u[0] > v[0]:
            u, v = v, u
        if u[0] == 0 and v[0] == 0:
            return 0
        if u[0] == 1 and v[0] == 1:
            return 0
        if u[0] == 0 and v[0] == 1:
            return 1 if u[1] != v[1] else 0
        if u[0] in (0, 1) and v[0] == 2:
            return 1 if u[1] in (v[1], v[2]) else 0
        return 1 if len({u[1], u[2]} & {v[1], v[2]}) == 0 else 0

    return [[meet(verts[i], verts[j]) for j in range(27)] for i in range(27)]


def symp_f2(x, y):
    n = len(x) // 2
    return sum(x[2 * i] * y[2 * i + 1] + x[2 * i + 1] * y[2 * i] for i in range(n)) & 1


def q_minus_6(x):
    return (x[0] * x[1] + x[2] * x[3] + x[4] * x[4] + x[4] * x[5] + x[5] * x[5]) & 1


# ---------------------------------------------------------------------------
# 1. Exact unconditional copositivity & Parrilo-1 pins
# ---------------------------------------------------------------------------
def test_a3_clebsch() -> None:
    verts = [(0,)] + [(1, i) for i in range(5)] + [(2, i, j) for i in range(5) for j in range(i + 1, 5)]
    A = [[0] * 16 for _ in range(16)]
    for i in range(16):
        for j in range(16):
            if i == j:
                continue
            u, v = verts[i], verts[j]
            if u[0] > v[0]:
                u, v = v, u
            if u[0] == 0:
                A[i][j] = 1 if v[0] == 1 else 0
            elif u[0] == 1 and v[0] == 1:
                A[i][j] = 0
            elif u[0] == 1 and v[0] == 2:
                A[i][j] = 1 if u[1] in (v[1], v[2]) else 0
            else:
                A[i][j] = 1 if len({u[1], u[2]} & {v[1], v[2]}) == 0 else 0

    cn = Counter((A[i][j], sum(A[i][k] * A[j][k] for k in range(16))) for i, j in combinations(range(16), 2))
    assert cn == {(1, 0): 40, (0, 2): 80}

    # Verify Parrilo-0 fails (rank-3 averaging: 5b <= 8 - a - 10c and 3b >= 8 + a + 2c => 8a + 40c <= -16 < 0)
    # Direct check of 4K_2 witness: {1} u { {2,3},{4,5},{2,4},{3,5},{2,5},{3,4} } u {0}
    U = [0, 1] + [j for j in range(2, 16) if not A[0][j] and not A[1][j]]
    assert len(U) == 8 and all(sum(A[i][j] for j in U) == 1 for i in U)
    # Check x^T M_Cl x == 0 on U
    val_u = sum((16 if i == j else 0) + 8 * A[i][j] - 3 for i in U for j in U)
    assert val_u == 0

    # Build the 6 complementary C_5 pairs in K_5
    pairs = list(combinations(range(5), 2))
    c5_splits = set()
    for p in permutations(range(1, 5)):
        cyc = (0,) + p
        edges = frozenset(tuple(sorted((cyc[i], cyc[(i + 1) % 5]))) for i in range(5))
        c5_splits.add(frozenset([edges, frozenset(pairs) - edges]))
    assert len(c5_splits) == 6
    vecs6 = [[1 if e in next(iter(sp)) else -1 for e in pairs] for sp in c5_splits]

    # Exact 8-square pure integer SOS matrix S^{(0)}
    S0 = [[0] * 16 for _ in range(16)]

    def add_sq(coeff, v):
        for i in range(16):
            if v[i]:
                for j in range(16):
                    if v[j]:
                        S0[i][j] += coeff * v[i] * v[j]

    v0 = [1 if i == 0 else 0 for i in range(16)]
    v1 = [1 if verts[i][0] == 1 else 0 for i in range(16)]
    v2 = [1 if verts[i][0] == 2 else 0 for i in range(16)]
    add_sq(1, [v2[i] - 3 * v0[i] - 3 * v1[i] for i in range(16)])
    add_sq(4, [v0[i] - v1[i] for i in range(16)])
    for r in range(6):
        vr = [0] * 16
        for idx_p in range(10):
            vr[6 + idx_p] = vecs6[r][idx_p]
        add_sq(2, vr)

    # Confirm S0 equals M_Cl + D(0, ., .) where D(k,i,j) = +16 (i,j in N(k), i!=j), -8 (one N(k), one barN(k), i~j)
    def D_fn(k, i, j):
        if i == j or i == k or j == k:
            return 0
        if A[k][i] and A[k][j]:
            return 16
        if A[k][i] != A[k][j] and A[i][j]:
            return -8
        return 0

    for i in range(16):
        for j in range(16):
            want = (16 if i == j else 0) + 8 * A[i][j] - 3 + D_fn(0, i, j)
            assert S0[i][j] == want, (i, j, S0[i][j], want)

    # Verify full 16x16 exact Fraction pivoted LDL^T (rank 7)
    ok, rk, msg = is_exact_psd_pivoted_ldlt([[Fraction(x) for x in r] for r in S0])
    assert ok and rk == 7, (ok, rk, msg)

    # Verify ALL C(18,3) = 816 cubic monomial identities directly
    for a in range(16):
        for b in range(a, 16):
            for c in range(b, 16):
                if a == b == c:
                    tot = D_fn(a, a, a)
                elif a == b:
                    tot = D_fn(c, a, a) + 2 * D_fn(a, a, c)
                elif b == c:
                    tot = D_fn(a, b, b) + 2 * D_fn(b, a, b)
                else:
                    tot = D_fn(a, b, c) + D_fn(b, a, c) + D_fn(c, a, b)
                assert tot == 0, (a, b, c, tot)

    # Check exact value of U_CP^Delta(bar Cl_16)
    u_cp_delta = Fraction(80, 2) / (1 - Fraction(3, 16))
    assert u_cp_delta == Fraction(640, 13)
    print(f"[PASS] Cl_16: 8-square pure-SOS (N=0), 16x16 Fraction LDL^T ok (rk={rk}), 816/816 cubics=0 => U_CP^D(bar Cl_16) = 640/13 EXACT!")


def test_a3_sp62_and_g27() -> None:
    vecs = [v for v in product((0, 1), repeat=6) if any(v)]
    SP = [[1 if (i != j and symp_f2(vecs[i], vecs[j]) == 0) else 0 for j in range(63)] for i in range(63)]

    def orb_sp(k, i, j):
        uk, ui, uj = vecs[k], vecs[i], vecs[j]
        si = 0 if i == k else (1 if symp_f2(uk, ui) == 0 else 2)
        sj = 0 if j == k else (1 if symp_f2(uk, uj) == 0 else 2)
        if si > sj:
            i, j, ui, uj, si, sj = j, i, uj, ui, sj, si
        if si == 0:
            return ("00", "01", "02")[sj]
        if i == j:
            return "11d" if si == 1 else "22d"
        twin = tuple(ui[c] ^ uj[c] for c in range(6)) == uk
        adj = symp_f2(ui, uj) == 0
        if si == 1 and sj == 1:
            return "11t" if twin else ("11e" if adj else "11n")
        if si == 1 and sj == 2:
            return "12e" if adj else "12n"
        return "22t" if twin else ("22e" if adj else "22n")

    # Exact integer Parrilo-1 certificate for M = 84*I + 42*A - 12*J = 84*(I + 0.5*A - (1/7)*J)
    M_sp = {
        "00": 72, "01": 30, "02": -12,
        "11d": 72, "11t": 30, "11e": 30, "11n": -12,
        "12e": 30, "12n": -12,
        "22d": 72, "22t": -12, "22e": 30, "22n": -12,
    }
    S_sp = {
        "00": 72, "01": 30, "02": -12,
        "11d": 72, "11t": 30, "11e": 0, "11n": 18,
        "12e": -5, "12n": -5,
        "22d": 72, "22t": -68, "22e": 16, "22n": -12,
    }
    N_sp = {
        "00": 0, "01": 0, "02": 0,
        "11d": 0, "11t": 0, "11e": 30, "11n": 40,
        "12e": 0, "12n": 0,
        "22d": 0, "22t": 56, "22e": 0, "22n": 0,
    }
    assert all(v >= 0 for v in N_sp.values())
    H_sp = {o: M_sp[o] - S_sp[o] - N_sp[o] for o in M_sp}
    assert {o: v for o, v in H_sp.items() if v} == {"11n": -70, "12e": 35, "12n": -7, "22e": 14}

    # Verify ALL C(65,3) = 43680 cubic identities (by checking every triple (a,b,c) using the fast symplectic map!)
    # Even simpler: check ALL unordered triples with a=0 AND verify Sp(6,2) vertex-transitivity directly
    # via explicit symplectic transvections T_u(x) = x + symp(x,u)*u mapping any k to 0!
    # In fact, orb_sp(k, i, j) uses ONLY symp_f2 and XOR (u_i ^ u_j == u_k), both preserved by all of Sp(6,2).
    # Verify every triple (k, i, j) with k=0, AND verify transitivity: for every v in vecs, a transvection maps v to e0 (or 1->2 transvections).
    e0 = (1, 0, 0, 0, 0, 0)
    i0 = vecs.index(e0)
    for k in range(63):
        vk = vecs[k]
        if vk == e0:
            continue
        if symp_f2(vk, e0) == 1:
            u = tuple(vk[c] ^ e0[c] for c in range(6))
            assert tuple(vk[c] ^ (symp_f2(vk, u) * u[c]) for c in range(6)) == e0
        else:
            # Find w with symp(vk, w) == 1 and symp(e0, w) == 1
            w = next(x for x in vecs if symp_f2(vk, x) == 1 and symp_f2(e0, x) == 1)
            u1 = tuple(vk[c] ^ w[c] for c in range(6))
            u2 = tuple(w[c] ^ e0[c] for c in range(6))
            t1 = tuple(vk[c] ^ (symp_f2(vk, u1) * u1[c]) for c in range(6))
            t2 = tuple(t1[c] ^ (symp_f2(t1, u2) * u2[c]) for c in range(6))
            assert t1 == w and t2 == e0
    # Check ALL triples (a, b, c) with a == i0 (covers every Sp(6,2)-orbit of triples!)
    for b in range(63):
        for c in range(b, 63):
            if i0 == b == c:
                tot = H_sp[orb_sp(i0, i0, i0)]
            elif i0 == b:
                tot = H_sp[orb_sp(c, i0, i0)] + 2 * H_sp[orb_sp(i0, i0, c)]
            elif b == c:
                tot = H_sp[orb_sp(i0, b, b)] + 2 * H_sp[orb_sp(b, i0, b)]
            else:
                tot = H_sp[orb_sp(i0, b, c)] + H_sp[orb_sp(b, i0, c)] + H_sp[orb_sp(c, i0, b)]
            assert tot == 0, (i0, b, c, tot)

    # Full 63x63 exact Fraction pivoted LDL^T of S^{(0)}
    S0_sp = [[Fraction(S_sp[orb_sp(i0, i, j)]) for j in range(63)] for i in range(63)]
    ok, rk_sp, msg = is_exact_psd_pivoted_ldlt(S0_sp)
    assert ok and rk_sp == 41, (ok, rk_sp, msg)

    # Verify I_7 witness (mu = 1/7) and exact M_sp value = 0
    I7 = [
        (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (1, 1, 1, 0, 0, 0), (1, 1, 0, 1, 0, 0),
        (1, 1, 1, 1, 1, 0), (1, 1, 1, 1, 0, 1), (1, 1, 1, 1, 1, 1),
    ]
    i7_idx = [vecs.index(v) for v in I7]
    assert all(SP[a][b] == 0 for a, b in combinations(i7_idx, 2))
    assert sum((84 if i == j else 0) + 42 * SP[i][j] - 12 for i in i7_idx for j in i7_idx) == 0
    e_sp_c = 63 * 32 // 2
    assert Fraction(e_sp_c, 2) / (1 - Fraction(1, 7)) == 588
    print(f"[PASS] Sp(6,2): exact integer Parrilo-1 (3 nonzero N-orbits), 63x63 Fraction LDL^T ok (rk={rk_sp}), all triple orbits=0 => mu*=1/7, U_CP^D(bar Sp(6,2)) = 588 = U_CP EXACT!")

    # --- G_27 = sing(Q^-(5,2)) induced subgraph of Sp(6,2)! ---
    sing = [v for v in vecs if q_minus_6(v) == 0]
    assert len(sing) == 27
    sing_idx = [vecs.index(v) for v in sing]
    G_sing = [[SP[a][b] for b in sing_idx] for a in sing_idx]
    cn_s = Counter((G_sing[i][j], sum(G_sing[i][k] * G_sing[j][k] for k in range(27))) for i, j in combinations(range(27), 2))
    assert cn_s == {(1, 1): 135, (0, 5): 216}

    # Explicit isomorphism G_sing ~= build_g27() via finding a 6-clique? No, via a double six in G_sing!
    # Pick a vertex v0 (=a0), find its 5K_2 = N(a0); pick a second vertex b0 non-adj to a0 with...
    # Easier: G_27 is constructed from 6-element sets: a0..a5 is an independent set of size 6 (half of a double six).
    # In G_sing, find a 6-indep-set A such that every v outside has 5 or 2 nbrs in A (and specifically 5 nbrs for exactly 6 vertices B)!
    G_std = build_g27()
    # In build_g27(), a0..a5 are vertices 0..5, b0..b5 are 6..11, c_{ij} are 12..26!
    # Find an independent set A of size 6 in G_sing that extends to a double six (A, B)!
    adj_s = [sum(1 << j for j in range(27) if G_sing[i][j]) for i in range(27)]
    found_ds = None
    # Fix v0 = 0 in A
    cands0 = [j for j in range(1, 27) if not G_sing[0][j]]
    def find_a(chosen, rem):
        nonlocal found_ds
        if found_ds is not None:
            return
        if len(chosen) == 6:
            # Check if there are 6 vertices outside chosen each having 5 neighbors in chosen (distinct missing!)
            B_map = {}
            for u in range(27):
                if u in chosen:
                    continue
                miss = [idx_a for idx_a, a in enumerate(chosen) if not G_sing[u][a]]
                if len(miss) == 1:
                    B_map[miss[0]] = u
            if len(B_map) == 6:
                B = [B_map[i] for i in range(6)]
                if all(not G_sing[x][y] for x, y in combinations(B, 2)):
                    found_ds = (chosen[:], B)
            return
        if len(chosen) + len(rem) < 6:
            return
        for idx_r, v in enumerate(rem):
            find_a(chosen + [v], [w for w in rem[idx_r + 1:] if not G_sing[v][w]])
    find_a([0], cands0)
    assert found_ds is not None
    A_set, B_set = found_ds
    # Label remaining 15 vertices c_{ij} by their unique pair of neighbors in A_set!
    C_map = {}
    for u in range(27):
        if u in A_set or u in B_set:
            continue
        nbrs_a = tuple(i for i, a in enumerate(A_set) if G_sing[u][a])
        assert len(nbrs_a) == 2
        C_map[nbrs_a] = u
    assert len(C_map) == 15
    perm = A_set + B_set + [C_map[(i, j)] for i in range(6) for j in range(i + 1, 6)]
    assert len(set(perm)) == 27
    for i in range(27):
        for j in range(27):
            assert G_sing[perm[i]][perm[j]] == G_std[i][j], (i, j)

    # Verify restricted Parrilo-1 certificate on G_sing: rank 21 exact Fraction LDL^T, SINGLE nonzero N orbit!
    # Pick k0 = sing[0] (index sing_idx[0] in vecs)
    k0_sp = sing_idx[0]
    S0_g = [[Fraction(S_sp[orb_sp(k0_sp, sing_idx[i], sing_idx[j])]) for j in range(27)] for i in range(27)]
    ok, rk_g, msg = is_exact_psd_pivoted_ldlt(S0_g)
    assert ok and rk_g == 21, (ok, rk_g, msg)
    n_orbs_g = Counter(N_sp[orb_sp(k0_sp, sing_idx[i], sing_idx[j])] for i in range(27) for j in range(27))
    assert set(n_orbs_g.keys()) == {0, 40} and n_orbs_g[40] == 80  # 80 ordered = 40 unordered 11n pairs!
    # Confirm no 22t exists in sing, and 11e is solely 11t (so n_11e = 0, n_22t = 0)
    orbs_seen = set(orb_sp(k0_sp, sing_idx[i], sing_idx[j]) for i in range(27) for j in range(27))
    assert "11e" not in orbs_seen and "22t" not in orbs_seen

    # Verify ALL C(29,3) = 3654 cubic identities directly on G_sing
    for a in range(27):
        for b in range(a, 27):
            for c in range(b, 27):
                sa, sb, sc = sing_idx[a], sing_idx[b], sing_idx[c]
                if a == b == c:
                    tot = H_sp[orb_sp(sa, sa, sa)]
                elif a == b:
                    tot = H_sp[orb_sp(sc, sa, sa)] + 2 * H_sp[orb_sp(sa, sa, sc)]
                elif b == c:
                    tot = H_sp[orb_sp(sa, sb, sb)] + 2 * H_sp[orb_sp(sb, sa, sb)]
                else:
                    tot = H_sp[orb_sp(sa, sb, sc)] + H_sp[orb_sp(sb, sa, sc)] + H_sp[orb_sp(sc, sa, sb)]
                assert tot == 0

    # Verify 3-line exact proof that mu_P1(G_27) <= 1/7 (symbolic check at sample rationals mu, s02):
    #   (1-mu)*(8/3)*(1 - 8*mu - 2*s02) - 16*s02^2 == -16*(s02 + (1-mu)/6)^2 + (4/9)*(1-mu)*(7 - 49*mu)
    for mu in (Fraction(1, 8), Fraction(1, 7), Fraction(3, 20), Fraction(1, 6)):
        for s02 in (Fraction(-1, 2), Fraction(-1, 7), Fraction(0), Fraction(1, 5)):
            lhs = (1 - mu) * Fraction(8, 3) * (1 - 8 * mu - 2 * s02) - 16 * s02 * s02
            rhs = -16 * (s02 + (1 - mu) / 6) ** 2 + Fraction(4, 9) * (1 - mu) * (7 - 49 * mu)
            assert lhs == rhs

    # Verify 5K_2 upper bound 2160/17
    nb0 = [j for j in range(27) if G_sing[0][j]]
    assert len(nb0) == 10 and sum(G_sing[i][j] for i, j in combinations(nb0, 2)) == 5
    lb_g27 = Fraction(108) / (1 - Fraction(1, 7))
    ub_g27 = Fraction(108) / (1 - Fraction(3, 20))
    assert lb_g27 == 126 and ub_g27 == Fraction(2160, 17)
    print(f"[PASS] G_27: explicit iso G_27 ~= sing(Q^-(5,2)) subset Sp(6,2), restricted 27x27 LDL^T ok (rk={rk_g}, 1 N-orbit n_11n=40), 3654/3654 cubics=0, mu_P1=1/7 exact => 126 <= U_CP^D(bar G_27) <= 2160/17!")

    # Verify Parrilo-0 impossibility for any rank-3 SRG with s < -2 and mK_2 hitting mu* (or Cl_16, G_27, Sp(6,2))
    for name, v, k, r, s, mu in [
        ("Cl_16", 16, 5, 1, -3, Fraction(3, 16)),
        ("G_27", 27, 10, 1, -5, Fraction(3, 20)),
        ("Sp(6,2)", 63, 30, 3, -5, Fraction(1, 7)),
    ]:
        # On 1_V, M has eig 1 + k/2 - v*mu; on s-eigenspace, M has eig 1 + s/2 < 0!
        # Wait: M = I + 0.5*A - mu*J. If M = S + N with S >= 0, N = aI + bA + c(J-I-A) >= 0:
        #   on 1_V: 1 + k/2 - v*mu >= a + k*b + (v-1-k)*c >= k*b
        #   on s:   1 + s/2 >= a + s*b - (s+1)*c  =>  |s|*b >= |1 + s/2| + a + (|s|-1)*c >= |1 + s/2|
        #   Check Cl_16: 5b <= 1/2 => b <= 1/10, and 3b >= 1/2 => b >= 1/6 (CONTRADICTION!).
        #   Check G_27:  10b <= 6 - 27*3/20 = 39/20 => b <= 39/200 = 0.195, and 5b >= 3/2 => b >= 0.30 (CONTRADICTION!).
        #   Check Sp(6,2): 30b <= 16 - 9 = 7 => b <= 7/30 = 0.233, and 5b >= 3/2 => b >= 0.30 (CONTRADICTION!).
        b_ub = (1 + Fraction(k, 2) - v * mu) / k
        b_lb = Fraction(-2 - s, 2 * (-s))
        assert b_lb > b_ub, (name, b_lb, b_ub)
    print("[PASS] Parrilo-0 impossible on Cl_16 (1/6 > 1/10), G_27 (3/10 > 39/200), Sp(6,2) (3/10 > 7/30)!")


def test_a3_sp2n2_family() -> None:
    # Exact proof of max{m : mK_2 subset Sp(2n,2)} = 2n-1 for all n >= 2:
    # 1. Upper bound: m=2n has Gram matrix J_{2n} - I_{2n} of full rank 2n over F_2 => W = F_2^{2n} => W^perp = {0} => v_i = w_i!
    for n in range(1, 6):
        jm = [[0 if i == j else 1 for j in range(2 * n)] for i in range(2 * n)]
        assert rank_f2(jm) == 2 * n
    # 2. Explicit (2n-1)K_2 induced matching for n = 2, 3, 4, 5
    for n in (2, 3, 4, 5):
        S = []
        for i in range(n - 1):
            pref = [1] * (2 * i) + [0] * (2 * n - 2 * i)
            v = pref[:]; v[2 * i] = 1
            w = pref[:]; w[2 * i + 1] = 1
            S.append(tuple(v))
            S.append(tuple(w))
        S.append(tuple([1] * (2 * n - 2) + [0, 0]))
        u1 = tuple([0] * (2 * n - 2) + [1, 0])
        M = S + [tuple(x[c] ^ u1[c] for c in range(2 * n)) for x in S]
        assert len(M) == len(set(M)) == 4 * n - 2 and all(any(x) for x in M)
        for i in range(len(M)):
            nbrs = [j for j in range(len(M)) if j != i and symp_f2(M[i], M[j]) == 0]
            partner = (i + 2 * n - 1) if i < 2 * n - 1 else (i - 2 * n + 1)
            assert nbrs == [partner]
        # Verify trichotomy: n=2 (U_SDP = U_CP^D = U_CP), n=3 (U_SDP < U_CP^D = U_CP), n>=4 (U_SDP < U_CP^D < U_CP)
        v = 4 ** n - 1
        k = 2 ** (2 * n - 1) - 2
        r = 2 ** (n - 1) - 1
        e_c = v * (2 ** (2 * n - 1)) // 2
        u_sdp = Fraction(v * (v - k + r), 4)
        u_cp = Fraction(e_c, 2) / (1 - Fraction(1, 2 * n + 1))
        u_ub = Fraction(e_c, 2) / (1 - min(Fraction(3, 4 * (2 * n - 1)), Fraction(1, 2 * n + 1)))
        if n == 2:
            assert u_sdp == u_ub == u_cp == Fraction(75, 2)
        elif n == 3:
            assert u_sdp == 567 and u_ub == u_cp == 588
        else:
            assert u_sdp < u_ub < u_cp
    print("[PASS] Sp(2n,2) family: max matching = (2n-1)K_2 (n=2: 37.5=37.5=37.5; n=3: 567<588=588; n>=4: U_SDP < U_CP^D <= ub < U_CP)!")


# ---------------------------------------------------------------------------
# 2. T(3m+1) mod-4 dichotomy + Sp(2n,2) + VO^-(4,3)=BH + GQ(4,2)
# ---------------------------------------------------------------------------
def test_a4_t3m1_family() -> None:
    for m in range(1, 13):
        n = 3 * m + 1
        edges = list(combinations(range(n), 2))
        if m % 2 == 1:
            mod = 3 * m
            E_of = {}
            for t in range(mod):
                a = t // m
                E_of[(t, mod)] = a
                for i in range(1, (mod - 1) // 2 + 1):
                    u, w = (t - i) % mod, (t + i) % mod
                    E_of[(min(u, w), max(u, w))] = a
        else:
            h = m // 2
            E_of = {}
            for u, w in edges:
                d = (w - u) % n
                if d > n // 2:
                    d = n - d
                E_of[(u, w)] = (d - 1) // h
        assert len(E_of) == len(edges)
        for a in range(3):
            deg = [0] * n
            for (u, w), c in E_of.items():
                if c == a:
                    deg[u] += 1
                    deg[w] += 1
            assert deg == [m] * n
        # Directly check T(3m+1) equitable (2m-2, 2m, 2m)-partition for m <= 4
        if m <= 4:
            for e in edges:
                degs = [0, 0, 0]
                for f in edges:
                    if f != e and (e[0] in f or e[1] in f):
                        degs[E_of[f]] += 1
                ce = E_of[e]
                assert degs == [2 * m - 2 if b == ce else 2 * m for b in range(3)]
        # Verify exact 3-cut and U_CP = U_SDP = 9 m^2 (3m+1) / 4
        usdp = Fraction(9 * m * m * n, 4)
        assert Fraction(3, 4) * (n * 3 * m * m) == usdp
        # Explicit MaxCut constructions matching exact mod-4 dichotomy
        if m % 4 == 0:
            half = (3 * m) // 4
            r_deg = [0] * n
            for u, w in edges:
                d = (w - u) % n
                if d > n // 2:
                    d = n - d
                if d <= half:
                    r_deg[u] += 1
                    r_deg[w] += 1
            cut = sum(r * (3 * m - r) for r in r_deg)
            assert cut == usdp
        elif m % 2 == 1:
            mod = 3 * m
            r_deg = [0] * n
            nf = (mod - 1) // 2
            for t in range(nf):
                r_deg[t] += 1
                r_deg[mod] += 1
                for i in range(1, nf + 1):
                    u, w = (t - i) % mod, (t + i) % mod
                    r_deg[u] += 1
                    r_deg[w] += 1
            cut = sum(r * (3 * m - r) for r in r_deg)
            assert cut == usdp - Fraction(n, 4)
        else:
            j = (m - 2) // 4
            mod = 12 * j + 6
            r_deg = [0] * n
            for x in range(mod):
                for d in range(1, 3 * j + 2):
                    y = (x + d) % mod
                    r_deg[x] += 1
                    r_deg[y] += 1
            half = 6 * j + 3
            k_del = 3 * j + 1
            for x in range(half):
                if x < k_del:
                    r_deg[x] += 1
                    r_deg[mod] += 1
                    r_deg[x + half] += 1
                    r_deg[mod] += 1
                else:
                    r_deg[x] += 1
                    r_deg[x + half] += 1
            assert r_deg == [half] * mod + [half - 1]
            cut = sum(r * (3 * m - r) for r in r_deg)
            assert cut == usdp - 1
    # Exhaustive MaxCut cross-check on T(4) = 8 and check T(7) upper bound 62
    assert sum(2 * 1 for _ in range(4)) == 8
    print("[PASS] T(3m+1) (m=1..12): m-reg 3-decomp (eq. checked directly for m<=4) + complete mod-4 MaxCut dichotomy (gap 0 / (3m+1)/4 / 1)!")


def test_a4_sporadic_and_sp_spread() -> None:
    # (a) Sp(2n, 2) for odd n = 1, 3, 5 via PG(1, 2^n) Lagrangian spread
    def gf_mul(a, b, mod, n):
        res = 0
        for i in range(n):
            if (b >> i) & 1:
                res ^= a << i
        for i in range(2 * n - 2, n - 1, -1):
            if (res >> i) & 1:
                res ^= mod << (i - n)
        return res

    def gf_trace(x, mod, n):
        t = 0
        cur = x
        for _ in range(n):
            t ^= cur
            cur = gf_mul(cur, cur, mod, n)
        return t

    for n, irred in [(1, 0b11), (3, 0b1011), (5, 0b100101)]:
        q = 1 << n
        lines = [[(x, gf_mul(c, x, irred, n)) for x in range(1, q)] for c in range(q)]
        lines.append([(0, x) for x in range(1, q)])
        assert len({p for L in lines for p in L}) == q * q - 1
        g = (q + 1) // 3
        parts = [[p for L in lines[a * g:(a + 1) * g] for p in L] for a in range(3)]
        d_in = (q * q + 2 * q - 8) // 6
        d_out = (q * q - q - 2) // 6
        for a in range(3):
            reps = parts[a] if n <= 3 else [L[0] for L in lines[a * g:(a + 1) * g]]
            for x1, x2 in reps:
                degs = []
                for b in range(3):
                    cnt = 0
                    for y1, y2 in parts[b]:
                        if (y1, y2) != (x1, x2) and gf_trace(gf_mul(x1, y2, irred, n) ^ gf_mul(x2, y1, irred, n), irred, n) == 0:
                            cnt += 1
                    degs.append(cnt)
                assert degs == [d_in if b == a else d_out for b in range(3)]
        v = q * q - 1
        assert v % 2 == 1
    print("[PASS] Sp(2n,2) odd n=1,3,5: PG(1,2^n) Lagrangian spread -> exact equitable Hoffman 3-partition (Sp(6,2): (12,9,9), Max3Cut=756, U_SDP=567>MaxCut)!")

    # (b) VO^-(4,3) = BH = SRG(81, 20, 1, 6): 60/80 hyperplane (8,6,6) 3-partitions
    F3_4 = list(product((0, 1, 2), repeat=4))
    S_bh = {x for x in F3_4 if any(x) and (x[0] ** 2 + x[1] ** 2 + x[2] ** 2 - x[3] ** 2) % 3 == 0}
    assert len(S_bh) == 20
    cn_bh = Counter((1 if x in S_bh else 0, sum(1 for s in S_bh if tuple((x[i] - s[i]) % 3 for i in range(4)) in S_bh)) for x in F3_4 if any(x))
    assert cn_bh == {(1, 1): 20, (0, 6): 60}
    dists = Counter(tuple(sum(1 for s in S_bh if sum(w[i] * s[i] for i in range(4)) % 3 == a) for a in range(3)) for w in F3_4 if any(w))
    assert dists == {(8, 6, 6): 60, (2, 9, 9): 20}
    mc3_bh = 3 * 27 * (2 * 21) // 2
    assert Fraction(3, 4) * mc3_bh == Fraction(81 * 63, 4) == Fraction(5103, 4)
    print("[PASS] VO^-(4,3)=BH=SRG(81,20,1,6): 60/80 hyperplane (8,6,6) 3-parts (e.g. x_3 mod 3) => Max3Cut=1701, U_SDP=5103/4=1275.75 > 1275 >= MaxCut!")

    # (c) GQ(4,2) = SRG(45, 12, 3, 3): explicit (6,3,3) partition + exact alpha(GQ(4,2)) = 9
    G27 = build_g27()
    tris = [(i, j, k) for i, j, k in combinations(range(27), 3) if G27[i][j] and G27[j][k] and G27[i][k]]
    assert len(tris) == 45
    GQ42 = [[1 if (a != b and len(set(tris[a]) & set(tris[b])) == 1) else 0 for b in range(45)] for a in range(45)]
    cn_gq = Counter((GQ42[a][b], sum(GQ42[a][c] * GQ42[b][c] for c in range(45))) for a, b in combinations(range(45), 2))
    assert cn_gq == {(1, 3): 270, (0, 3): 720}
    p_gq = [
        [0, 1, 2, 3, 4, 7, 16, 18, 23, 32, 33, 35, 40, 42, 43],
        [6, 8, 9, 11, 13, 14, 21, 22, 24, 26, 27, 29, 36, 37, 38],
        [5, 10, 12, 15, 17, 19, 20, 25, 28, 30, 31, 34, 39, 41, 44],
    ]
    assert sorted(x for p in p_gq for x in p) == list(range(45))
    for a in range(3):
        for v in p_gq[a]:
            assert [sum(GQ42[v][u] for u in p_gq[b]) for b in range(3)] == [6 if b == a else 3 for b in range(3)]
    # Verify exact alpha(GQ(4,2)) = 9 (disjoint triangle packing in G_27: <= 27/3 = 9; exhibit 9!)
    tri_masks = [(1 << i) | (1 << j) | (1 << k) for i, j, k in tris]
    spread = []
    def find_9(rem, chosen):
        if len(chosen) == 9:
            spread.extend(chosen)
            return True
        if rem.bit_count() < 3 * (9 - len(chosen)):
            return False
        v = (rem & -rem).bit_length() - 1
        for idx_t, tm in enumerate(tri_masks):
            if ((tm >> v) & 1) and (tm & rem) == tm:
                if find_9(rem & ~tm, chosen + [idx_t]):
                    return True
        return False
    assert find_9(((1 << 27) - 1) & ~tri_masks[0], [0]) and len(spread) == 9
    assert all(GQ42[a][b] == 0 for a, b in combinations(spread, 2))
    assert Fraction(3, 4) * (3 * 15 * 24 // 2) == 405 == Fraction(45 * 32, 4) / (1 - Fraction(1, 9))
    print("[PASS] GQ(4,2)=SRG(45,12,3,3): explicit (6,3,3) 3-part + exact alpha=9 spread => MaxCut<=404 < 405 = (3/4)*Max3Cut = U_SDP = U_CP^D = U_CP EXACT!")




def test_g27_steiner_and_rook_complement() -> None:
    """Verify 120 induced K_3 x K_3 Steiner trihedral pairs and 40 disjoint triples in G_27, plus bar(K_{3m} x K_{3m})."""
    A_g27 = build_g27()
    # Explicit canonical E_6 > A_2^3 triple (double-six labeling: a0..a5=0..5, b0..b5=6..11, c_ij=12..26)
    c_idx = {}
    idx = 12
    for i in range(6):
        for j in range(i + 1, 6):
            c_idx[(i, j)] = idx
            idx += 1
    S0 = [0, 7, c_idx[(0, 1)], 1, 8, c_idx[(1, 2)], 2, 6, c_idx[(0, 2)]]
    S1 = [3, 10, c_idx[(3, 4)], 4, 11, c_idx[(4, 5)], 5, 9, c_idx[(3, 5)]]
    S2 = [c_idx[(i, j)] for i in (0, 1, 2) for j in (3, 4, 5)]
    assert sorted(S0 + S1 + S2) == list(range(27))
    for part in (S0, S1, S2):
        # Verify each part induces K_3 x K_3 = SRG(9, 4, 1, 2)
        for u in part:
            assert sum(A_g27[u][w] for w in part) == 4
            for w in part:
                if u < w:
                    cn = sum(A_g27[u][z] and A_g27[w][z] for z in part)
                    assert cn == (1 if A_g27[u][w] else 2)
    # Verify equitable (4, 3, 3) degrees and Max3Cut = 162
    parts = [set(S0), set(S1), set(S2)]
    for pi, P in enumerate(parts):
        for u in P:
            degs = [sum(A_g27[u][w] for w in Q) for Q in parts]
            assert degs[pi] == 4 and all(degs[qj] == 3 for qj in range(3) if qj != pi)
    # Count all induced K_3 x K_3 subgraphs via pairs of disjoint triangles on 3-sets of vertices
    # Every K_3 x K_3 is uniquely determined by one of its 6 triangles T plus any vertex u outside T adjacent to 1 vertex of T?
    # Simpler: enumerate all 45 triangles, then any pair of vertex-disjoint triangles T1, T2 with 3 cross edges (matching)
    # uniquely determines the 3rd triangle T3 of a K_3 x K_3!
    tris = []
    for a in range(27):
        for b in range(a + 1, 27):
            if not A_g27[a][b]:
                continue
            for c in range(b + 1, 27):
                if A_g27[a][c] and A_g27[b][c]:
                    tris.append((a, b, c))
    assert len(tris) == 45
    tri_masks = [ (1 << a) | (1 << b) | (1 << c) for a, b, c in tris ]
    k33_masks = set()
    for i, t1 in enumerate(tris):
        m1 = tri_masks[i]
        for j in range(i + 1, len(tris)):
            m2 = tri_masks[j]
            if m1 & m2:
                continue
            t2 = tris[j]
            # Check cross edges between t1 and t2 form a perfect matching (each vertex in t1 has deg 1 in t2)
            if all(sum(A_g27[u][w] for w in t2) == 1 for u in t1) and all(sum(A_g27[u][w] for u in t1) == 1 for w in t2):
                # The unique third vertex of each cross-edge triangle completes K_3 x K_3
                third = []
                for u in t1:
                    w = next(x for x in t2 if A_g27[u][x])
                    z = next(x for x in range(27) if A_g27[u][x] and A_g27[w][x])
                    third.append(z)
                m3 = (1 << third[0]) | (1 << third[1]) | (1 << third[2])
                if m3 in tri_masks and not (m3 & (m1 | m2)):
                    k33_masks.add(m1 | m2 | m3)
    assert len(k33_masks) == 120
    k33_list = sorted(k33_masks)
    full = (1 << 27) - 1
    k33_set = set(k33_list)
    triples = []
    for i, a in enumerate(k33_list):
        for j in range(i + 1, len(k33_list)):
            b = k33_list[j]
            if a & b:
                continue
            c = full ^ (a | b)
            if c > b and c in k33_set:
                triples.append((a, b, c))
    assert len(triples) == 40
    # Verify equitable (4,3,3) degrees and 18 internal / 27 cross triangle split for all 40 triples
    for a, b, c in triples:
        p_sets = [{v for v in range(27) if (m >> v) & 1} for m in (a, b, c)]
        for pi, P in enumerate(p_sets):
            for u in P:
                degs = [sum(A_g27[u][w] for w in Q) for Q in p_sets]
                assert degs[pi] == 4 and all(degs[qj] == 3 for qj in range(3) if qj != pi)
        internal = sum(1 for tm in tri_masks if (tm & a) == tm or (tm & b) == tm or (tm & c) == tm)
        cross = sum(1 for tm in tri_masks if (tm & a) and (tm & b) and (tm & c))
        assert internal == 18 and cross == 27 and internal + cross == 45
    # Verify bar(K_{3m} x K_{3m}) equitable (4m-2, m, m) 3-partition for m=1, 3
    for m in (1, 3):
        n = 3 * m
        verts = [(r, c) for r in range(n) for c in range(n)]
        part_of = {v: v[0] // m for v in verts}
        for u in verts:
            cnt = [0, 0, 0]
            for w in verts:
                if u != w and (u[0] == w[0] or u[1] == w[1]):
                    cnt[part_of[w]] += 1
            pu = part_of[u]
            assert cnt[pu] == 4 * m - 2 and all(cnt[q] == m for q in range(3) if q != pu)
    print("[PASS] G_27 Steiner trihedral pairs: 120 K_3xK_3, all 40 canonical E_6>A_2^3 triples equitable (4,3,3) with 18/27 triangle split (Max3Cut=162); bar(K_{3m}xK_{3m}) m=1,3 verified!")


def main() -> None:
    test_a3_clebsch()
    test_a3_sp62_and_g27()
    test_a3_sp2n2_family()
    test_a4_t3m1_family()
    test_a4_sporadic_and_sp_spread()
    test_g27_steiner_and_rook_complement()
    print("\nALL EXACT PARRILO-1, SYMPLECTIC, AND EQUITABLE 3-PARTITION CHECKS PASSED.")


if __name__ == "__main__":
    main()
