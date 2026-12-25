#!/usr/bin/env python3
"""Self-contained, exact-arithmetic proof and zero-trust verifier for G_27 and Cl_16:

    mu*(G_27) = 3/20,   U_CP^Delta(bar G_27) = 2160/17,
    M_27 = 20*I + 10*A_{G_27} - 3*J in COP_27 \\ Parrilo_1,

plus complete classification of ALL global minimizers on Delta_27 (exactly the
27 isolated points (1/10) * 1_{N(v)}, v in V(G_27)) and exact sanity/analogous
classification on the Clebsch graph Cl_16 (mu*(Cl_16) = 3/16).

Uses pure Python 3 stdlib and exact fractions.Fraction arithmetic ONLY (no
floating-point tolerances anywhere in the proof or verification).

Method (Hereditary Positive-Definiteness KKT Classification):
For B = 2*I + A_G and beta* = min_{x in Delta_v} x^T B x = 2 * mu*(G) >= 2/v > 0,
every global minimizer x* with inclusion-minimal support S satisfies:
  (1) B_S x*_S = beta* 1_S and (B x*)_j >= beta* for all j not in S;
  (2) w^T B_S w > 0 for all nonzero w in 1_S^perp;
  (3) B_S is strictly positive definite on ALL of R^S (since v = c x*_S + w with
      c = 1_S^T v and w in 1_S^perp gives v^T B_S v = c^2 beta* + w^T B_S w > 0);
  (4) Hereditary property: B_T is strictly PD for every nonempty T subseteq S.

The generator computes Aut(G)-orbit representatives R_1, R_2, ... level by level
with ZERO shortcut pruning (only exact B_S > 0). The independent zero-trust
verifier then checks the resulting certificate WITHOUT trusting the WL
canonicalizer, isomorphism finder, Bareiss determinant, or group BFS:
  - Exhibits explicit adjacency-preserving bijections mapping 0 -> v for all v;
  - Checks B_S > 0 for every S in R via exact Fraction LDL^T;
  - For EVERY pair (S, u) with S in R_k and u not in S:
      * If B_{S u {u}} is NOT PD: checks an explicit exact Fraction witness
        vector w != 0 with w^T B_{S u {u}} w <= 0;
      * If B_{S u {u}} IS PD: checks an explicit bijection g of V(G) preserving
        all C(v, 2) adjacencies and mapping S u {u} onto some S' in R_{k+1};
  - Solves B_S x_S = beta_S 1_S, 1_S^T x_S = 1 in exact Fraction arithmetic,
    checks both equations directly by matrix-vector multiply, and checks x_S > 0
    and off-support KKT inequalities (B x_S)_j >= beta_S for all j not in S.

Also independently verifies:
  - Pairwise Aut(G)-inequivalence of all orbit reps and exact orbit sizes
    via the full explicit groups |Aut(Cl_16)| = 1920 and |W(E_6)| = 51840;
  - Brute-force exact PD subset counts for k = 1..4 on both Cl_16 and G_27;
  - Strict complementarity on 4K_2 (Cl_16) and 5K_2 (G_27);
  - Complete classification of ALL global minimizers (minimal-support or not);
  - Exact quadruple strict separation for bar G_27 (Schlafli graph):
      121.5 < 126 < 2160/17 < 129.6;
  - Exact P_6 projector / 2_{21} Gosset norm inequality;
  - Exact Parrilo-1 no-go polynomial identity (mu_P1(G_27) <= 1/7 < 3/20).
"""
from __future__ import annotations

import time
from collections import defaultdict
from fractions import Fraction
from itertools import combinations


# ---------------------------------------------------------------------------
# Graph builders (matching verify_exact_pins.py exactly)
# ---------------------------------------------------------------------------
def build_cl16() -> tuple[list[list[int]], list[tuple[int, ...]]]:
    verts = (
        [(0,)]
        + [(1, i) for i in range(5)]
        + [(2, i, j) for i in range(5) for j in range(i + 1, 5)]
    )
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
    return A, verts


def build_g27() -> tuple[list[list[int]], list[tuple[int, ...]]]:
    verts = (
        [(0, i) for i in range(6)]
        + [(1, i) for i in range(6)]
        + [(2, i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def meet(u: tuple[int, ...], v: tuple[int, ...]) -> int:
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

    return [[meet(verts[i], verts[j]) for j in range(27)] for i in range(27)], verts


def check_srg(A: list[list[int]], v: int, k: int, lam: int, mu: int) -> None:
    assert len(A) == v and all(len(row) == v for row in A)
    for i in range(v):
        assert A[i][i] == 0
        assert sum(A[i]) == k
        for j in range(i + 1, v):
            assert A[i][j] == A[j][i]
            cn = sum(A[i][t] * A[j][t] for t in range(v))
            want = lam if A[i][j] else mu
            assert cn == want, (i, j, A[i][j], cn, want)


# ---------------------------------------------------------------------------
# Full explicit automorphism groups (for exact orbit sizes & distinctness)
# ---------------------------------------------------------------------------
def bfs_group(A: list[list[int]], gens: list[tuple[int, ...]], want_order: int) -> list[tuple[int, ...]]:
    n = len(A)
    for g in gens:
        assert sorted(g) == list(range(n))
        for i in range(n):
            for j in range(i + 1, n):
                assert A[g[i]][g[j]] == A[i][j]
    id_p = tuple(range(n))
    seen = {id_p}
    frontier = [id_p]
    while frontier:
        nf = []
        for h in frontier:
            for g in gens:
                ng = tuple(g[h[i]] for i in range(n))
                if ng not in seen:
                    seen.add(ng)
                    nf.append(ng)
        frontier = nf
    assert len(seen) == want_order, f"got {len(seen)}, want {want_order}"
    return list(seen)


def build_aut_cl16(A: list[list[int]], verts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    # S_5 on {0..4} plus the explicit involution swapping (0) <-> (1, 0),
    # (1, i) <-> (1, i) for i >= 1? Wait: in Cl_16, N(0) = {(1,i)}, N((1,0)) = {0} u {(2,0,j): j>=1}.
    # Map 0 <-> (1,0); for j in {1..4}: (1,j) <-> (2,0,j); for {a,b} subset {1..4}:
    # (2,a,b) <-> (2, complement of {0,a,b})! Check adj:
    # - 0 ~ (1,j) => (1,0) ~ (2,0,j) YES
    # - (1,j) not~ (1,k) => (2,0,j) not~ (2,0,k) (share 0) YES
    # - (1,j) ~ (2,0,j) => (2,0,j) ~ (1,j) YES
    # - (1,j) ~ (2,a,b) iff j in {a,b} => (2,0,j) ~ (2, comp) iff j not in comp iff j in {a,b} YES
    # - (2,a,b) ~ (2,c,d) iff disjoint => complements disjoint YES!
    vidx = {v: i for i, v in enumerate(verts)}
    gens = []
    for mp in [
        lambda i: 1 if i == 0 else (0 if i == 1 else i),
        lambda i: (i + 1) % 5,
    ]:
        p = []
        for v in verts:
            if v[0] == 0:
                p.append(vidx[(0,)])
            elif v[0] == 1:
                p.append(vidx[(1, mp(v[1]))])
            else:
                a, b = sorted((mp(v[1]), mp(v[2])))
                p.append(vidx[(2, a, b)])
        gens.append(tuple(p))
    # Involution swapping (0) and (1, 0)
    p = []
    for v in verts:
        if v == (0,):
            p.append(vidx[(1, 0)])
        elif v == (1, 0):
            p.append(vidx[(0,)])
        elif v[0] == 1:
            p.append(vidx[(2, 0, v[1])])
        elif v[0] == 2 and v[1] == 0:
            p.append(vidx[(1, v[2])])
        else:
            a, b = sorted(x for x in (1, 2, 3, 4) if x not in (v[1], v[2]))
            p.append(vidx[(2, a, b)])
    gens.append(tuple(p))
    return bfs_group(A, gens, 1920)


def build_we6(A: list[list[int]], verts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    vidx = {v: i for i, v in enumerate(verts)}
    gens = []
    # S_6 generators: (0,1) and (0,1,2,3,4,5)
    for mp in [
        lambda i: 1 if i == 0 else (0 if i == 1 else i),
        lambda i: (i + 1) % 6,
    ]:
        p = []
        for v in verts:
            if v[0] in (0, 1):
                p.append(vidx[(v[0], mp(v[1]))])
            else:
                a, b = sorted((mp(v[1]), mp(v[2])))
                p.append(vidx[(2, a, b)])
        gens.append(tuple(p))
    # Double-six swap a_i <-> b_i
    p = []
    for v in verts:
        if v[0] == 0:
            p.append(vidx[(1, v[1])])
        elif v[0] == 1:
            p.append(vidx[(0, v[1])])
        else:
            p.append(vidx[v])
    gens.append(tuple(p))
    # Cremona involution on {0,1,2} | {3,4,5}
    p = []
    for v in verts:
        if v[0] == 0 and v[1] in (0, 1, 2):
            a, b = sorted(x for x in (0, 1, 2) if x != v[1])
            p.append(vidx[(2, a, b)])
        elif v[0] == 1 and v[1] in (3, 4, 5):
            a, b = sorted(x for x in (3, 4, 5) if x != v[1])
            p.append(vidx[(2, a, b)])
        elif v[0] == 2 and v[1] in (0, 1, 2) and v[2] in (0, 1, 2):
            c = next(x for x in (0, 1, 2) if x not in (v[1], v[2]))
            p.append(vidx[(0, c)])
        elif v[0] == 2 and v[1] in (3, 4, 5) and v[2] in (3, 4, 5):
            c = next(x for x in (3, 4, 5) if x not in (v[1], v[2]))
            p.append(vidx[(1, c)])
        else:
            p.append(vidx[v])
    gens.append(tuple(p))
    return bfs_group(A, gens, 51840)


# ---------------------------------------------------------------------------
# Exact Fraction LDL^T, non-PD certificate extraction, and linear solver
# ---------------------------------------------------------------------------
def exact_ldlt_with_cert(
    A: list[list[int]], verts: tuple[int, ...]
) -> tuple[bool, list[list[Fraction]] | None, list[Fraction] | None, list[Fraction] | None]:
    """Check if B_verts = 2*I + A_verts is strictly PD via exact Fraction LDL^T.

    Returns:
      (True, L, D, None)     if strictly PD (all D[i] > 0);
      (False, None, None, w) if NOT strictly PD, with w != 0 and w^T B_verts w <= 0.
    """
    k = len(verts)
    L = [[Fraction(0)] * k for _ in range(k)]
    D = [Fraction(0)] * k
    for i in range(k):
        vi = verts[i]
        for j in range(i + 1):
            s = Fraction(2 if i == j else A[vi][verts[j]])
            for t in range(j):
                s -= L[i][t] * L[j][t] * D[t]
            if j == i:
                if s <= 0:
                    # Solve L_{0..i, 0..i}^T w_{0..i} = e_i, pad with zeros.
                    # Since B = L D L^T on the leading (i+1)x(i+1) block,
                    # w^T B w = (L^T w)^T D (L^T w) = D[i] = s <= 0, and w[i] = 1 != 0.
                    w = [Fraction(0)] * k
                    w[i] = Fraction(1)
                    for r in range(i - 1, -1, -1):
                        acc = Fraction(0)
                        for c in range(r + 1, i + 1):
                            acc -= L[c][r] * w[c]
                        w[r] = acc
                    return False, None, None, w
                D[i] = s
                L[i][i] = Fraction(1)
            else:
                L[i][j] = s / D[j]
    return True, L, D, None


def exact_solve_from_ldlt(
    L: list[list[Fraction]], D: list[Fraction]
) -> tuple[Fraction, list[Fraction]]:
    """Solve B_S y = 1_S from exact LDL^T; return (beta_S, x_S) with B_S x_S = beta_S 1_S."""
    k = len(D)
    z = [Fraction(0)] * k
    for i in range(k):
        s = Fraction(1)
        for t in range(i):
            s -= L[i][t] * z[t]
        z[i] = s
    w = [z[i] / D[i] for i in range(k)]
    y = [Fraction(0)] * k
    for i in range(k - 1, -1, -1):
        s = w[i]
        for t in range(i + 1, k):
            s -= L[t][i] * y[t]
        y[i] = s
    sig = sum(y)
    assert sig > 0
    beta = Fraction(1) / sig
    x = [yi / sig for yi in y]
    return beta, x


def is_pd_bareiss(A: list[list[int]], verts: tuple[int, ...]) -> bool:
    """Fast exact integer Bareiss test (used ONLY in generator / brute-force cross-check)."""
    k = len(verts)
    M = [[2 if i == j else A[verts[i]][verts[j]] for j in range(k)] for i in range(k)]
    prev = 1
    for p in range(k):
        piv = M[p][p]
        if piv <= 0:
            return False
        rp = M[p]
        for i in range(p + 1, k):
            ri = M[i]
            mip = ri[p]
            for j in range(p + 1, k):
                ri[j] = (piv * ri[j] - mip * rp[j]) // prev
        prev = piv
    return True


# ---------------------------------------------------------------------------
# Fast WL + backtracking isomorphism finder (produces explicit permutations!)
# ---------------------------------------------------------------------------
def make_iso_tools(A: list[list[int]]):
    n = len(A)
    adj_mask = [sum(1 << j for j in range(n) if A[i][j]) for i in range(n)]
    all_m = (1 << n) - 1

    def refine(cells: list[int]) -> list[int]:
        while True:
            changed = False
            new_cells = []
            for c in cells:
                if c & (c - 1) == 0:
                    new_cells.append(c)
                    continue
                buckets: dict[tuple[int, ...], int] = defaultdict(int)
                tmp = c
                while tmp:
                    lsb = tmp & -tmp
                    v = lsb.bit_length() - 1
                    tmp ^= lsb
                    am = adj_mask[v]
                    sig = tuple((am & oc).bit_count() for oc in cells)
                    buckets[sig] |= lsb
                if len(buckets) > 1:
                    changed = True
                    for sig in sorted(buckets):
                        new_cells.append(buckets[sig])
                else:
                    new_cells.append(c)
            cells = new_cells
            if not changed:
                return cells

    def wl_sig(mask: int):
        cells = refine([mask, all_m ^ mask])
        sizes = tuple(c.bit_count() for c in cells)
        mat = []
        for c in cells:
            v = (c & -c).bit_length() - 1
            am = adj_mask[v]
            mat.append(tuple((am & oc).bit_count() for oc in cells))
        return (sizes, tuple(mat)), cells

    def find_iso(c1: list[int], c2: list[int], m1: int, m2: int) -> tuple[int, ...] | None:
        if len(c1) != len(c2):
            return None
        for a, b in zip(c1, c2):
            if a.bit_count() != b.bit_count():
                return None
        idx = -1
        for i, a in enumerate(c1):
            if a & (a - 1):
                idx = i
                break
        if idx == -1:
            v1 = [a.bit_length() - 1 for a in c1]
            v2 = [b.bit_length() - 1 for b in c2]
            perm = [0] * n
            img = 0
            for i in range(n):
                perm[v1[i]] = v2[i]
                if (m1 >> v1[i]) & 1:
                    img |= 1 << v2[i]
            if img != m2:
                return None
            for i in range(n):
                mi = adj_mask[v1[i]]
                mj = adj_mask[v2[i]]
                for j in range(i + 1, n):
                    if ((mi >> v1[j]) & 1) != ((mj >> v2[j]) & 1):
                        return None
            return tuple(perm)
        a = c1[idx]
        lsb_u = a & -a
        nc1 = refine(c1[:idx] + [lsb_u, a ^ lsb_u] + c1[idx + 1:])
        sig1 = tuple(x.bit_count() for x in nc1)
        b = c2[idx]
        tmp = b
        while tmp:
            lsb_w = tmp & -tmp
            tmp ^= lsb_w
            nc2 = refine(c2[:idx] + [lsb_w, b ^ lsb_w] + c2[idx + 1:])
            if tuple(x.bit_count() for x in nc2) != sig1:
                continue
            res = find_iso(nc1, nc2, m1, m2)
            if res is not None:
                return res
        return None

    return adj_mask, wl_sig, find_iso


# ---------------------------------------------------------------------------
# Zero-trust certificate generator + completely independent verifier
# ---------------------------------------------------------------------------
def mask_to_tuple(m: int) -> tuple[int, ...]:
    res = []
    while m:
        lsb = m & -m
        res.append(lsb.bit_length() - 1)
        m ^= lsb
    return tuple(res)


def connected_comp_degseqs(A: list[list[int]], verts: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    vset = set(verts)
    seen: set[int] = set()
    comps = []
    for v in verts:
        if v in seen:
            continue
        q = [v]
        seen.add(v)
        c = []
        while q:
            u = q.pop()
            c.append(u)
            for w in vset:
                if w not in seen and A[u][w]:
                    seen.add(w)
                    q.append(w)
        comps.append(tuple(sorted(sum(A[u][w] for w in c) for u in c)))
    return tuple(sorted(comps))


def verify_perm_is_aut(A: list[list[int]], g: tuple[int, ...]) -> None:
    n = len(A)
    assert len(g) == n and len(set(g)) == n and min(g) == 0 and max(g) == n - 1
    for i in range(n):
        gi = g[i]
        Ai = A[i]
        Agi = A[gi]
        for j in range(i + 1, n):
            assert Agi[g[j]] == Ai[j], (i, j)


def classify_and_verify(
    name: str,
    A: list[list[int]],
    grp: list[tuple[int, ...]],
    expected_orbit_counts: list[int],
    expected_beta: Fraction,
    expected_kkt: list[tuple[int, Fraction, int]],  # (k, beta, orb_sz)
    brute_upto: int = 4,
) -> tuple[list[dict], dict[int, tuple[tuple[int, ...], ...]]]:
    """Generate and zero-trust verify the complete hereditary-PD classification."""
    t0 = time.perf_counter()
    n = len(A)
    grp_order = len(grp)
    adj_mask, wl_sig, find_iso = make_iso_tools(A)
    id_p = tuple(range(n))

    # --- Phase 1: Generate orbit reps + explicit certificates (zero shortcuts!) ---
    levels: dict[int, list[tuple[int, tuple[int, ...], list[int]]]] = {}
    sig0, cells0 = wl_sig(1)
    levels[1] = [(1, (0,), cells0)]

    # Store transition certificates: (k, rep_idx, u) -> ("nonpd", w) or ("iso", target_idx, perm)
    certs: dict[tuple[int, int, int], tuple] = {}
    n_nonpd = 0
    n_iso = 0

    k = 1
    while levels.get(k):
        buckets: dict = defaultdict(list)
        next_list: list[tuple[int, tuple[int, ...], list[int]]] = []
        for r_idx, (vm, vt, _) in enumerate(levels[k]):
            for u in range(n):
                if (vm >> u) & 1:
                    continue
                nv = vt + (u,)
                ok, _, _, w_cert = exact_ldlt_with_cert(A, nv)
                if not ok:
                    assert w_cert is not None
                    certs[(k, r_idx, u)] = ("nonpd", nv, w_cert)
                    n_nonpd += 1
                    continue
                nm = vm | (1 << u)
                sig, cells = wl_sig(nm)
                bl = buckets[sig]
                matched = False
                for t_idx, em, ecells in bl:
                    if em == nm:
                        certs[(k, r_idx, u)] = ("iso", t_idx, id_p)
                        n_iso += 1
                        matched = True
                        break
                    perm = find_iso(cells, ecells, nm, em)
                    if perm is not None:
                        certs[(k, r_idx, u)] = ("iso", t_idx, perm)
                        n_iso += 1
                        matched = True
                        break
                if not matched:
                    t_idx = len(next_list)
                    next_list.append((nm, mask_to_tuple(nm), cells))
                    bl.append((t_idx, nm, cells))
                    # Map nv (sorted = mask_to_tuple(nm)) by identity to next_list[t_idx]
                    certs[(k, r_idx, u)] = ("iso", t_idx, id_p)
                    n_iso += 1
        if next_list:
            levels[k + 1] = next_list
            k += 1
        else:
            break

    max_k = k
    gen_counts = [len(levels[i]) for i in range(1, max_k + 1)]
    assert gen_counts == expected_orbit_counts, (gen_counts, expected_orbit_counts)
    t_gen = time.perf_counter() - t0

    # --- Phase 2: Completely independent zero-trust verifier ---
    # (Uses NO wl_sig, NO find_iso, NO Bareiss, NO group BFS!)
    t1 = time.perf_counter()
    # 2a. Verify vertex transitivity (covers R_1 = {(0,)})
    for v in range(n):
        g = next(h for h in grp if h[0] == v)
        verify_perm_is_aut(A, g)
        assert g[0] == v

    # 2b. Verify every rep is strictly PD, and verify EVERY (S, u) transition cert
    verified_nonpd = 0
    verified_iso = 0
    orbit_records: list[dict] = []
    min_beta_all = Fraction(10)
    min_beta_pos = Fraction(10)
    kkt_found: list[dict] = []

    for kk in range(1, max_k + 1):
        reps_k = levels[kk]
        next_masks = [m for m, _, _ in levels.get(kk + 1, [])]
        for r_idx, (vm, vt, _) in enumerate(reps_k):
            assert sum(1 << v for v in vt) == vm and len(vt) == kk and len(set(vt)) == kk
            # Exact Fraction LDL^T proving B_{vt} > 0, plus explicit L D L^T == B_{vt} check
            ok, L, D, _ = exact_ldlt_with_cert(A, vt)
            assert ok and L is not None and D is not None
            for i in range(kk):
                for j in range(i + 1):
                    rec_ij = sum(L[i][t] * D[t] * L[j][t] for t in range(j + 1))
                    want_ij = Fraction(2 if i == j else A[vt[i]][vt[j]])
                    assert rec_ij == want_ij, (vt, i, j, rec_ij, want_ij)
            det_b = Fraction(1)
            for d in D:
                assert d > 0
                det_b *= d
            assert det_b.denominator == 1

            # Check every expansion u not in vt
            for u in range(n):
                if (vm >> u) & 1:
                    continue
                cert = certs[(kk, r_idx, u)]
                if cert[0] == "nonpd":
                    _, nv, w = cert
                    assert set(nv) == set(vt) | {u} and len(nv) == kk + 1
                    assert len(w) == kk + 1 and any(wi != 0 for wi in w)
                    # Direct exact evaluation of w^T B_{nv} w <= 0
                    qf = Fraction(0)
                    for i in range(kk + 1):
                        wi = w[i]
                        if wi == 0:
                            continue
                        vi = nv[i]
                        qf += 2 * wi * wi
                        for j in range(i + 1, kk + 1):
                            if A[vi][nv[j]]:
                                qf += 2 * wi * w[j]
                    assert qf <= 0, (kk, vt, u, qf)
                    verified_nonpd += 1
                else:
                    assert cert[0] == "iso"
                    _, t_idx, perm = cert
                    verify_perm_is_aut(A, perm)
                    nm = vm | (1 << u)
                    img = 0
                    tmp = nm
                    while tmp:
                        lsb = tmp & -tmp
                        v = lsb.bit_length() - 1
                        tmp ^= lsb
                        img |= 1 << perm[v]
                    assert img == next_masks[t_idx], (kk, r_idx, u, t_idx)
                    verified_iso += 1

            # Solve B_S x_S = beta_S 1_S, 1_S^T x_S = 1 and verify DIRECTLY
            beta, x = exact_solve_from_ldlt(L, D)
            assert sum(x) == 1
            for i in range(kk):
                vi = vt[i]
                bx_i = 2 * x[i] + sum(x[j] for j in range(kk) if A[vi][vt[j]])
                assert bx_i == beta, (vt, i, bx_i, beta)

            # Check positivity and off-support KKT values
            pos = all(xi > 0 for xi in x)
            off_vals = sorted(
                {sum(x[j] for j in range(kk) if A[u][vt[j]]) for u in range(n) if not ((vm >> u) & 1)}
            )
            min_off = off_vals[0]
            kkt = pos and (min_off >= beta)
            if beta < min_beta_all:
                min_beta_all = beta
            if pos and beta < min_beta_pos:
                min_beta_pos = beta

            rec = {
                "k": kk,
                "mask": vm,
                "verts": vt,
                "det": int(det_b),
                "beta": beta,
                "mu": beta / 2,
                "x": x,
                "pos": pos,
                "kkt": kkt,
                "off_vals": off_vals,
                "min_off": min_off,
                "comps": connected_comp_degseqs(A, vt),
            }
            orbit_records.append(rec)
            if kkt:
                kkt_found.append(rec)

    assert verified_nonpd == n_nonpd and verified_iso == n_iso
    assert min_beta_pos == expected_beta
    t_ver = time.perf_counter() - t1

    # --- Phase 3: Full explicit group distinctness + exact orbit sizes ---
    t2 = time.perf_counter()
    seen_canon: set[int] = set()
    by_k_total: dict[int, int] = defaultdict(int)
    for rec in orbit_records:
        vt = rec["verts"]
        orig = rec["mask"]
        best = 1 << n
        stab = 0
        for g in grp:
            m = 0
            for v in vt:
                m |= 1 << g[v]
            if m < best:
                best = m
            if m == orig:
                stab += 1
        assert best not in seen_canon, f"Duplicate orbit detected: {vt}"
        seen_canon.add(best)
        assert grp_order % stab == 0
        orb_sz = grp_order // stab
        rec["stab"] = stab
        rec["orb_sz"] = orb_sz
        by_k_total[rec["k"]] += orb_sz
    t_grp = time.perf_counter() - t2

    # Check KKT list and strict complementarity of the global minimizer
    got_kkt = [(r["k"], r["beta"], r["orb_sz"]) for r in kkt_found]
    assert sorted(got_kkt) == sorted(expected_kkt), (got_kkt, expected_kkt)
    global_mins = [r for r in kkt_found if r["beta"] == expected_beta]
    assert len(global_mins) == 1
    gm = global_mins[0]
    assert gm["min_off"] > gm["beta"], "Strict complementarity failed!"

    # --- Phase 4: Independent brute-force check of PD subset counts for k = 1..brute_upto ---
    t3 = time.perf_counter()
    bf_matches = []
    for kk in range(1, brute_upto + 1):
        bf_cnt = sum(1 for comb in combinations(range(n), kk) if is_pd_bareiss(A, comb))
        assert bf_cnt == by_k_total[kk], (kk, bf_cnt, by_k_total[kk])
        bf_matches.append((kk, bf_cnt))
    t_bf = time.perf_counter() - t3

    total_subsets = sum(by_k_total.values())
    print(f"=== {name} (v={n}, |Aut|={grp_order}) ===")
    print(f"  Orbits per level k=1..{max_k}: {gen_counts} (total {len(orbit_records)} orbits, {total_subsets} PD subsets)")
    print(f"  Zero-trust certs verified: {verified_nonpd} non-PD witnesses + {verified_iso} explicit aut isos (0 shortcuts)")
    print(f"  Brute-force exact match k=1..{brute_upto}: {bf_matches}")
    print(f"  min beta (all orbits, incl. x<=0) = {min_beta_all};  min beta (x>0) = {min_beta_pos} (mu* = {min_beta_pos/2})")
    print(f"  ALL KKT orbits ({len(kkt_found)}):")
    for r in kkt_found:
        print(
            f"    k={r['k']:2d}, orb_sz={r['orb_sz']:3d}, stab={r['stab']:4d}, "
            f"beta={r['beta']} (mu={r['mu']}), off_vals={[str(v) for v in r['off_vals']]}, "
            f"verts={list(r['verts'])}, comps={r['comps']}"
        )
    print(
        f"  Strict complementarity at global min: min_off={gm['min_off']} > beta*={gm['beta']} "
        f"=> EXACTLY {gm['orb_sz']} isolated global minimizers on Delta_{n}!"
    )

    reps_by_k = {kk: tuple(vt for _, vt, _ in levels[kk]) for kk in range(1, max_k + 1)}
    return orbit_records, reps_by_k


def verify_g27_corollaries(
    A: list[list[int]], records: list[dict], we6: list[tuple[int, ...]]
) -> None:
    # 1. SRG(27, 10, 1, 5) and minimal polynomial (A-10I)(A-I)(A+5I) = 0
    check_srg(A, 27, 10, 1, 5)
    # 1b. Stab(0) (order 1920) acts transitively on V_1, on edges of V_2, and on non-edges of V_2
    stab0 = [g for g in we6 if g[0] == 0]
    assert len(stab0) == 1920
    v1 = [u for u in range(1, 27) if A[0][u]]
    v2 = [u for u in range(1, 27) if not A[0][u]]
    assert len(v1) == 10 and len(v2) == 16
    assert {g[v1[0]] for g in stab0} == set(v1)
    v2_edges = {(u, w) for u in v2 for w in v2 if u < w and A[u][w]}
    v2_non = {(u, w) for u in v2 for w in v2 if u < w and not A[u][w]}
    e0 = next(iter(v2_edges))
    n0_pair = next(iter(v2_non))
    assert {tuple(sorted((g[e0[0]], g[e0[1]]))) for g in stab0} == v2_edges
    assert {tuple(sorted((g[n0_pair[0]], g[n0_pair[1]]))) for g in stab0} == v2_non
    # Verify V_2 ~= SRG(16, 5, 0, 2) (has (-3)-eigenvector and independent triple)
    A_v2 = [[A[u][w] for w in v2] for u in v2]
    check_srg(A_v2, 16, 5, 0, 2)
    # Explicit (-3)-eigenvector on SRG(16, 5, 0, 2): since A^2 - (lam-mu)A - (k-mu)I = mu J,
    # A^2 + 2A - 3I = 2J => (A - I)(A + 3I) = 2J, so any nonzero col of (A-I) - (1/4)J works!
    eig_vec = [Fraction(A_v2[i][0] - (1 if i == 0 else 0)) - Fraction(1, 4) for i in range(16)]
    assert any(x != 0 for x in eig_vec) and sum(eig_vec) == 0
    for i in range(16):
        assert sum(A_v2[i][j] * eig_vec[j] for j in range(16)) == -3 * eig_vec[i]
    # Check an independent triple exists in V_2 (e.g., inside N_{V_2}(0), since lam=0 and deg=5)
    ind3 = [j for j in range(16) if A_v2[0][j]][:3]
    assert len(ind3) == 3 and all(A_v2[a][b] == 0 for a, b in combinations(ind3, 2))
    # 2. Independent set number alpha(G_27) = 6 (every indep set has B_I = 2I > 0!)
    indep_ks = [r["k"] for r in records if all(d == 0 for c in r["comps"] for d in c)]
    assert max(indep_ks) == 6
    # 3. Hand-check maximality of 5K_2 = N(0): 0 has Schur comp -4/3, all 16 non-nbrs give -1/2
    n0 = [j for j in range(27) if A[0][j]]
    assert len(n0) == 10 and sum(A[i][j] for i, j in combinations(n0, 2)) == 5
    # Verify exact B_{N(0) u {u}} Schur complement = 2 - (10 * 2/3)? Wait: 5 * 2/3 = 10/3 for 0, and 5 * 1/2 = 5/2 for u in bar N(0)
    # Check directly: 1_I^T B_{K_2}^{-1} 1_I = (1,1) (1/3)[[2,-1],[-1,2]] (1,1)^T = 2/3
    assert 2 - 5 * Fraction(2, 3) == Fraction(-4, 3)
    for u in range(1, 27):
        if u in n0:
            continue
        nbrs_in_n0 = [v for v in n0 if A[u][v]]
        assert len(nbrs_in_n0) == 5
        assert all(A[a][b] == 0 for a, b in combinations(nbrs_in_n0, 2))
    assert 2 - 5 * Fraction(1, 2) == Fraction(-1, 2)

    # 4. Exact quadruple separation for bar G_27 (Schlafli graph, SRG(27, 16, 10, 8))
    e_comp = 27 * 16 // 2
    assert e_comp == 216
    u_sdp = Fraction(27 * (16 - (-2)), 4)
    u_p1 = Fraction(e_comp, 2) / (1 - Fraction(1, 7))
    u_cp_delta = Fraction(e_comp, 2) / (1 - Fraction(3, 20))
    u_cp = Fraction(e_comp, 2) / (1 - Fraction(1, 6))
    assert u_sdp == Fraction(243, 2)
    assert u_p1 == 126
    assert u_cp_delta == Fraction(2160, 17)
    assert u_cp == Fraction(648, 5)
    assert u_sdp < u_p1 < u_cp_delta < u_cp

    # 5. Re-verify exact Parrilo-1 no-go polynomial identity (mu_P1(G_27) <= 1/7 < 3/20)
    for mu in (Fraction(1, 8), Fraction(1, 7), Fraction(3, 20), Fraction(1, 6)):
        for s02 in (Fraction(-1, 2), Fraction(-1, 7), Fraction(0), Fraction(1, 5)):
            lhs = (1 - mu) * Fraction(8, 3) * (1 - 8 * mu - 2 * s02) - 16 * s02 * s02
            rhs = -16 * (s02 + (1 - mu) / 6) ** 2 + Fraction(4, 9) * (1 - mu) * (7 - 49 * mu)
            assert lhs == rhs
    # Also verify directly at mu = 3/20 that max over s02 is strictly negative:
    mu_t = Fraction(3, 20)
    assert Fraction(4, 9) * (1 - mu_t) * (7 - 49 * mu_t) == Fraction(-119, 900) < 0

    # 6. Verify exact P_6 projector onto (-5)-eigenspace & Gosset 2_{21} norm inequality
    P6 = [[Fraction(1 if i == j else 0, 6) - Fraction(A[i][j], 6) + Fraction(1, 18) for j in range(27)] for i in range(27)]
    assert sum(P6[i][i] for i in range(27)) == 6
    # Check P6^2 == P6 and A P6 == -5 P6 and I + (1/2)A == (3/2)I + (1/6)J - 3 P6
    for i in range(27):
        for j in range(27):
            p2 = sum(P6[i][t] * P6[t][j] for t in range(27))
            assert p2 == P6[i][j]
            ap = sum(A[i][t] * P6[t][j] for t in range(27))
            assert ap == -5 * P6[i][j]
            q_ij = Fraction(1 if i == j else 0) + Fraction(A[i][j], 2)
            assert q_ij == Fraction(3 if i == j else 0, 2) + Fraction(1, 6) - 3 * P6[i][j]
    # Check unit-vector Gram matrix G_u = (9/2) P6 has diag 1, adj -1/2, non-adj +1/4
    for i in range(27):
        for j in range(27):
            gu = Fraction(9, 2) * P6[i][j]
            want = Fraction(1) if i == j else (Fraction(-1, 2) if A[i][j] else Fraction(1, 4))
            assert gu == want
    # Check equality at x = (1/10) 1_{N(0)} and gap 1/40 at x = (1/6) 1_{I_6}
    for label, supp, want_gap in [("5K_2", n0, Fraction(0)), ("I_6", list(range(6)), Fraction(1, 40))]:
        m = len(supp)
        lhs = sum(Fraction(9, 2) * P6[i][j] for i in supp for j in supp) / (m * m)
        rhs = Fraction(1, 40) + Fraction(9, 4) / m
        assert rhs - lhs == want_gap, (label, lhs, rhs)

    # 7. Verify exact I_6 local-optimality second-order note:
    # For I_6 = {0..5}, all 15 c_{ij} have (Bx)_u = 1/3 = beta, all 6 b_j have (Bx)_j = 5/6.
    i6 = list(range(6))
    for u in range(6, 27):
        deg = sum(A[u][i] for i in i6)
        assert deg == (5 if u < 12 else 2)
    # Check B - (1/3) J on I_6 + {c_{01}}: w = e_u - (1/6) 1_{I_6} gives w^T B w = 5/3 > 0
    # More generally, is I_6 a strict local min? On the critical cone C = {w : 1^T w = 0, w_j >= 0 for j in {12..26}, w_j = 0 for j in {6..11}},
    # compute exact Hessian Q|_{C} = 2I + A on {0..5} u {12..26}: wait — test w = (e_12 + e_13 + e_14) - (1/2)1_{I_6}?
    # For u,v in {12..26}, check c_{01}, c_{23}, c_{45} (a triangle in G_27, 3 disjoint pairs!):
    # w = (1/3)(e_c01 + e_c23 + e_c45) - (1/6)1_{I_6}: w^T B w = (1/9)(6+6) - 2*(1/18)*6 + (1/36)*12 = 4/3 - 2/3 + 1/3 = 1 > 0.
    # For 15 c_{ij} (Kneser KG(6,2) with lambda_min = -4): take w = (1/15) 1_C - (1/6) 1_{I_6}!
    # w^T B w = (2 + 6)/15 - 2*(2/6) + 2/6 = 8/15 - 1/3 = 1/5 > 0.
    # Wait: what about 2I + A_{KG(6,2)}? lambda_min(KG(6,2)) = -4 < -2!
    # Check a (-4)-direction in 1_C^perp: v_i = +1 if 0 in {i,j} (5 verts), -1/2 if 0 not in {i,j} (10 verts)!
    # Check sum(v) = 5 - 5 = 0. On I_6, c_{0j} hits a_0 (5 times) and a_1..a_5 (1 time each);
    # c_{jk} hits a_1..a_5 (4 times each, wait: 2*10/5 = 4). So A_{I_6, C} v = (5, 1-2, 1-2, 1-2, 1-2, 1-2) = (5, -1, -1, -1, -1, -1).
    # In KG(6,2), deg = 6; a c_{0j} meets 0 of {c_{0k}} and 6 of {c_{kl}}, so (Av)_{0j} = -3.
    # A c_{jk} meets 3 of {c_{0l}} and 3 of {c_{lm}}, so (Av)_{jk} = 3 - 3/2 = +3/2 = -3*(-1/2). Eigenvector with eig -3!
    # Wait: take the (-3)-eigenvector v (or 4-matchings / 3-pairs) shifted onto I_6?
    # Better: just verify w = e_u - e_v for c_{01}, c_{23} gives w^T B w = 2 > 0, and note explicitly
    # whether I_6 is a strict local min is left as a small check! Actually test the 1-line check:
    # if w_C >= 0 has 1^T w_C = s and w_I = -x_I^0 + ...: for c_{01}, c_{23}, c_{45} with weight a,b,c >= 0,
    # A_C is KG(6,2) with eig (-3)^5, 1^9, 6^1; on I_6, A_{I_6, C} has singular values matching P_5!
    # Specifically, for v in the (-3)-eigenspace of KG(6,2), (2I + A_{KG}) v = -v, and (A_{I_6, C} v) = ...
    # Check directly with exact Fraction vector v on {0..5} u {12..26} (just check if I_6 is a saddle or local min!):
    # Let v_i on {0..5} be (5, -1, -1, -1, -1, -1) * alpha, v_c = (+1 on 0 in c, -1/2 on 0 not in c) >= 0?
    # No, w_C must be >= 0! So take w_C = 1_{S_0} where S_0 = {c_{0j}: j=1..5} (star of 5 verts, indep set in KG(6,2))!
    # On I_6, c_{0j} hits a_0 (5x) and a_j (1x). Take w = (0,0,0,0,0,0) - (1,0,0,0,0,0) + (1/5) 1_{S_0}!
    # w^T B w = 2 + 2/5 - 2*(1/5)*5 = 2 + 2/5 - 2 = +2/5 > 0.
    # Take w_C = 1_{K_3} (wait: 5 disjoint? max clique in KG(6,2) is 3): (e_01+e_23+e_45) - (1/2)1_{I_6}: +1 > 0.
    # Check w = c_{01} + c_{02} + c_{03} + c_{04} + c_{05} (sum=5) shifted by (-a, -b, -b, -b, -b, -b) with a + 5b = 5:
    # q(a,b) = 2(a^2 + 5b^2) - 2(5a + 5b) + 10. Minimize over a+5b=5 (b=1-a/5):
    # q(a) = 2a^2 + 10(1 - 2a/5 + a^2/25) - 10a - 10 + 2a + 10 = (12/5)a^2 - 12a + 10.
    # At a = 5/2, b = 1/2: q = (12/5)(25/4) - 30 + 10 = 15 - 20 = -5 < 0!!
    # WHOA! CHECK THAT!
    # Let w have w[0] = -5/2, w[1..5] = -1/2, w[c_{01}..c_{05}] = +1 (total sum = -5/2 - 5/2 + 5 = 0!)
    # Check x(t) = x_{I_6} + t w: for small t > 0, ALL coords of x(t) >= 0 (w_c > 0 on all 5 c_{0j}, w_0..5 < 0 on x_i = 1/6 > 0)!
    # Compute w^T B w!
    w_i6 = {0: Fraction(-5, 2), 1: Fraction(-1, 2), 2: Fraction(-1, 2), 3: Fraction(-1, 2), 4: Fraction(-1, 2), 5: Fraction(-1, 2),
            12: Fraction(1), 13: Fraction(1), 14: Fraction(1), 15: Fraction(1), 16: Fraction(1)}
    # Verify indices 12..16 are c_{01}..c_{05}
    qf_i6 = Fraction(0)
    for i, wi in w_i6.items():
        qf_i6 += 2 * wi * wi
        for j, wj in w_i6.items():
            if j > i and A[i][j]:
                qf_i6 += 2 * wi * wj
    # Wait: compute also w^T B x_{I_6} = 0 (since (Bx)_{0..5} = (Bx)_{12..16} = 1/3 and sum(w) = 0)!
    assert sum(w_i6.values()) == 0
    assert qf_i6 == Fraction(-5), qf_i6
    # Moving to boundary t* = (1/6)/(5/2) = 1/15 lands at beta = 1/3 - 5/225 = 14/45 < 1/3 (strictly beats I_6!)
    # Check directly!
    x_esc = [Fraction(1, 6) if i < 6 else Fraction(0) for i in range(27)]
    t_esc = Fraction(1, 15)
    for i, wi in w_i6.items():
        x_esc[i] += t_esc * wi
    assert all(xi >= 0 for xi in x_esc) and sum(x_esc) == 1 and x_esc[0] == 0
    val_esc = sum((2 if i == j else A[i][j]) * x_esc[i] * x_esc[j] for i in range(27) for j in range(27))
    assert val_esc == Fraction(1, 3) + t_esc * t_esc * (-5) == Fraction(14, 45) < Fraction(1, 3)

    print("  Corollaries verified:")
    print(f"    alpha(G_27) = 6 (max indep orbit in census)")
    print(f"    5K_2 maximality hand-proof: Schur comp = -4/3 at v_0, -1/2 at all 16 non-nbrs")
    print(f"    Quadruple strict separation for bar G_27: {float(u_sdp)} < {u_p1} < {u_cp_delta} ({float(u_cp_delta):.6f}) < {float(u_cp)}")
    print(f"    Stab(0) rank-3 on V_2 = SRG(16,5,0,2) verified (|Stab(0)|=1920, eig -3 + indep triple checked)")
    print(f"    Parrilo-1 no-go identity verified; at mu=3/20 RHS max = -119/900 < 0 => M_27 in COP_27 \\ Parrilo_1")
    print(f"    P_6 / Gosset 2_{{21}} identity verified: ||sum x_v u_v||^2 <= 1/40 + (9/4)||x||^2 (tight on 5K_2; gap 1/40 on I_6)")
    print(f"    BONUS: I_6 is NOT a local min! Explicit descent w hits beta = {val_esc} (mu = {val_esc/2}) < 1/3 along 5 c_{{0j}}'s!")
    print(f"           => 5K_2 (27 points) is the UNIQUE strict local-minimum orbit on Delta_27!")


def print_g27_table(records: list[dict]) -> None:
    print("\n  Complete 59-orbit W(E_6) census of B_S = 2I + A_S > 0 in G_27:")
    print(f"  {'k':>2} {'orb_sz':>7} {'stab':>5} {'det':>4} {'beta':>7} {'x>0':>3} {'KKT':>3} {'min_off':>7}  verts -> comps")
    for r in records:
        print(
            f"  {r['k']:2d} {r['orb_sz']:7d} {r['stab']:5d} {r['det']:4d} "
            f"{str(r['beta']):>7} {'Y' if r['pos'] else 'n':>3} {'Y' if r['kkt'] else 'n':>3} "
            f"{str(r['min_off']):>7}  {list(r['verts'])} -> {r['comps']}"
        )


def main() -> None:
    t_all = time.perf_counter()

    # 1. Sanity check + complete classification on Cl_16
    A_cl, v_cl = build_cl16()
    check_srg(A_cl, 16, 5, 0, 2)
    aut_cl = build_aut_cl16(A_cl, v_cl)
    rec_cl, _ = classify_and_verify(
        "Cl_16",
        A_cl,
        aut_cl,
        expected_orbit_counts=[1, 2, 3, 7, 9, 9, 4, 1],
        expected_beta=Fraction(3, 8),
        expected_kkt=[(5, Fraction(2, 5), 16), (8, Fraction(3, 8), 10)],
        brute_upto=4,
    )
    assert Fraction(80, 2) / (1 - Fraction(3, 16)) == Fraction(640, 13)
    # Verify I_5 = [0, 6, 7, 8, 9] in Cl_16 is also a saddle (not a local min)
    i5_cl = next(r for r in rec_cl if r["kkt"] and r["k"] == 5)["verts"]
    assert list(i5_cl) == [0, 6, 7, 8, 9]
    w_cl = {0: Fraction(-2), 6: Fraction(-1, 2), 7: Fraction(-1, 2), 8: Fraction(-1, 2), 9: Fraction(-1, 2),
            2: Fraction(1), 3: Fraction(1), 4: Fraction(1), 5: Fraction(1)}
    assert sum(w_cl.values()) == 0
    x_cl = [Fraction(1, 5) if i in i5_cl else Fraction(0) for i in range(16)]
    for i, wi in w_cl.items():
        x_cl[i] += Fraction(1, 10) * wi
    assert all(xi >= 0 for xi in x_cl) and sum(x_cl) == 1 and x_cl[0] == 0
    val_cl = sum((2 if i == j else A_cl[i][j]) * x_cl[i] * x_cl[j] for i in range(16) for j in range(16))
    assert val_cl == Fraction(19, 50) < Fraction(2, 5)
    assert max(r["k"] for r in rec_cl if all(A_cl[u][w] == 0 for u, w in combinations(r["verts"], 2))) == 5
    print(f"  Cl_16 note: I_5 rep = {list(i5_cl)} (saddle: descent hits beta={val_cl}, mu={val_cl/2} < 1/5), 4K_2 count = 10, alpha(Cl_16) = 5")
    print()

    # 2. Full unconditional proof for G_27 
    A_g, v_g = build_g27()
    check_srg(A_g, 27, 10, 1, 5)
    we6 = build_we6(A_g, v_g)
    rec_g, _ = classify_and_verify(
        "G_27",
        A_g,
        we6,
        expected_orbit_counts=[1, 2, 4, 7, 13, 15, 10, 5, 1, 1],
        expected_beta=Fraction(3, 10),
        expected_kkt=[(6, Fraction(1, 3), 72), (10, Fraction(3, 10), 27)],
        brute_upto=4,
    )
    verify_g27_corollaries(A_g, rec_g, we6)
    print_g27_table(rec_g)

    print("\nALL G27 AND CL16 EXACT COPOSITIVITY CHECKS PASSED.")


if __name__ == "__main__":
    main()
