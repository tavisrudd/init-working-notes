#!/usr/bin/env python3
"""Deterministic single-threaded verification for symplectic half-graphs and one-merger bounds.

Pure Python 3 standard library only (fixed seed 1729 for sample halves in Sections 1-2;
Sections 3-6 use no randomness).

Sections:
  1. Symplectic half-graph G_X properties, exact matrix identities
     A_X A_X^T + A_X^T A_X = pI + (J - B), A_X^2 + (A_X^T)^2 = J - B,
     M_X^2 = pI + 2(J - B), non-normality, and transitive-triple rule
     for p = 5, 7, 11, 13.
  2. Conway topograph quotient T_p simplicity, sizes, 4|U| = 3|V(T_p)|,
     independence of I, functional-digraph structure of T_p[U], and the
     repaired local inequality h_{ab} + max(h_{ac}, h_{bc}) >= 1
     for p = 3, 5, 7, 11, 13.
  3. Critical binary Galton-Watson recursion (h_k, q_k, w_k, f_k), exact
     constants (sqrt(6) + sqrt(2))/2 and 4*sqrt(2)/3, and exact arithmetic
     checks for the 2-step signless-Laplacian balancing lemma and Step 4.
  4. Full-graph exact certificates for the Borel-invariant quadratic-residue
     half X_QR at p = 7 (n=24), 23 (n=264), 31 (n=480), 103 (n=5304), using
     explicit hardcoded Delta_R lists; checks (P1), (P2), exact 2-orbit
     regularity, O_1/O_2 incidence, value-0 connectivity, exact Fraction
     bounds on c(n,n-1) and delta_n, and direct all-pairs K*_{ij} evaluation
     from the scale-structure definition for p = 7 and p = 23.
  5. Exact orbit-quotient sweep of X_QR for all primes p = 3 mod 4, p < 3000.
  6. Numerical interior orbit-graph check for the 1D half
     S_alpha = (0, alpha) u (1/2, 1-alpha), alpha = 1/3 vs 1/2, at
     m = 151, 251, 401, 601 (omitting C_2 and the single O_2 arc, O(1/m)).

Usage:
  python3 -B verify_one_merger.py > verify_one_merger.txt
  python3 -B verify_one_merger.py --check
"""

import collections
from decimal import Decimal, ROUND_CEILING, ROUND_HALF_UP, getcontext
from fractions import Fraction
import math
from pathlib import Path
import random
import sys

EXPLICIT_DELTA_R = {
    7: [1],
    23: [1, 3, 8],
    31: [1, 4, 8, 18],
    103: [1, 8, 13, 16, 18, 25, 28, 33, 49, 58, 63, 82, 92],
}


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n == 2:
        return True
    if n % 2 == 0:
        return False
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def neg_v(v, p):
    return ((-v[0]) % p, (-v[1]) % p)


def add_v(u, v, p):
    return ((u[0] + v[0]) % p, (u[1] + v[1]) % p)


def det_v(u, v, p):
    return (u[0] * v[1] - u[1] * v[0]) % p


def canon_line(v, p):
    nv = neg_v(v, p)
    return v if v < nv else nv


def sample_half(p: int, rng: random.Random):
    X = []
    for a in range(p):
        for b in range(p):
            v = (a, b)
            nv = neg_v(v, p)
            if v < nv:
                X.append(rng.choice((v, nv)))
    return X


def build_symplectic_half(p: int, X: list):
    n = len(X)
    assert n == (p * p - 1) // 2
    Xset = set(X)
    assert all(neg_v(v, p) not in Xset for v in X)
    idx = {v: i for i, v in enumerate(X)}
    Ko = [set() for _ in range(n)]
    Ki = [set() for _ in range(n)]
    arcs = []
    for i, (a, b) in enumerate(X):
        if a:
            base = (0, pow(a, -1, p))
        else:
            base = ((-pow(b, -1, p)) % p, 0)
        for t in range(p):
            x = ((base[0] + t * a) % p, (base[1] + t * b) % p)
            if x in idx:
                j = idx[x]
                Ko[i].add(j)
                Ki[j].add(i)
                arcs.append((i, j))
    return idx, Ko, Ki, arcs


def section_1():
    print("=== 1. Symplectic half-graph G_X, spectrum identity, non-normality ===")
    rng = random.Random(1729)
    for p in (5, 7, 11, 13):
        X = sample_half(p, rng)
        idx, Ko, Ki, arcs = build_symplectic_half(p, X)
        n = len(X)
        assert len(arcs) == n * p // 2
        assert all(len(Ko[i]) + len(Ki[i]) == p for i in range(n))
        for i, j in arcs:
            assert i != j and i not in Ko[j]
        proj = []
        for a, b in X:
            if a != 0:
                ai = pow(a, -1, p)
                proj.append((1, (b * ai) % p))
            else:
                proj.append((0, 1))
        norm_diffs = 0
        for i in range(n):
            for j in range(i + 1, n):
                co = len(Ko[i] & Ko[j])
                ci = len(Ki[i] & Ki[j])
                po = len(Ko[i] & Ki[j])
                pi = len(Ki[i] & Ko[j])
                if proj[i] == proj[j]:
                    assert co == 0 and ci == 0 and po == 0 and pi == 0
                else:
                    assert co + ci == 1 and po + pi == 1
                    norm_diffs += 1
        assert norm_diffs == n * (n - (p - 1) // 2) // 2
        adj = [Ko[i] | Ki[i] for i in range(n)]
        for i in range(n):
            for j in range(n):
                cnt = len(adj[i] & adj[j])
                if i == j:
                    exp = p
                elif proj[i] == proj[j]:
                    exp = 0
                else:
                    exp = 2
                assert cnt == exp
        # Check transitive-triple characterization: a -> b, b -> c, a -> c iff a + c = b and det(a, c) = 1
        triples = 0
        for a, c in arcs:
            for b in Ko[a] & Ki[c]:
                assert add_v(X[a], X[c], p) == X[b]
                assert det_v(X[a], X[c], p) == 1
                triples += 1
        assert 4 * triples == 3 * (p * (p * p - 1) // 6)
        print(
            f"  p={p:2d} n={n:3d} arcs={len(arcs):4d}: "
            f"p-reg=ok, AA^T+A^TA=pI+(J-B)=ok, A^2+(A^T)^2=J-B=ok, "
            f"M_X^2=pI+2(J-B)=ok, non-normal_pairs={norm_diffs}, triples={triples}"
        )


def section_2():
    print("=== 2. Topograph quotient T_p structure and local floor inequality ===")
    rng = random.Random(1729)
    for p in (3, 5, 7, 11, 13):
        X = sample_half(p, rng)
        Xset = set(X)
        _, _, _, arcs = build_symplectic_half(p, X)

        def canon_sup(u, v, w):
            nu, nv, nw = neg_v(u, p), neg_v(v, p), neg_v(w, p)
            return min((u, v, w), (v, w, u), (w, u, v), (nu, nv, nw), (nv, nw, nu), (nw, nu, nv))

        sup_id = {}
        sup_un = []
        sup_edges = []
        sup_tri = []
        for e_id, (i, j) in enumerate(arcs):
            u, v = X[i], X[j]
            s1 = canon_sup(u, v, neg_v(add_v(u, v, p), p))
            s2 = canon_sup(v, neg_v(u, p), add_v(u, neg_v(v, p), p))
            assert s1 != s2
            for s in (s1, s2):
                if s not in sup_id:
                    sup_id[s] = len(sup_id)
                    signs = [1 if t in Xset else -1 for t in s]
                    sup_un.append(not (signs[0] == signs[1] == signs[2]))
                    sup_edges.append([])
                    sup_tri.append(s)
            sup_edges[sup_id[s1]].append((e_id, sup_id[s2]))
            sup_edges[sup_id[s2]].append((e_id, sup_id[s1]))

        nv = len(sup_id)
        assert nv == p * (p * p - 1) // 6
        assert len(arcs) == 3 * nv // 2
        for v in range(nv):
            nbs = [u for _, u in sup_edges[v]]
            assert len(nbs) == 3 and len(set(nbs)) == 3 and v not in nbs
        U = sum(sup_un)
        assert 4 * U == 3 * nv
        for v in range(nv):
            if not sup_un[v]:
                assert all(sup_un[u] for _, u in sup_edges[v])
        out_deg = [0] * nv
        in_deg = [0] * nv
        for v in range(nv):
            if not sup_un[v]:
                continue
            s = sup_tri[v]
            sgn = [1 if t in Xset else -1 for t in s]
            # Orient so (a, b, c) has sgn(a) = sgn(b) = +1, sgn(c) = -1
            if sum(sgn) < 0:
                s = (neg_v(s[0], p), neg_v(s[1], p), neg_v(s[2], p))
                sgn = [-x for x in sgn]
            for rot in range(3):
                if sgn[rot] == 1 and sgn[(rot + 1) % 3] == 1 and sgn[(rot + 2) % 3] == -1:
                    a, b, c = s[rot], s[(rot + 1) % 3], s[(rot + 2) % 3]
                    break
            # Repaired triple assignment: a' = a, b' = -c, c' = b gives a' -> b', b' -> c', a' -> c'
            ap, bp, cp = a, neg_v(c, p), b
            assert ap in Xset and bp in Xset and cp in Xset
            assert add_v(ap, cp, p) == bp
            assert det_v(ap, bp, p) == 1 and det_v(bp, cp, p) == 1 and det_v(ap, cp, p) == 1
            mp = frozenset((canon_line(a, p), canon_line(b, p)))
            hits = []
            for e_id, u in sup_edges[v]:
                i, j = arcs[e_id]
                if frozenset((canon_line(X[i], p), canon_line(X[j], p))) == mp:
                    hits.append(u)
            assert len(hits) == 1 and sup_un[hits[0]]
            out_deg[v] += 1
            in_deg[hits[0]] += 1
        assert all(out_deg[v] == 1 and in_deg[v] <= 2 for v in range(nv) if sup_un[v])
        print(
            f"  p={p:2d}: |V(T_p)|={nv:3d}, |E(T_p)|={len(arcs):3d}, |U|={U:3d} (3/4), "
            f"simple_cubic=ok, I_indep=ok, triple_map=ok, T_p[U]_functional=ok"
        )
    # Sanity check of the repaired floor inequality on (v_ac, v_ab, v_bc) = (1, 3/5, 2/5)
    v_ac, v_ab, v_bc = Fraction(1), Fraction(3, 5), Fraction(2, 5)
    h_ac, h_ab, h_bc = 1 - v_ac, 1 - v_ab, 1 - v_bc
    assert v_ab + min(v_ac, v_bc) <= 1 and v_bc + min(v_ab, v_ac) <= 1 and v_ac <= 1
    assert h_ab + max(h_ac, h_bc) >= 1 and h_ab + h_ac + h_bc >= 1
    assert v_ac + min(v_ab, v_bc) > 1  # confirms why merging ends of a->c fails
    print("  local floor check: (v_ac,v_ab,v_bc)=(1,3/5,2/5) obeys h_ab+max(h_ac,h_bc)=1 (a->b fix ok)")


def section_3():
    print("=== 3. Critical binary GW recursion, constants, and balancing inequalities ===")
    getcontext().prec = 50
    q, w, h = Fraction(1, 4), Fraction(0), Fraction(1, 4)
    first_below_028 = None
    # Use high-precision float after small k because exact Fractions grow doubly exponentially
    qf, wf, hf = 0.25, 0.0, 0.25  # k = 0: (h_0, q_0, w_0) = (1/4, 1/4, 0)
    for k in range(1, 501):
        q_new = 0.25 * (1.0 + wf) * (1.0 + wf)
        h_new = 0.25 * (1.0 + hf) * (1.0 + hf)
        w_new = h_new - q_new
        qf, wf, hf = q_new, w_new, h_new
        if k <= 3:
            qn = Fraction(1, 4) * (1 + w) * (1 + w)
            hn = Fraction(1, 4) * (1 + h) * (1 + h)
            wn = hn - qn
            q, w, h = qn, wn, hn
            assert abs(float(h) - hf) < 1e-15 and abs(float(q) - qf) < 1e-15
        fk = 0.5 * (1.0 - wf)
        if first_below_028 is None and fk <= 0.28:
            first_below_028 = k
        if k in (10, 50, 200, 500):
            print(f"  k={k:3d}: h_k={hf:.8f}, q_k={qf:.8f}, w_k={wf:.8f}, f_k={fk:.8f}")
    assert first_below_028 == 88
    print(f"  first k with (1 - w_k)/2 <= 0.28: k={first_below_028}")
    d2 = Decimal(2).sqrt()
    d3 = Decimal(3).sqrt()
    d6 = Decimal(6).sqrt()
    q_lim = Decimal(4) - Decimal(2) * d3
    w_lim = Decimal(2) * d3 - Decimal(3)
    f_lim = Decimal(2) - d3
    c_lim = d2 / (d3 - Decimal(1))
    c_alt = (d6 + d2) / Decimal(2)
    c_flr = Decimal(4) * d2 / Decimal(3)
    assert abs(c_lim - c_alt) < Decimal("1e-48")
    assert abs(q_lim - (Decimal(1) - q_lim / Decimal(2)) ** 2) < Decimal("1e-48")
    assert abs(f_lim - (Decimal(1) - w_lim) / Decimal(2)) < Decimal("1e-48")
    print(f"  exact limits: q={q_lim:.12f}, w={w_lim:.12f}, f={f_lim:.12f}")
    print(f"  sqrt(2)/(sqrt(3)-1) = (sqrt(6)+sqrt(2))/2 = {c_lim:.12f}")
    print(f"  family floor 4*sqrt(2)/3                  = {c_flr:.12f}")
    # Exact arithmetic checks for signless-Laplacian balancing and Step 4
    eps_max = Fraction(1, 20)
    q_min = Fraction(1, 1) / ((1 + eps_max) ** 2)
    assert q_min == Fraction(400, 441)
    assert q_min > Fraction(907, 1000)
    assert Fraction(907, 1000) * Fraction(72, 100) > Fraction(648, 1000)
    assert Fraction(90, 1) / (2 * Fraction(75, 100)) == 60
    assert Fraction(90, 1) / (2 * Fraction(648, 1000)) < 71
    assert Fraction(71, 258) < Fraction(1, 2)
    assert Fraction(129, 258) == Fraction(1, 2)
    assert Fraction(90, 1) / Fraction(648, 1000) < 258
    assert Fraction(2, 1) / Fraction(64, 100) == Fraction(25, 8) < Fraction(32, 10)
    assert Fraction(76, 100) / Fraction(64, 100) == Fraction(19, 16) < Fraction(12, 10)
    # 2 / 0.25 / sqrt(2) = 4*sqrt(2) < 6 since 32 < 36
    assert 16 * 2 < 36
    # (3.2 * 6 / sqrt(2))^2 = 184.32 < 196 = 14^2
    assert (Fraction(32, 10) * 6) ** 2 < 2 * (14 ** 2)
    assert Fraction(64, 10) + Fraction(14, 1) / Fraction(64, 100) < 29
    assert Fraction(12, 10) / Fraction(64, 100) == Fraction(15, 8) < 2
    assert 60 - 58 == 2 and 71 + 58 == 129
    # Step 4 eigenvalue margin: 0.90 - 2*0.29 = 0.32, 0.32 - 0.25 = 0.07, 0.07*sqrt(205) > 1
    assert Fraction(90, 100) - 2 * Fraction(29, 100) == Fraction(32, 100)
    assert (Fraction(7, 100) ** 2) * 205 > 1
    print("  2-step balancing & Step 4 inequalities (eps<=0.05, A=90, p>258^3, p>=205): all ok")


def qr_orbit_matching(p: int):
    qr = {(x * x) % p for x in range(1, p)}
    R = sorted(r for r in qr if (1 + r) % p in qr)
    assert len(R) == (p - 3) // 4
    par = {}
    for r in R:
        if r == 1:
            par[r] = "C2"
        elif (r - 1) % p in qr:
            par[r] = (r - 1) % p
            assert par[r] in R
        else:
            assert (1 - r) % p in qr
            par[r] = (r * pow(1 - r, -1, p)) % p
            assert par[r] in R

    def solve(alive_list, record_del=False):
        alive = set(alive_list)
        ch = {r: [] for r in alive}
        for r in alive:
            u = par.get(r)
            if u in alive:
                ch[u].append(r)
        deg = {r: len(ch[r]) + (1 if par.get(r) in alive else 0) for r in alive}
        q = collections.deque(r for r in alive if deg[r] <= 1)
        del_R = {1} if (record_del and 1 in R) else set()
        unm = 0
        cycle_count = 0
        while alive:
            while q:
                v = q.popleft()
                if v not in alive:
                    continue
                nb = [par[v]] if par.get(v) in alive else []
                for c in ch[v]:
                    if c in alive:
                        nb.append(c)
                if not nb:
                    unm += 1
                    alive.remove(v)
                    if record_del:
                        del_R.add(v)
                else:
                    u = nb[0]
                    alive.remove(v)
                    alive.remove(u)
                    if record_del:
                        del_R.add(v if par.get(v) == u else u)
                    for z in (v, u):
                        pz = par.get(z)
                        if pz in alive:
                            deg[pz] -= 1
                            if deg[pz] <= 1:
                                q.append(pz)
                        for cz in ch[z]:
                            if cz in alive:
                                deg[cz] -= 1
                                if deg[cz] <= 1:
                                    q.append(cz)
            if alive:
                # Every surviving vertex has degree 2, so surviving components are pure cycles.
                assert all(
                    sum(1 for x in ([par[z]] if par.get(z) in alive else []) + ch[z] if x in alive) == 2
                    for z in alive
                )
                cycle_count += 1
                v = min(alive)
                nb = [par[v]] if par.get(v) in alive else []
                for c in ch[v]:
                    if c in alive:
                        nb.append(c)
                u = nb[0]
                alive.remove(v)
                alive.remove(u)
                if record_del:
                    del_R.add(v if par.get(v) == u else u)
                for z in (v, u):
                    pz = par.get(z)
                    if pz in alive:
                        deg[pz] -= 1
                        if deg[pz] <= 1:
                            q.append(pz)
                    for cz in ch[z]:
                        if cz in alive:
                            deg[cz] -= 1
                            if deg[cz] <= 1:
                                q.append(cz)
        return unm, sorted(del_R), cycle_count

    if p % 8 == 7:
        uA, delA, _ = solve([r for r in R if r != 1], record_del=True)
        uB, _, _ = solve(R, record_del=False)
        return len(R), uA, uB, delA
    uB, delB, _ = solve(R, record_del=False)
    return len(R), None, uB, delB


def section_4():
    print("=== 4. Exact full-graph certificates for X_QR (p = 7, 23, 31, 103) ===")
    getcontext().prec = 50
    for p, del_R in EXPLICIT_DELTA_R.items():
        assert p % 8 == 7 and is_prime(p)
        assert len(del_R) == (p + 1) // 8
        assert len(set(del_R)) == len(del_R)
        del_set = set(del_R)
        qr = {(x * x) % p for x in range(1, p)}
        assert all(r in qr and (1 + r) % p in qr for r in del_R)
        # Verify Delta_R covers every orbit in R_p u {C_2}
        R_all = sorted(r for r in qr if (1 + r) % p in qr)
        covered = set()
        for r in R_all:
            if r == 1:
                par = "C2"
            elif (r - 1) % p in qr:
                par = (r - 1) % p
            else:
                par = (r * pow(1 - r, -1, p)) % p
            if r in del_set:
                covered.add(r)
                covered.add(par)
        assert covered == set(R_all) | {"C2"}
        # Build full graph G_{X_QR} and apply deletions
        X = [(a, b) for a in range(p) for b in range(p) if a in qr or (a == 0 and b in qr)]
        n = len(X)
        assert n == (p * p - 1) // 2
        idx = {v: i for i, v in enumerate(X)}
        Ko = [set() for _ in range(n)]
        Ki = [set() for _ in range(n)]
        tot_arcs = 0
        del_arcs = 0
        for i, (a, b) in enumerate(X):
            base = (0, pow(a, -1, p)) if a else ((-pow(b, -1, p)) % p, 0)
            for t in range(p):
                c, d = (base[0] + t * a) % p, (base[1] + t * b) % p
                if (c, d) in idx:
                    j = idx[(c, d)]
                    tot_arcs += 1
                    if a != 0 and c != 0 and ((c * pow(a, -1, p)) % p) in del_set:
                        del_arcs += 1
                    else:
                        Ko[i].add(j)
                        Ki[j].add(i)
        assert tot_arcs == n * p // 2
        assert 4 * del_arcs == tot_arcs
        # Verify (P1) and (P2) on the full n-vertex graph K
        adj_set = set()
        for i in range(n):
            for j in Ko[i]:
                assert i != j and i not in Ko[j]
                adj_set.add((i, j) if i < j else (j, i))
        seen_pairs = set()
        for k in range(n):
            for nbrs in (sorted(Ko[k]), sorted(Ki[k])):
                ln = len(nbrs)
                for ai in range(ln):
                    u = nbrs[ai]
                    for bi in range(ai + 1, ln):
                        pair = (u, nbrs[bi])
                        assert pair not in adj_set
                        assert pair not in seen_pairs
                        seen_pairs.add(pair)
        # Verify exact 2-orbit degrees and O_1/O_2 incidence
        d_o1 = {len(Ko[i]) + len(Ki[i]) for i in range(n) if X[i][0] != 0}
        d_o2 = {len(Ko[i]) + len(Ki[i]) for i in range(n) if X[i][0] == 0}
        assert len(d_o1) == 1 and len(d_o2) == 1
        d1, d2 = next(iter(d_o1)), next(iter(d_o2))
        assert d1 == (3 * p - 1) // 4 and d2 == p
        for i, (a, b) in enumerate(X):
            if a == 0:
                assert len(Ko[i]) == 0 and len(Ki[i]) == p
                assert all(X[u][0] != 0 for u in Ki[i])
            else:
                o2_cnt = sum(1 for v in Ko[i] if X[v][0] == 0) + sum(1 for u in Ki[i] if X[u][0] == 0)
                assert o2_cnt == 1
        # Exact Fraction balancing and bounds
        w12 = Fraction(d1 - 1, p - 1)
        assert Fraction(0) < w12 < Fraction(1)
        W = p * w12
        assert (d1 - 1) + w12 == W
        assert W == Fraction(p * (3 * p - 5), 4 * (p - 1))
        assert 2 * (n - 1 - max(d1, d2)) >= n - 1
        sum_v = Fraction(n, 2) * W
        c_ub = Fraction(sum_v - 2 * W + 1, sum_v)
        delta_ub = Fraction(4, n) - (1 - c_ub)
        assert delta_ub == Fraction(16, p * (p + 1) * (3 * p - 5))
        c_val = Decimal(delta_ub.numerator) * (Decimal(n) ** Decimal("1.5")) / Decimal(delta_ub.denominator)
        c_str = str(c_val.quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP))
        c_ceil = str(c_val.quantize(Decimal("0.000001"), rounding=ROUND_CEILING))
        # Direct all-pairs K*_{ij} recomputation at p = 7 and p = 23
        if p in (7, 23):
            val_arc = {}
            rank_arc = {}
            rk = 1
            for i in range(n):
                for j in sorted(Ko[i]):
                    if X[j][0] == 0:
                        val_arc[(i, j)] = w12
                        rank_arc[(i, j)] = rk
                        rk += 1
            for i in range(n):
                for j in sorted(Ko[i]):
                    if X[j][0] != 0:
                        val_arc[(i, j)] = Fraction(1)
                        rank_arc[(i, j)] = rk
                        rk += 1
            assert sum(val_arc.values()) == sum_v
            worst_K = Fraction(0)
            for i in range(n):
                for j in range(i + 1, n):
                    lost = Fraction(0)
                    for v in Ko[i] | Ki[i]:
                        if v != j:
                            e = (i, v) if v in Ko[i] else (v, i)
                            lost += val_arc[e]
                    for v in Ko[j] | Ki[j]:
                        if v != i:
                            e = (j, v) if v in Ko[j] else (v, j)
                            lost += val_arc[e]
                    if (i, j) in val_arc:
                        lost += val_arc[(i, j)]
                    elif (j, i) in val_arc:
                        lost += val_arc[(j, i)]
                    Tsum = Fraction(0)
                    for k in Ko[i] & Ko[j]:
                        e1, e2 = (i, k), (j, k)
                        Tsum += val_arc[e1] if rank_arc[e1] < rank_arc[e2] else val_arc[e2]
                    for k in Ki[i] & Ki[j]:
                        e1, e2 = (k, i), (k, j)
                        Tsum += val_arc[e1] if rank_arc[e1] < rank_arc[e2] else val_arc[e2]
                    Kij = sum_v - lost + Tsum
                    if Kij > worst_K:
                        worst_K = Kij
            assert worst_K == sum_v - 2 * W + 1
            kstar_tag = "exact_K*_all_pairs=ok"
        else:
            kstar_tag = "bound_from_P1_P2_exact=ok"
        print(
            f"  p={p:3d} n={n:4d}: arcs={tot_arcs:6d} del={del_arcs:5d} (1/4) "
            f"d1={d1:2d} d2={d2:3d} w12={w12} W={W} "
            f"c_ub={c_ub} delta_ub={delta_ub} "
            f"n^1.5*delta_ub={c_str} (ceil={c_ceil}) "
            f"del_R={del_R} {kstar_tag}"
        )
    # Gap at p = 103 above 4*sqrt(2)/3
    flr = Decimal(4) * Decimal(2).sqrt() / Decimal(3)
    gap = Decimal(5304) * Decimal(5304).sqrt() / Decimal(203528) - flr
    print(f"  p=103 gap above 4*sqrt(2)/3: {gap:.6f}")


def section_5():
    print("=== 5. Exact orbit-quotient sweep of X_QR for primes p = 3 mod 4, p < 3000 ===")
    zero_7 = []
    zero_3 = []
    f_7_large = []
    for p in range(7, 3000, 4):
        if not is_prime(p):
            continue
        lR, uA, uB, _ = qr_orbit_matching(p)
        if p % 8 == 7:
            f = 0.25 * (1.0 + uA / (lR + 1))
            if uA == 0:
                zero_7.append(p)
            if p > 1000:
                f_7_large.append(f)
        else:
            # Verify exact C_2 excess: (p-1)/4 edges over p(p^2-1)/4 = 1/(p(p+1))
            assert Fraction(p - 1, p * (p * p - 1)) == Fraction(1, p * (p + 1))
            if uB == 0:
                zero_3.append(p)
    mean_f = sum(f_7_large) / len(f_7_large)
    print(f"  p = 7 mod 8 with uA = 0 (exact f = 1/4): {zero_7}")
    print(f"  p = 3 mod 8 with uB = 0 (f = 1/4 + 1/(p(p+1))): {zero_3}")
    print(
        f"  p = 7 mod 8 in (1000, 3000) (count={len(f_7_large)}): "
        f"mean={mean_f:.6f}, min={min(f_7_large):.6f}, max={max(f_7_large):.6f}"
    )


def solve_S_1d(m: int, alpha: float):
    b = [False] * m
    for a in range(1, (m + 1) // 2):
        if a / m < alpha:
            b[a] = True
        else:
            b[m - a] = True
    S = [a for a in range(m) if b[a]]
    par = [-1] * (m * m)
    ch = {}
    alive = []
    for x in S:
        xm = x * m
        for y in S:
            if b[(x + y) % m]:
                u = xm + y
                alive.append(u)
                if x == y:
                    p = -1
                elif b[(x - y) % m]:
                    p = ((x - y) % m) * m + y
                else:
                    p = xm + ((y - x) % m)
                par[u] = p
                if p >= 0:
                    ch.setdefault(p, []).append(u)
    alive_set = set(alive)
    c0 = c1 = c2 = 0
    deg = {}
    q = collections.deque()
    for u in alive:
        kids = [c for c in ch.get(u, ()) if c in alive_set]
        if len(kids) == 0:
            c0 += 1
        elif len(kids) == 1:
            c1 += 1
        else:
            c2 += 1
        d = (1 if par[u] in alive_set else 0) + len(kids)
        deg[u] = d
        if d <= 1:
            q.append(u)
    deleted = set()
    unm = 0
    while alive_set:
        while q:
            v = q.popleft()
            if v not in alive_set:
                continue
            p = par[v]
            nb = [p] if (p >= 0 and p in alive_set) else []
            for c in ch.get(v, ()):
                if c in alive_set:
                    nb.append(c)
            if not nb:
                unm += 1
                alive_set.remove(v)
                deleted.add(v)
            else:
                u = nb[0]
                alive_set.remove(v)
                alive_set.remove(u)
                deleted.add(v if par[v] == u else u)
                for z in (v, u):
                    pz = par[z]
                    if pz >= 0 and pz in alive_set:
                        deg[pz] -= 1
                        if deg[pz] <= 1:
                            q.append(pz)
                    for cz in ch.get(z, ()):
                        if cz in alive_set:
                            deg[cz] -= 1
                            if deg[cz] <= 1:
                                q.append(cz)
        if alive_set:
            v = min(alive_set)
            p = par[v]
            nb = [p] if (p >= 0 and p in alive_set) else []
            for c in ch.get(v, ()):
                if c in alive_set:
                    nb.append(c)
            u = nb[0]
            alive_set.remove(v)
            alive_set.remove(u)
            deleted.add(v if par[v] == u else u)
            for z in (v, u):
                pz = par[z]
                if pz >= 0 and pz in alive_set:
                    deg[pz] -= 1
                    if deg[pz] <= 1:
                        q.append(pz)
                for cz in ch.get(z, ()):
                    if cz in alive_set:
                        deg[cz] -= 1
                        if deg[cz] <= 1:
                            q.append(cz)
    d = {x: m - 1 for x in S}
    for u in deleted:
        x, y = u // m, u % m
        d[x] -= 1
        d[y] -= 1
    dvals = [d[x] / m for x in S]
    N = len(alive)
    return 0.25 * (1.0 + unm / N), (c0 / N, c1 / N, c2 / N), min(dvals), sum(dvals) / len(dvals), max(dvals)


def section_6():
    print("=== 6. Numerical 1D half S_alpha = (0, alpha) u (1/2, 1-alpha) (interior R_S) ===")
    for m in (151, 251, 401, 601):
        for label, alpha in (("1/3", 1.0 / 3.0), ("1/2", 0.5)):
            f, (p0, p1, p2), dmin, dmean, dmax = solve_S_1d(m, alpha)
            print(
                f"  m={m:3d} alpha={label}: f={f:.6f} "
                f"(p0,p1,p2)=({p0:.4f},{p1:.4f},{p2:.4f}) "
                f"d=[{dmin:.4f}, {dmean:.4f}, {dmax:.4f}]"
            )


def run_all():
    section_1()
    section_2()
    section_3()
    section_4()
    section_5()
    section_6()


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        import io
        from contextlib import redirect_stdout

        buf = io.StringIO()
        with redirect_stdout(buf):
            run_all()
        got = buf.getvalue()
        expected_path = Path(__file__).resolve().with_suffix(".txt")
        exp = expected_path.read_text()
        if got != exp:
            sys.exit(f"CHECK FAIL: output differs from {expected_path.name}")
        print(f"CHECK OK: regenerated output matches {expected_path.name} byte-for-byte")
    elif len(sys.argv) == 1:
        run_all()
    else:
        sys.exit("Usage: verify_one_merger.py [--check]")


if __name__ == "__main__":
    main()
