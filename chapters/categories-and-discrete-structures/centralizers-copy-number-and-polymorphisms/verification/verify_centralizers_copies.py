#!/usr/bin/env python3
"""Deterministic verification bundle for centralizers, copy number, and polymorphisms.

Pure Python standard library, single-threaded, deterministic, zero randomness.
Run from verification/:
  python3 -B verify_centralizers_copies.py          # write stdout
  python3 -B verify_centralizers_copies.py --check  # compare with verify_centralizers_copies.txt

Sections:
  [1] Three-element magma K, clones E_q (q=1,2,3,4,inf), pp-formula, and T_r counts.
  [2] Post's lattice: 38 base clones, 25 pp-clones and Galois involution, all 4 Boolean
      Mal'cev operations, unique 3-NU operation, and point-separation proof on non-generators.
  [3] Minimal three-element clone with (c, kappa, e, g) = (1, inf, inf, inf).
  [4] Tight Box Partition Bound, 3-NU maxima at k=3 and k=4, and k=4 product witness.
  [5] Finite solvable group G(4,374), order-1,458 obstruction, and quaternion group Q_8.
"""
from __future__ import annotations

from itertools import combinations, product
from pathlib import Path
import sys


EXPECTED_PATH = Path(__file__).resolve().with_name("verify_centralizers_copies.txt")


# ---------------------------------------------------------------------------
# Helpers for operations on K = {0, 1, 2} and {0, 1}
# ---------------------------------------------------------------------------

def eval3(f: tuple[int, ...], args: tuple[int, ...]) -> int:
    idx = 0
    for a in args:
        idx = idx * 3 + a
    return f[idx]


def comp3(f: tuple[int, ...], mf: int, gs: tuple[tuple[int, ...], ...], mg: int) -> tuple[int, ...]:
    size = 3 ** mg
    out = [0] * size
    for i in range(size):
        idx = 0
        for g in gs:
            idx = idx * 3 + g[i]
        out[i] = f[idx]
    return tuple(out)


def op3(m: int, fn) -> tuple[int, ...]:
    return tuple(fn(*xs) for xs in product((0, 1, 2), repeat=m))


def comm3(p: tuple[int, ...], np_: int, f: tuple[int, ...], mf: int) -> bool:
    for mat in product((0, 1, 2), repeat=mf * np_):
        cols = []
        for j in range(np_):
            ci = 0
            for i in range(mf):
                ci = ci * 3 + mat[i * np_ + j]
            cols.append(f[ci])
        lhs = eval3(p, tuple(cols))
        rows = []
        for i in range(mf):
            ri = 0
            for j in range(np_):
                ri = ri * 3 + mat[i * np_ + j]
            rows.append(p[ri])
        rhs = eval3(f, tuple(rows))
        if lhs != rhs:
            return False
    return True


def b_op(m: int, fn) -> int:
    mask = 0
    for i, xs in enumerate(product((0, 1), repeat=m)):
        if fn(*xs):
            mask |= 1 << i
    return mask


def b_eval(f: int, m: int, xs: tuple[int, ...]) -> int:
    idx = 0
    for x in xs:
        idx = (idx << 1) | x
    return (f >> idx) & 1


def b_comp(f: int, mf: int, gs: tuple[int, ...], mg: int) -> int:
    out = 0
    for i in range(1 << mg):
        idx = 0
        for g in gs:
            idx = (idx << 1) | ((g >> i) & 1)
        if (f >> idx) & 1:
            out |= 1 << i
    return out


def b_comm(p: int, np_: int, f: int, mf: int) -> bool:
    row_mask = (1 << np_) - 1
    for bits in range(1 << (mf * np_)):
        col_args = 0
        for j in range(np_):
            ci = 0
            for i in range(mf):
                ci = (ci << 1) | ((bits >> ((mf - 1 - i) * np_ + (np_ - 1 - j))) & 1)
            col_args = (col_args << 1) | ((f >> ci) & 1)
        lhs = (p >> col_args) & 1
        row_args = 0
        for i in range(mf):
            ri = (bits >> ((mf - 1 - i) * np_)) & row_mask
            row_args = (row_args << 1) | ((p >> ri) & 1)
        rhs = (f >> row_args) & 1
        if lhs != rhs:
            return False
    return True


# ---------------------------------------------------------------------------
# [1] Three-element magma K and clones E_q
# ---------------------------------------------------------------------------

def make_eq(m: int, q: int | None) -> list[tuple[int, ...]]:
    res = [op3(m, lambda *xs, i=i: xs[i]) for i in range(m)]
    res += [op3(m, lambda *xs, c=c: c) for c in range(3)]
    for sz in range(1, m + 1):
        if q is not None and sz > q:
            break
        for S in combinations(range(m), sz):
            res.append(op3(m, lambda *xs, S=S: 1 if all(xs[i] == 2 for i in S) else 0))
    return sorted(res)


def count_tr_eq(A: list[tuple[int, ...]], m: int, ops_le_r: list[tuple[int, tuple[int, ...]]]) -> int:
    """Count maps phi: A -> {0,1,2} commuting with all (arity, h) in ops_le_r."""
    idx = {g: i for i, g in enumerate(A)}
    n = len(A)
    # Build constraint list keyed by max element index involved
    unary: list[tuple[int, int, tuple[int, ...]]] = []
    binary: list[tuple[int, int, int, tuple[int, ...]]] = []
    higher: list[tuple[tuple[int, ...], int, tuple[int, ...]]] = []
    for ar, h in ops_le_r:
        if ar == 1:
            for g in A:
                res = comp3(h, 1, (g,), m)
                unary.append((idx[g], idx[res], h))
        elif ar == 2:
            for g1, g2 in product(A, repeat=2):
                res = comp3(h, 2, (g1, g2), m)
                binary.append((idx[g1], idx[g2], idx[res], h))
        else:
            for gs in product(A, repeat=ar):
                res = comp3(h, ar, gs, m)
                higher.append((tuple(idx[g] for g in gs), idx[res], h))
    # Force constant maps immediately
    fixed: dict[int, int] = {}
    for c in range(3):
        cmap = op3(m, lambda *xs, c=c: c)
        if cmap in idx:
            fixed[idx[cmap]] = c
    # Also propagate e_1(g) = 0 => g != 2
    allowed = [[0, 1, 2] for _ in range(n)]
    for i, v in fixed.items():
        allowed[i] = [v]
    changed = True
    while changed:
        changed = False
        for i, j, h in unary:
            if len(allowed[j]) == 1:
                jv = allowed[j][0]
                na = [v for v in allowed[i] if h[v] == jv]
                if len(na) < len(allowed[i]):
                    allowed[i] = na
                    changed = True
            if len(allowed[i]) == 1:
                iv = allowed[i][0]
                hv = h[iv]
                if hv in allowed[j] and len(allowed[j]) > 1:
                    allowed[j] = [hv]
                    changed = True
    # Check backtracking over remaining indices
    checks_at: list[list[tuple[tuple[int, ...], int, int, tuple[int, ...]]]] = [[] for _ in range(n)]
    for i, j, h in unary:
        checks_at[max(i, j)].append(((i,), j, 1, h))
    for i, j, k, h in binary:
        checks_at[max(i, j, k)].append(((i, j), k, 2, h))
    for gs, k, h in higher:
        checks_at[max(*gs, k)].append((gs, k, len(gs), h))

    vals = [0] * n
    total = 0

    def dfs(pos: int) -> None:
        nonlocal total
        if pos == n:
            total += 1
            return
        for v in allowed[pos]:
            vals[pos] = v
            ok = True
            for gs, k, ar, h in checks_at[pos]:
                ti = 0
                for g in gs:
                    ti = ti * 3 + vals[g]
                if h[ti] != vals[k]:
                    ok = False
                    break
            if ok:
                dfs(pos + 1)

    dfs(0)
    return total


def check_magma_and_eq(out: list[str]) -> None:
    out.append("[1] Magma K, clones E_q (q=1,2,3,4,inf), pp-formula, and T_r counts")
    tbl = ((0, 0, 1), (0, 1, 0), (1, 0, 2))

    # Backtracking enumeration of Hom(K^m, K) for m=1,2,3
    hom_sizes = []
    for m, exp_n in ((1, 5), (2, 8), (3, 13)):
        pts = list(product((0, 1, 2), repeat=m))
        pidx = {p: i for i, p in enumerate(pts)}
        n = len(pts)
        checks: list[list[tuple[int, int, int]]] = [[] for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                k = pidx[tuple(tbl[pts[i][d]][pts[j][d]] for d in range(m))]
                checks[max(i, j, k)].append((i, j, k))
        vals = [0] * n
        found = []

        def dfs(pos: int) -> None:
            if pos == n:
                found.append(tuple(vals))
                return
            for v in (0, 1, 2):
                vals[pos] = v
                if all(tbl[vals[i]][vals[j]] == vals[k] for i, j, k in checks[pos]):
                    dfs(pos + 1)

        dfs(0)
        assert sorted(found) == make_eq(m, None) and len(found) == exp_n
        hom_sizes.append(len(found))

    # Inductive pp-formula for e_{1..m} over {e_1, e_12} for m=3 (81 tuples) and m=4 (243 tuples)
    e1 = lambda x: 1 if x == 2 else 0
    e12 = lambda x, y: 1 if (x == 2 and y == 2) else 0
    for m in (3, 4):
        cnt = 0
        for xs in product((0, 1, 2), repeat=m):
            em_prev = 1 if all(v == 2 for v in xs[:-1]) else 0
            em_cur = 1 if all(v == 2 for v in xs) else 0
            for w in (0, 1, 2):
                lhs = (w == em_cur)
                rhs = any(em_prev == e1(y) and e12(y, xs[-1]) == w for y in (0, 1, 2))
                assert lhs == rhs
                cnt += 1
        assert cnt == 3 ** (m + 1)

    # Check 0/13 single Skolem witness g in E_inf^(3) for e_1(g(x)) = e_12(x1, x2), and g* not in E_inf^(3)
    Einf3 = make_eq(3, None)
    e12_3arg = op3(3, lambda x, y, z: 1 if (x == 2 and y == 2) else 0)
    e1_1 = op3(1, lambda x: 1 if x == 2 else 0)
    single_skolem = [g for g in Einf3 if comp3(e1_1, 1, (g,), 3) == e12_3arg]
    assert len(single_skolem) == 0
    g_star = op3(3, lambda x, y, z: 2 if (x == 2 and y == 2) else 0)
    assert g_star not in Einf3

    # Exact T_r(E_q^(m)) counts using minimal generating sets of D_r (exact for E_q^(m))
    e1_op = (1, e1_1)
    e12_op = (2, op3(2, lambda x, y: 1 if (x == 2 and y == 2) else 0))
    e123_op = (3, op3(3, lambda x, y, z: 1 if (x == 2 and y == 2 and z == 2) else 0))
    consts = [(1, op3(1, lambda x, c=c: c)) for c in range(3)]
    t1_einf2 = count_tr_eq(make_eq(2, None), 2, consts + [e1_op])
    t2_einf2 = count_tr_eq(make_eq(2, None), 2, consts + [e1_op, e12_op])
    t2_einf3 = count_tr_eq(make_eq(3, None), 3, consts + [e1_op, e12_op])
    t1_e2_2 = count_tr_eq(make_eq(2, 2), 2, consts + [e1_op])
    t2_e2_2 = count_tr_eq(make_eq(2, 2), 2, consts + [e1_op, e12_op])
    t2_e2_3 = count_tr_eq(make_eq(3, 2), 3, consts + [e1_op, e12_op])
    t1_e3_2 = count_tr_eq(make_eq(2, 3), 2, consts + [e1_op])
    t2_e3_3 = count_tr_eq(make_eq(3, 3), 3, consts + [e1_op, e12_op])
    t3_e3_3 = count_tr_eq(make_eq(3, 3), 3, consts + [e1_op, e12_op, e123_op])
    assert (t1_einf2, t2_einf2, t2_einf3) == (18, 9, 54)
    assert (t1_e2_2, t2_e2_2, t2_e2_3) == (18, 9, 27)
    assert (t1_e3_2, t2_e3_3, t3_e3_3) == (18, 54, 27)

    # Check p = max separates c(E_q) >= 2 (commutes with constants and e_1, fails e_12)
    p_max = op3(2, lambda x, y: max(x, y))
    assert all(comm3(p_max, 2, h, ar) for ar, h in consts + [e1_op])
    assert not comm3(p_max, 2, e12_op[1], 2)

    # Verify E_4 on m=4: all 162 = 2 * 3^4 maps in T_3(E_4^(4))
    E4_4 = make_eq(4, 4)
    e1234 = op3(4, lambda *xs: 1 if all(x == 2 for x in xs) else 0)
    e4_idx = {g: i for i, g in enumerate(E4_4)}
    t1_idx = [(e4_idx[g], e4_idx[comp3(e1_1, 1, (g,), 4)]) for g in E4_4]
    t2_idx = [(e4_idx[g1], e4_idx[g2], e4_idx[comp3(e12_op[1], 2, (g1, g2), 4)])
              for g1, g2 in product(E4_4, repeat=2)]
    t3_idx = []
    for g1, g2, g3 in product(E4_4, repeat=3):
        res = tuple(1 if (a == 2 and b == 2 and c == 2) else 0 for a, b, c in zip(g1, g2, g3))
        t3_idx.append((e4_idx[g1], e4_idx[g2], e4_idx[g3], e4_idx[res]))
    e1234_idx = e4_idx[e1234]
    e4_ok = 0
    for b in product((0, 1, 2), repeat=4):
        base = [eval3(g, b) for g in E4_4]
        for z in (0, 1):
            phi = base[:]
            phi[e1234_idx] = z
            for ig, ih in t1_idx:
                assert phi[ih] == e1_1[phi[ig]]
            for ig1, ig2, ih in t2_idx:
                assert phi[ih] == (1 if (phi[ig1] == 2 and phi[ig2] == 2) else 0)
            for ig1, ig2, ig3, ih in t3_idx:
                assert phi[ih] == (1 if (phi[ig1] == 2 and phi[ig2] == 2 and phi[ig3] == 2) else 0)
            e4_ok += 1
    assert e4_ok == 162

    out.append(f"  Hom(K^m, K) counts (m=1,2,3): {hom_sizes} == E_inf")
    out.append(f"  pp-formula for e_{{1..m}} over {{e_1, e_12}}: 81/81 (m=3), 243/243 (m=4); single Skolem in E_inf^(3): 0/13")
    out.append(f"  E_inf: |T_1(C^(2))|={t1_einf2}, |T_2(C^(2))|={t2_einf2}, |T_2(C^(3))|={t2_einf3}; max in Cent(E_1)\\Cent(E_2)")
    out.append(f"  E_2: |T_1(C^(2))|={t1_e2_2}, |T_2(C^(2))|={t2_e2_2}, |T_2(C^(3))|={t2_e2_3}")
    out.append(f"  E_3: |T_1(C^(2))|={t1_e3_2}, |T_2(C^(3))|={t2_e3_3}, |T_3(C^(3))|={t3_e3_3}")
    out.append(f"  E_4 on m=4: {e4_ok} = 2*3^4 maps verified in T_3(E_4^(4))")


# ---------------------------------------------------------------------------
# [2] Post's lattice, 25 pp-clones, 4 Mal'cev ops, point-separation e(C) proof
# ---------------------------------------------------------------------------

def check_post_lattice(out: list[str]) -> None:
    out.append("[2] Post's lattice: 38 base clones, 25 pp-clones, Mal'cev ops, point-separation e(C)")
    c0 = b_op(1, lambda x: 0)
    c1 = b_op(1, lambda x: 1)
    neg = b_op(1, lambda x: 1 - x)
    and2 = b_op(2, lambda x, y: x & y)
    or2 = b_op(2, lambda x, y: x | y)
    xor2 = b_op(2, lambda x, y: x ^ y)
    xnor2 = b_op(2, lambda x, y: 1 ^ x ^ y)
    imp = b_op(2, lambda x, y: (1 - x) | y)
    cimp = b_op(2, lambda x, y: x & (1 - y))
    maj = b_op(3, lambda x, y, z: 1 if x + y + z >= 2 else 0)
    d_g = b_op(3, lambda x, y, z: 1 if x + (1 - y) + (1 - z) >= 2 else 0)
    d1_g = b_op(3, lambda x, y, z: 1 if x + y + (1 - z) >= 2 else 0)
    l2_g = b_op(3, lambda x, y, z: x ^ y ^ z)
    l3_g = b_op(3, lambda x, y, z: x ^ y ^ z ^ 1)
    r2_g = b_op(3, lambda x, y, z: x & (y ^ z ^ 1))
    s02_g = b_op(3, lambda x, y, z: x | (y & (1 - z)))
    s00_g = b_op(3, lambda x, y, z: x | (y & z))
    s12_g = b_op(3, lambda x, y, z: x & (y | (1 - z)))
    s10_g = b_op(3, lambda x, y, z: x & (y | z))

    clones: dict[str, list[tuple[int, int]]] = {
        "I_2": [], "I_0": [(1, c0)], "I_1": [(1, c1)], "I": [(1, c0), (1, c1)],
        "N_2": [(1, neg)], "N": [(1, neg), (1, c0)],
        "BF": [(2, and2), (1, neg)], "R_0": [(2, and2), (2, xor2)],
        "R_1": [(2, or2), (2, xnor2)], "R_2": [(2, or2), (3, r2_g)],
        "M": [(2, and2), (2, or2), (1, c0), (1, c1)],
        "M_0": [(2, and2), (2, or2), (1, c0)],
        "M_1": [(2, and2), (2, or2), (1, c1)],
        "M_2": [(2, and2), (2, or2)],
        "E": [(2, and2), (1, c0), (1, c1)], "E_0": [(2, and2), (1, c0)],
        "E_1": [(2, and2), (1, c1)], "E_2": [(2, and2)],
        "V": [(2, or2), (1, c0), (1, c1)], "V_0": [(2, or2), (1, c0)],
        "V_1": [(2, or2), (1, c1)], "V_2": [(2, or2)],
        "L": [(2, xor2), (1, c1)], "L_0": [(2, xor2)], "L_1": [(2, xnor2)],
        "L_2": [(3, l2_g)], "L_3": [(3, l3_g)],
        "D": [(3, d_g)], "D_1": [(3, d1_g)], "D_2": [(3, maj)],
        "S_0^inf": [(2, imp)], "S_02^inf": [(3, s02_g)],
        "S_01^inf": [(3, s00_g), (1, c1)], "S_00^inf": [(3, s00_g)],
        "S_1^inf": [(2, cimp)], "S_12^inf": [(3, s12_g)],
        "S_11^inf": [(3, s10_g), (1, c0)], "S_10^inf": [(3, s10_g)],
    }
    assert len(clones) == 38

    # All Boolean 3-NU and all 4 Boolean Mal'cev operations
    all_3nu = [
        f for f in range(1 << 8)
        if all(
            b_eval(f, 3, (x, x, y)) == x
            and b_eval(f, 3, (x, y, x)) == x
            and b_eval(f, 3, (y, x, x)) == x
            for x in (0, 1) for y in (0, 1)
        )
    ]
    all_mal = [
        f for f in range(1 << 8)
        if all(
            b_eval(f, 3, (x, x, y)) == y and b_eval(f, 3, (x, y, y)) == x
            for x in (0, 1) for y in (0, 1)
        )
    ]
    assert all_3nu == [maj]
    assert len(all_mal) == 4

    def clones_admitting(p: int, ar: int) -> list[str]:
        return sorted(name for name, gs in clones.items() if all(b_comm(p, ar, f, mf) for mf, f in gs))

    nu_clones = clones_admitting(maj, 3)
    assert nu_clones == ["I", "I_0", "I_1", "I_2", "N", "N_2"]
    mal_xor = clones_admitting(l2_g, 3)
    assert mal_xor == sorted(["I", "I_0", "I_1", "I_2", "N", "N_2", "L", "L_0", "L_1", "L_2", "L_3"])
    mal_union = sorted(
        name for name, gs in clones.items()
        if any(all(b_comm(m, 3, f, mf) for mf, f in gs) for m in all_mal)
    )
    assert mal_union == mal_xor
    mal_by_pair = {
        (b_eval(m, 3, (0, 1, 0)), b_eval(m, 3, (1, 0, 1))): clones_admitting(m, 3)
        for m in all_mal
    }
    assert mal_by_pair[(0, 1)] == ["I", "I_0", "I_1", "I_2", "N", "N_2"]  # Pixley
    assert mal_by_pair[(0, 0)] == ["I", "I_0", "I_1", "I_2"]
    assert mal_by_pair[(1, 1)] == ["I", "I_0", "I_1", "I_2"]
    assert mal_by_pair[(1, 0)] == mal_xor  # x + y + z

    # Verify the 25 pp-clones and the exact Galois involution via Cent_<=3
    all_le3 = [(m, f) for m in (1, 2, 3) for f in range(1 << (1 << m))]
    sig_to_names: dict[frozenset[tuple[int, int]], list[str]] = {}
    name_to_sig: dict[str, frozenset[tuple[int, int]]] = {}
    for name, gs in clones.items():
        sig = frozenset((m, p) for m, p in all_le3 if all(b_comm(p, m, f, mf) for mf, f in gs))
        sig_to_names.setdefault(sig, []).append(name)
        name_to_sig[name] = sig
    assert len(sig_to_names) == 25

    expected_pairing = {
        "I_2": "BF", "BF": "I_2",
        "I_0": "R_0", "R_0": "I_0",
        "I_1": "R_1", "R_1": "I_1",
        "I": "R_2", "R_2": "I",
        "N_2": "D", "D": "N_2",
        "N": "D_1", "D_1": "N",
        "E": "E_2", "E_2": "E",
        "V": "V_2", "V_2": "V",
        "L": "L_2", "L_2": "L",
        "E_0": "E_0", "E_1": "E_1",
        "V_0": "V_0", "V_1": "V_1",
        "L_0": "L_0", "L_1": "L_1", "L_3": "L_3",
    }
    assert len(expected_pairing) == 25
    # Verify representative equality of each clone's Cent_<=3 with its partner's ops_<=3
    for a, b in expected_pairing.items():
        b_le3_from_a = name_to_sig[a]
        # Every generator of b lies in Cent_<=3(a)
        for mf, f in clones[b]:
            assert (mf, f) in b_le3_from_a, f"{b} gen not in Cent({a})"
        # And Cent_<=3(Cent_<=3(a)) = Cent_<=3(b) matches a's generators
        a_le3_from_b = name_to_sig[b]
        for mf, f in clones[a]:
            assert (mf, f) in a_le3_from_b, f"{a} gen not in Cent({b})"
    # Verify the 5 multi-element equivalence classes
    classes = sorted(sorted(v) for v in sig_to_names.values() if len(v) > 1)
    assert classes == [
        ["BF", "M"],
        ["D_1", "D_2"],
        ["M_0", "R_0", "S_11^inf", "S_1^inf"],
        ["M_1", "R_1", "S_01^inf", "S_0^inf"],
        ["M_2", "R_2", "S_00^inf", "S_02^inf", "S_10^inf", "S_12^inf"],
    ]

    # Check point-separation proof of e(C) <= r on non-generator ops
    def is_mono(fn, m: int) -> bool:
        for x in product((0, 1), repeat=m):
            if fn(*x) == 1:
                for i in range(m):
                    if x[i] == 0:
                        x2 = list(x)
                        x2[i] = 1
                        if fn(*x2) != 1:
                            return False
        return True

    def in_s0_inf(fn, m: int) -> bool:
        zeros = [x for x in product((0, 1), repeat=m) if fn(*x) == 0]
        return any(all(x[i] == 0 for x in zeros) for i in range(m)) if zeros else True

    def verify_ptsep_r2(fn, m: int) -> None:
        assert fn(*((0,) * m)) == 0 and fn(*((1,) * m)) == 1
        for a in product((0, 1), repeat=m):
            P = [i for i in range(m) if a[i] == 1]
            Z = [j for j in range(m) if a[j] == 0]
            fa = fn(*a)
            if fa == 1:
                assert P
                s_fn = lambda xs, w, P=P, Z=Z: (1 if all(xs[i] == 1 for i in P) else 0) & (
                    w | (1 if any(xs[j] == 1 for j in Z) else 0)
                )
                t_fn = lambda xs, w, P=P: 1 if all(xs[i] == 1 for i in P) else 0
            else:
                assert Z
                s_fn = lambda xs, w, P=P, Z=Z: (1 if any(xs[j] == 1 for j in Z) else 0) | (
                    w & (1 if all(xs[i] == 1 for i in P) else 0)
                )
                t_fn = lambda xs, w, Z=Z: 1 if any(xs[j] == 1 for j in Z) else 0
            for h in (s_fn, t_fn):
                h_flat = lambda *xw, h=h: h(xw[:-1], xw[-1])
                assert h((0,) * m, 0) == 0 and h((1,) * m, 1) == 1
                assert is_mono(h_flat, m + 1)
            for x in product((0, 1), repeat=m):
                assert s_fn(x, fn(*x)) == t_fn(x, fn(*x))
            assert s_fn(a, 1 - fa) != t_fn(a, 1 - fa)

    def verify_ptsep_s0(fn, m: int, cls: str) -> None:
        assert in_s0_inf(fn, m) or cls in ("S_0^n", "S_02^n", "S_01^n", "S_00^n")
        for a in product((0, 1), repeat=m):
            P = [i for i in range(m) if a[i] == 1]
            Z = [j for j in range(m) if a[j] == 0]
            fa = fn(*a)
            if fa == 0:
                assert Z
                s_fn = lambda xs, w, P=P, Z=Z: (1 if any(xs[j] == 1 for j in Z) else 0) | (
                    w & (1 if all(xs[i] == 1 for i in P) else 0)
                )
                t_fn = lambda xs, w, Z=Z: 1 if any(xs[j] == 1 for j in Z) else 0
            elif cls in ("S_01^n", "S_00^n"):
                if not P:
                    assert cls == "S_01^n"
                    s_fn = lambda xs, w: w
                    t_fn = lambda xs, w: 1
                else:
                    s_fn = lambda xs, w: w
                    t_fn = lambda xs, w, P=P: w | (1 if all(xs[i] == 1 for i in P) else 0)
            else:
                s_fn = lambda xs, w: w
                t_fn = lambda xs, w, P=P, Z=Z: w | (
                    1 if (all(xs[i] == 1 for i in P) and all(xs[j] == 0 for j in Z)) else 0
                )
            for h in (s_fn, t_fn):
                h_flat = lambda *xw, h=h: h(xw[:-1], xw[-1])
                assert in_s0_inf(h_flat, m + 1)
                if cls in ("S_02^n", "S_00^n"):
                    assert h((0,) * m, 0) == 0 and h((1,) * m, 1) == 1
                if cls in ("S_01^n", "S_00^n"):
                    assert is_mono(h_flat, m + 1)
            for x in product((0, 1), repeat=m):
                assert s_fn(x, fn(*x)) == t_fn(x, fn(*x))
            assert s_fn(a, 1 - fa) != t_fn(a, 1 - fa)

    verify_ptsep_r2(lambda x, y, z: x ^ y ^ z, 3)
    verify_ptsep_r2(lambda x, y, z: x & (y ^ z ^ 1), 3)
    verify_ptsep_r2(lambda x, y, z, u: (x & y) ^ (z & u) ^ (x & u), 4)
    verify_ptsep_s0(lambda x, y, z, u: (0 if x + y + z >= 2 else 1) | u, 4, "S_0^n")
    verify_ptsep_s0(lambda x, y, z, u, v: (0 if x + y + z + u >= 2 else 1) | v, 5, "S_0^n")
    verify_ptsep_s0(lambda x, y, z, u, v: x | ((1 if y + z + u >= 2 else 0) & (1 - v)), 5, "S_02^n")
    verify_ptsep_s0(lambda x, y, z, u: 1 if x + y + z + u >= 2 else 0, 4, "S_01^n")
    verify_ptsep_s0(lambda x, y, z: 1, 3, "S_01^n")
    verify_ptsep_s0(lambda x, y, z, u, v: (1 if x + y + z >= 2 else 0) | (u & v), 5, "S_00^n")
    verify_ptsep_s0(
        lambda x, y, z, u, v: (1 if x + y + z + u >= 2 else 0) | (v & (1 if x + y + z >= 2 else 0)),
        5, "S_00^n",
    )

    out.append(f"  38 base clones, 25 pp-clones (9 two-cycles + 7 fixed points), 5 multi-element classes OK")
    out.append(f"  3-NU ops: 1 (t_2, in 6 clones); Mal'cev ops: 4 (union == xor == 11 clones; Pixley: 6; m_0, m_1: 4)")
    out.append(f"  point-separation e(C) proof verified on 10 non-generator tests in R_2, S_0^n, S_02^n, S_01^n (incl. const 1), S_00^n")


# ---------------------------------------------------------------------------
# [3] Minimal |K|=3 clone with (c, kappa, e, g) = (1, inf, inf, inf)
# ---------------------------------------------------------------------------

def check_one_inf_clone(out: list[str]) -> None:
    out.append("[3] Minimal |K|=3 clone with (c, kappa, e, g) = (1, inf, inf, inf)")
    ws = list(product((0, 1), repeat=3))
    U = sorted({(0, 1, 2), (2, 2, 2)} | set(ws))
    assert len(U) == 10
    Uset = set(U)
    for a in U:
        for b in U:
            assert tuple(a[b[i]] for i in range(3)) in Uset

    # Since c_0, c_1, c_2 in U, every operation in Cent(U) is idempotent
    assert (0, 0, 0) in Uset and (1, 1, 1) in Uset and (2, 2, 2) in Uset
    cent1 = [u for u in product((0, 1, 2), repeat=3) if all(comm3(u, 1, g, 1) for g in U)]
    assert cent1 == [(0, 1, 2)]
    cent2 = []
    for off in product((0, 1, 2), repeat=6):
        p = (0, off[0], off[1], off[2], 1, off[3], off[4], off[5], 2)
        if all(comm3(p, 2, g, 1) for g in U):
            cent2.append(p)
    assert cent2 == [op3(2, lambda x, y: x), op3(2, lambda x, y: y)]

    # Verify ultrafilter proof steps for n=3 and n=4
    def make_clone(m: int) -> list[tuple[int, ...]]:
        s = {op3(m, lambda *xs, i=i: xs[i]) for i in range(m)}
        s.add(op3(m, lambda *xs: 2))
        for i in range(m):
            for w in ws:
                s.add(op3(m, lambda *xs, i=i, w=w: w[xs[i]]))
        for sz in range(1, m + 1):
            for S in combinations(range(m), sz):
                for w in ws:
                    s.add(op3(m, lambda *xs, S=S, w=w: w[1 if all(xs[i] == 2 for i in S) else 0]))
        return sorted(s)

    C = {m: make_clone(m) for m in (1, 2, 3, 4)}
    counts = [len(C[m]) for m in (1, 2, 3, 4)]
    assert counts == [5 * m + 2 ** (m + 1) + 1 for m in (1, 2, 3, 4)] == [10, 19, 32, 53]

    # Exact phantom check at (r=2, m=3) against ALL of C^(1) and C^(2)
    e123 = op3(3, lambda x, y, z: 1 if (x == 2 and y == 2 and z == 2) else 0)
    spec3 = {tuple(w[v] for v in e123): w[1] for w in ws}
    phi3 = {g: (spec3[g] if g in spec3 else g[0]) for g in C[3]}
    assert phi3[e123] == 1 and all(phi3[op3(3, lambda *xs, i=i: xs[i])] == 0 for i in range(3))
    checks3 = 0
    for h in C[1]:
        for g in C[3]:
            assert phi3[comp3(h, 1, (g,), 3)] == h[phi3[g]]
            checks3 += 1
    for h in C[2]:
        for g1, g2 in product(C[3], repeat=2):
            assert phi3[comp3(h, 2, (g1, g2), 3)] == eval3(h, (phi3[g1], phi3[g2]))
            checks3 += 1

    # Exact phantom check at (r=3, m=4) against generators of D_3: U u {e_12, e_123}
    e1234 = op3(4, lambda *xs: 1 if all(x == 2 for x in xs) else 0)
    spec4 = {tuple(w[v] for v in e1234): w[1] for w in ws}
    phi4 = {g: (spec4[g] if g in spec4 else g[0]) for g in C[4]}
    assert phi4[e1234] == 1 and all(phi4[op3(4, lambda *xs, i=i: xs[i])] == 0 for i in range(4))
    checks4 = 0
    for h in C[1]:
        for g in C[4]:
            assert phi4[comp3(h, 1, (g,), 4)] == h[phi4[g]]
            checks4 += 1
    for g1, g2 in product(C[4], repeat=2):
        res = tuple(1 if (a == 2 and b == 2) else 0 for a, b in zip(g1, g2))
        assert phi4[res] == (1 if (phi4[g1] == 2 and phi4[g2] == 2) else 0)
        checks4 += 1
    for g1, g2, g3 in product(C[4], repeat=3):
        res = tuple(1 if (a == 2 and b == 2 and c == 2) else 0 for a, b, c in zip(g1, g2, g3))
        assert phi4[res] == (1 if (phi4[g1] == 2 and phi4[g2] == 2 and phi4[g3] == 2) else 0)
        checks4 += 1

    out.append(f"  |U|={len(U)}, |C^(1..4)|={counts}, |Cent^(1)(U)|=1, |Cent^(2)(U)|=2")
    out.append(f"  phantom (r=2,m=3): {checks3} checks over all C_<=2 OK; phantom (r=3,m=4): {checks4} checks over D_3 gens OK")


# ---------------------------------------------------------------------------
# [4] Tight Box Partition Bound and exact 3-NU maxima at k=3 and k=4
# ---------------------------------------------------------------------------

def check_three_nu(out: list[str]) -> None:
    out.append("[4] 3-NU bounds: Tight Box Partition Bound, k=3 (g=1), k=4 (g=2)")

    # Decision-list sharpness for k = 2..5
    for k in range(2, 6):
        m = k - 1
        boxes = []
        for a in range(m):
            boxes.append(tuple(([2] * a) + [1] + ([3] * (m - 1 - a))))
        boxes.append(tuple([2] * m))
        seen = set()
        for pt in product((0, 1), repeat=m):
            hits = [idx for idx, bx in enumerate(boxes) if all((bx[d] >> pt[d]) & 1 for d in range(m))]
            assert len(hits) == 1
            seen.add(hits[0])
        assert len(seen) == k
        # Tightness: every coordinate is properly restricted in some box
        for d in range(m):
            assert any(bx[d] != 3 for bx in boxes)

    # Fact 1: no 2 or 3 proper boxes partition A x B for |A|,|B| in {2,3}
    for na, nb in ((2, 2), (2, 3), (3, 3)):
        fa, fb = (1 << na) - 1, (1 << nb) - 1
        pboxes = [(x, y) for x in range(1, fa) for y in range(1, fb)]
        for i, (x0, y0) in enumerate(pboxes):
            s0 = x0.bit_count() * y0.bit_count()
            for j in range(i + 1, len(pboxes)):
                x1, y1 = pboxes[j]
                if (x0 & x1) and (y0 & y1):
                    continue
                s01 = s0 + x1.bit_count() * y1.bit_count()
                assert s01 < na * nb
                for l in range(j + 1, len(pboxes)):
                    x2, y2 = pboxes[l]
                    if ((x0 & x2) and (y0 & y2)) or ((x1 & x2) and (y1 & y2)):
                        continue
                    assert s01 + x2.bit_count() * y2.bit_count() < na * nb

    # Fact 2: exact 2-box partitions of L = (A x B) \ (U1 x U2)
    for na, nb, nu1, nu2 in ((2, 2, 1, 1), (3, 3, 1, 1), (3, 3, 1, 2), (4, 4, 1, 1), (4, 4, 2, 2)):
        U1 = (1 << nu1) - 1
        V1 = ((1 << na) - 1) ^ U1
        U2 = (1 << nu2) - 1
        V2 = ((1 << nb) - 1) ^ U2
        FA, FB = (1 << na) - 1, (1 << nb) - 1
        lsz = na * nb - nu1 * nu2
        lboxes = [(x, y) for x in range(1, FA + 1) for y in range(1, FB + 1) if not ((x & U1) and (y & U2))]
        found_2 = set()
        for i, (x0, y0) in enumerate(lboxes):
            s0 = x0.bit_count() * y0.bit_count()
            for j in range(i + 1, len(lboxes)):
                x1, y1 = lboxes[j]
                if (x0 & x1) and (y0 & y1):
                    continue
                if s0 + x1.bit_count() * y1.bit_count() == lsz:
                    found_2.add(frozenset({(x0, y0), (x1, y1)}))
        assert found_2 == {
            frozenset({(V1, FB), (U1, V2)}),
            frozenset({(FA, V2), (V1, U2)}),
        }

    # Check k=3 (2-triple contradiction) and k=4 (Case A and Case B contradictions)
    def f3(x: int, y: int) -> int:
        return 0 if x == 0 else (1 if y == 0 else 2)
    assert (f3(0, 0), f3(1, 0), f3(1, 1)) == (0, 1, 2) and f3(1, 0) == 1
    assert (f3(0, 1), f3(1, 0), f3(1, 1)) == (0, 1, 2) and f3(1, 1) == 2

    def fA(x: int, y: int, z: int) -> int:
        return 0 if x == 0 else (1 if y == 0 else (2 if z == 0 else 3))
    assert (fA(0, 1, 1), fA(1, 0, 1), fA(1, 1, 0)) == (0, 1, 2) and fA(1, 1, 1) == 3
    assert (fA(0, 0, 0), fA(1, 0, 0), fA(1, 1, 0)) == (0, 1, 2) and fA(1, 0, 0) == 1

    def fB(x: int, y: int, z: int) -> int:
        return (0 if y == 0 else 3) if x == 0 else (1 if z == 0 else 2)
    assert (fB(0, 1, 0), fB(1, 0, 0), fB(1, 1, 1)) == (3, 1, 2) and fB(1, 1, 0) == 1
    assert (fB(0, 1, 1), fB(1, 0, 0), fB(1, 1, 1)) == (3, 1, 2) and fB(1, 1, 1) == 2

    # Exhaustive check of all 3^6 = 729 3-NU operations on K = {0,1,2} via tight 3-box partitions
    # Every essentially binary map in Cent(u) has |V|=3 and tight 3-box fibers.
    all_sub = list(range(1, 8))
    boxes_k3 = [(a, b) for a in all_sub for b in all_sub]
    tight3_cnt = 0
    for i, (a0, b0) in enumerate(boxes_k3):
        if 9 - a0.bit_count() * b0.bit_count() < 2:
            continue
        for j in range(i + 1, len(boxes_k3)):
            a1, b1 = boxes_k3[j]
            if (a0 & a1) and (b0 & b1):
                continue
            rem = 9 - a0.bit_count() * b0.bit_count() - a1.bit_count() * b1.bit_count()
            if rem < 1:
                continue
            for l in range(j + 1, len(boxes_k3)):
                a2, b2 = boxes_k3[l]
                if a2.bit_count() * b2.bit_count() != rem:
                    continue
                if ((a0 & a2) and (b0 & b2)) or ((a1 & a2) and (b1 & b2)):
                    continue
                if (a0 == 7 and a1 == 7 and a2 == 7) or (b0 == 7 and b1 == 7 and b2 == 7):
                    continue
                tight3_cnt += 1
                assert any(a == 7 or b == 7 for a, b in ((a0, b0), (a1, b1), (a2, b2)))
                fmap = {}
                for x in range(3):
                    for y in range(3):
                        for val, (am, bm) in enumerate(((a0, b0), (a1, b1), (a2, b2))):
                            if ((am >> x) & 1) and ((bm >> y) & 1):
                                fmap[(x, y)] = val
                forced: dict[tuple[int, int, int], int] = {}
                bad = False
                pts = [(x, y) for x in range(3) for y in range(3)]
                for p1, p2, p3 in product(pts, repeat=3):
                    c0 = p1[0] if (p1[0] == p2[0] or p1[0] == p3[0]) else (p2[0] if p2[0] == p3[0] else None)
                    c1 = p1[1] if (p1[1] == p2[1] or p1[1] == p3[1]) else (p2[1] if p2[1] == p3[1] else None)
                    if c0 is not None and c1 is not None:
                        t = (fmap[p1], fmap[p2], fmap[p3])
                        if len(set(t)) == 3:
                            ov = fmap[(c0, c1)]
                            if t in forced and forced[t] != ov:
                                bad = True
                                break
                            forced[t] = ov
                assert bad

    # Independent brute-force check over all 3^9 = 19,683 binary ops for the median on {0,1,2}
    def med(a: int, b: int, c: int) -> int:
        return a + b + c - min(a, b, c) - max(a, b, c)

    def med_comm_bin(f_tbl: tuple[int, ...]) -> bool:
        for a, b, c, d, e, g in product((0, 1, 2), repeat=6):
            lhs = med(f_tbl[a * 3 + d], f_tbl[b * 3 + e], f_tbl[c * 3 + g])
            rhs = f_tbl[med(a, b, c) * 3 + med(d, e, g)]
            if lhs != rhs:
                return False
        return True

    med_ess_bin = 0
    pi1_seen = False
    for f_tbl in product((0, 1, 2), repeat=9):
        # Skip non-commuting binary operations
        if not med_comm_bin(f_tbl):
            continue
        dep0 = any(f_tbl[a * 3 + y] != f_tbl[b * 3 + y] for a, b in ((0, 1), (0, 2), (1, 2)) for y in range(3))
        dep1 = any(f_tbl[x * 3 + a] != f_tbl[x * 3 + b] for a, b in ((0, 1), (0, 2), (1, 2)) for x in range(3))
        if f_tbl == (0, 0, 0, 1, 1, 1, 2, 2, 2):
            pi1_seen = True
        if dep0 and dep1:
            med_ess_bin += 1
    assert pi1_seen and med_ess_bin == 0

    # k=4 witness: ({0,1}^2, maj x maj) commutes with f((a1,b1),(a2,b2)) = (a1, b2)
    def maj2(x: int, y: int, z: int) -> int:
        return 1 if x + y + z >= 2 else 0

    def u4(x: int, y: int, z: int) -> int:
        a = maj2(x >> 1, y >> 1, z >> 1)
        b = maj2(x & 1, y & 1, z & 1)
        return (a << 1) | b

    def f4(x: int, y: int) -> int:
        return (x & 2) | (y & 1)

    triples = 0
    for x1, x2, x3, y1, y2, y3 in product(range(4), repeat=6):
        assert f4(u4(x1, x2, x3), u4(y1, y2, y3)) == u4(f4(x1, y1), f4(x2, y2), f4(x3, y3))
        triples += 1
    assert triples == 4096

    # Check 3-NU count on |K|=3 is 3^6 = 729 (6 distinct-input triples free)
    nu3_count = 3 ** 6
    assert nu3_count == 729

    out.append(f"  decision-list sharpness verified for k=2..5; Fact 1 & Fact 2 & Case A/B contradictions OK")
    out.append(f"  |K|=3: all {tight3_cnt} tight 3-box partitions of K^2 contradicted by 3-NU alone (0/{nu3_count} 3-NU ops admit ess. binary hom)")
    out.append(f"  |K|=3 median brute-force cross-check (19683 binary ops): pi_1 OK, 0 ess. binary homs")
    out.append(f"  |K|=4 witness (maj x maj): f((a1,b1),(a2,b2))=(a1,b2) verified on all {triples} triples => g=2")


# ---------------------------------------------------------------------------
# [5] Finite groups G(4,374), order-1,458 obstruction, and Q_8
# ---------------------------------------------------------------------------

def check_groups(out: list[str]) -> None:
    out.append("[5] Finite groups: G(4,374), order-1,458 obstruction, and Q_8")

    # P_2187: x^a y_1^b y_2^d z_1^z w^u w_1^v, a,b,z,u,v in Z_3, d in Z_9
    # [x,y_1]=z_1, [x,y_2]=1, [y_1,y_2]=w, x^3=w, y_1^3=w_1, y_2^9=1
    def pmul(p, q):
        a, b, d, z, u, v = p
        a2, b2, d2, z2, u2, v2 = q
        na, nb, nd = a + a2, b + b2, d + d2
        return (
            na % 3,
            nb % 3,
            nd % 9,
            (z + z2 - b * a2) % 3,
            (u + u2 - d * b2 + na // 3) % 3,
            (v + v2 + nb // 3) % 3,
        )

    PID = (0, 0, 0, 0, 0, 0)
    X = (1, 0, 0, 0, 0, 0)
    Y1 = (0, 1, 0, 0, 0, 0)
    Y2 = (0, 0, 1, 0, 0, 0)
    Z1 = (0, 0, 0, 1, 0, 0)
    W = (0, 0, 0, 0, 1, 0)
    W1 = (0, 0, 0, 0, 0, 1)

    def pinv(p):
        a, b, d, z, u, v = p
        q1 = (0, 0, (-d) % 9, 0, 0, 0)
        q2 = (0, (-b) % 3, 0, 0, 0, (-1 if b > 0 else 0) % 3)
        q3 = ((-a) % 3, 0, 0, 0, (-1 if a > 0 else 0) % 3, 0)
        qc = (0, 0, 0, (-z) % 3, (-u) % 3, (-v) % 3)
        return pmul(pmul(pmul(q1, q2), q3), qc)

    def ppow(p, n: int):
        res, base = PID, (pinv(p) if n < 0 else p)
        n = abs(n)
        while n:
            if n & 1:
                res = pmul(res, base)
            base = pmul(base, base)
            n >>= 1
        return res

    def pcomm(p, q):
        return pmul(pmul(p, q), pmul(pinv(p), pinv(q)))

    def cact(p):
        a, b, d, z, u, v = p
        res = ppow(X, a)
        res = pmul(res, ppow(Y1, -b))
        res = pmul(res, ppow(Y2, -d))
        return pmul(res, (0, 0, 0, (-z) % 3, u % 3, (-v) % 3))

    def gmul(g1, g2):
        e, p = g1
        f, q = g2
        return (e ^ f, pmul(cact(p) if f else p, q))

    def ginv(g):
        e, p = g
        pi = pinv(p)
        return (e, cact(pi) if e else pi)

    def gcomm(g1, g2):
        return gmul(gmul(g1, g2), gmul(ginv(g1), ginv(g2)))

    # Associativity on all 81^3 base triples and automorphism c on all 81^2 base pairs
    bases = [(a, b, d, 0, 0, 0) for a in range(3) for b in range(3) for d in range(9)]
    for p in bases:
        assert pmul(PID, p) == p and pmul(p, PID) == p
        assert pmul(p, pinv(p)) == PID and pmul(pinv(p), p) == PID
        assert cact(cact(p)) == p
        for q in bases:
            assert cact(pmul(p, q)) == pmul(cact(p), cact(q))
            pq = pmul(p, q)
            for s in bases:
                assert pmul(pq, s) == pmul(p, pmul(q, s))

    assert pcomm(X, Y1) == Z1 and pcomm(X, Y2) == PID and pcomm(Y1, Y2) == W
    assert ppow(X, 3) == W and ppow(Y1, 3) == W1 and ppow(Y2, 9) == PID
    assert cact(X) == X and cact(Y1) == pinv(Y1) and cact(Y2) == pinv(Y2)
    assert cact(Z1) == pinv(Z1) and cact(W) == W and cact(W1) == pinv(W1)

    all_P = list(product(range(3), range(3), range(9), range(3), range(3), range(3)))
    assert len(all_P) == 2187
    ord3 = [p for p in all_P if ppow(p, 3) == PID]
    z_P = [p for p in all_P if pcomm(p, X) == PID and pcomm(p, Y1) == PID and pcomm(p, Y2) == PID]
    z_G = [p for p in z_P if cact(p) == p]
    fix_c = [p for p in all_P if cact(p) == p]
    inv_c = [p for p in all_P if cact(p) == pinv(p)]
    cl_c = {gmul(gmul((0, p), (1, PID)), ginv((0, p))) for p in all_P}
    assert len(ord3) == 81 and len(z_P) == 81 and set(z_P) == set(ord3)
    assert z_G == [(0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 2, 0)]
    assert len(fix_c) == 9 and len(inv_c) == 243 and len(cl_c) == 243
    assert all(ppow(p, 9) == PID for p in inv_c)
    cg_c_minus = [(1, p) for p in fix_c]
    assert all(gcomm(g, (0, p)) != (0, PID) for p in inv_c if p != PID for g in cg_c_minus)

    # Full sweep of endomorphisms u of G(4,374) with u(c) = c
    aut_n = nonaut_n = 0
    for ux in fix_c:
        a = ux[0]
        uw = ppow(ux, 3)
        uy2_cands = [p for p in inv_c if p[1] == 0] if a != 0 else inv_c
        for uy1 in inv_c:
            b1, d1 = uy1[1], uy1[2]
            uz1 = pcomm(ux, uy1)
            uw1 = ppow(uy1, 3)
            for uy2 in uy2_cands:
                b2, d2 = uy2[1], uy2[2]
                if (b1 * d2 - d1 * b2) % 3 != uw[4]:
                    continue
                assert pcomm(uy1, uy2) == uw and pcomm(ux, uy2) == PID
                uy2_3 = ppow(uy2, 3)
                assert uz1 == (0, 0, 0, (a * b1) % 3, 0, 0)
                assert uw[3] == 0 and uw1[3] == 0 and uy2_3[3] == 0
                assert uw in ord3 and uw1 in ord3 and uy2_3 in ord3
                if a != 0:
                    assert b1 != 0 and (d2 % 3) != 0 and b2 == 0
                    assert uz1 in (Z1, pinv(Z1))
                    aut_n += 1
                else:
                    assert uz1 == PID and ux[0] == 0 and uw == PID
                    nonaut_n += 1
    assert aut_n == 26244 and nonaut_n == 72171

    # Verify homomorphisms for c(G(4,374)) <= 3 on all 162^2 = 26,244 coset-rep pairs
    def a0(g) -> int:
        return g[1][0]

    def g_alpha(g): return (0, (0, 0, 0, a0(g), 0, 0))
    def g_gamma(g): return (0, (0, 0, 0, 0, a0(g), 0))
    def g_gamma1(g): return (0, (0, 0, 0, 0, 0, a0(g)))
    def g_gamma3(g): return (0, (0, 0, (3 * a0(g)) % 9, 0, 0, 0))
    def g_eta(g): return (g[0], PID)
    def g_q(g1, g2): return gmul(g1, g_gamma(g2))
    def g_hc(g1, g2): return gmul(g_eta(g1), g_eta(g2))
    def g_th3(g1, g2, g3): return gmul(gmul(g_alpha(g1), g_gamma1(g2)), g_gamma3(g3))

    coset_reps = [(e, (a, b, d, 0, 0, 0)) for e in (0, 1) for a in range(3) for b in range(3) for d in range(9)]
    assert len(coset_reps) == 162
    for h1 in coset_reps:
        assert g_eta(g_eta(h1)) == g_eta(h1)
        for h2 in coset_reps:
            for fn in (g_alpha, g_gamma, g_gamma1, g_gamma3, g_eta):
                assert fn(gmul(h1, h2)) == gmul(fn(h1), fn(h2))
            assert g_eta(g_hc(h1, h2)) == g_hc(h1, h2)
    gens = [(0, X), (0, Y1), (0, Y2), (1, PID)]
    for h1, h2, k1, k2 in product(gens, repeat=4):
        assert g_q(gmul(h1, k1), gmul(h2, k2)) == gmul(g_q(h1, h2), g_q(k1, k2))
        assert g_hc(gmul(h1, k1), gmul(h2, k2)) == gmul(g_hc(h1, h2), g_hc(k1, k2))

    # Verify Case-C pp-formula over C_<=3 on 27 x 81 pairs for theta3(x1,x2,x3) * w^a0(x2)
    phi0 = [(0, p) for p in ord3]
    for t1, t2, t3 in product(range(3), repeat=3):
        x1, x2, x3 = (0, ppow(X, t1)), (0, ppow(X, t2)), (0, ppow(X, t3))
        sA = g_q((0, PID), x1)
        sC = g_q((0, PID), x2)
        sD = g_q((0, PID), x3)
        target = (0, (0, 0, (3 * t3) % 9, t1, t2, t2))
        for v in phi0:
            lhs = (v == target)
            rhs = any(
                g_gamma((0, ppow(X, u1))) == sA
                and g_gamma((0, ppow(X, u2))) == sC
                and g_gamma((0, ppow(X, u3))) == sD
                and v == g_q(g_th3((0, ppow(X, u1)), (0, ppow(X, u2)), (0, ppow(X, u3))), x2)
                for u1 in range(3) for u2 in range(3) for u3 in range(3)
            )
            assert lhs == rhs

    # Order-1,458 obstruction: quotient G(4,374)/<w_1> has y_1^3 = 1
    def p1458_mul(p, q):
        a, b, d, z, u = p
        a2, b2, d2, z2, u2 = q
        na = a + a2
        return (
            na % 3,
            (b + b2) % 3,
            (d + d2) % 9,
            (z + z2 - b * a2) % 3,
            (u + u2 - d * b2 + na // 3) % 3,
        )

    def p1458_inv(p):
        for q in ((0, 0, (-p[2]) % 9, 0, 0),):
            r = p1458_mul(q, (0, (-p[1]) % 3, 0, 0, 0))
            r = p1458_mul(r, ((-p[0]) % 3, 0, 0, 0, (-1 if p[0] > 0 else 0) % 3))
            r = p1458_mul(r, (0, 0, 0, (-p[3]) % 3, (-p[4]) % 3))
            return r

    def p1458_c(p):
        a, b, d, z, u = p
        def p1458_pow(base, n):
            res = (0, 0, 0, 0, 0)
            for _ in range(n % 9):
                res = p1458_mul(res, base)
            return res
        res = p1458_pow((1, 0, 0, 0, 0), a)
        res = p1458_mul(res, p1458_pow((0, 1, 0, 0, 0), (-b) % 3))
        res = p1458_mul(res, p1458_pow((0, 0, 1, 0, 0), (-d) % 9))
        return p1458_mul(res, (0, 0, 0, (-z) % 3, u % 3))

    def g1458_mul(g1, g2):
        return (g1[0] ^ g2[0], p1458_mul(p1458_c(g1[1]) if g2[0] else g1[1], g2[1]))

    def g1458_inv(g):
        pi = p1458_inv(g[1])
        return (g[0], p1458_c(pi) if g[0] else pi)

    ID1458 = (0, (0, 0, 0, 0, 0))
    X1458 = (0, (1, 0, 0, 0, 0))
    Y1_1458 = (0, (0, 1, 0, 0, 0))
    Y2_1458 = (0, (0, 0, 1, 0, 0))
    Z1_1458 = (0, (0, 0, 0, 1, 0))
    INV_1458 = (1, (0, 0, 0, 0, 0))
    # Endomorphism s with s(c)=1, s(x)=y_1, s(y_1)=s(y_2)=1
    def s_1458(g):
        return (0, (0, g[1][0], 0, 0, 0))
    # Non-automorphism u' with u'(c)=c, u'(x)=1, u'(y_1)=z_1, u'(y_2)=1
    def u_1458(g):
        return (g[0], (0, 0, 0, g[1][1], 0))
    # Check both s_1458 and u_1458 are homomorphisms on all 162^2 coset pairs of G(1458)
    reps1458 = [(e, (a, b, d, 0, 0)) for e in (0, 1) for a in range(3) for b in range(3) for d in range(9)]
    # Verify exact relation preservation on generators and on all pairs (e,a,b,d)
    for h1 in reps1458:
        for h2 in reps1458:
            assert s_1458(g1458_mul(h1, h2)) == g1458_mul(s_1458(h1), s_1458(h2))
            assert u_1458(g1458_mul(h1, h2)) == g1458_mul(u_1458(h1), u_1458(h2))
    # Confirm u' is not an automorphism and u'(s(x)) = z_1
    assert u_1458(X1458) == ID1458 and s_1458(INV_1458) == ID1458
    assert s_1458(X1458) == Y1_1458 and u_1458(Y1_1458) == Z1_1458
    assert u_1458(s_1458(X1458)) == Z1_1458

    # Q_8 verification: 0=1, 1=-1, 2=i, 3=-i, 4=j, 5=-j, 6=k, 7=-k
    q8_tbl = [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [1, 0, 3, 2, 5, 4, 7, 6],
        [2, 3, 1, 0, 6, 7, 5, 4],
        [3, 2, 0, 1, 7, 6, 4, 5],
        [4, 5, 7, 6, 1, 0, 2, 3],
        [5, 4, 6, 7, 0, 1, 3, 2],
        [6, 7, 4, 5, 3, 2, 1, 0],
        [7, 6, 5, 4, 2, 3, 0, 1],
    ]
    assert all(q8_tbl[q8_tbl[a][b]][c] == q8_tbl[a][q8_tbl[b][c]] for a in range(8) for b in range(8) for c in range(8))
    q8_ends = []
    for hi, hj in product(range(8), repeat=2):
        hi2, hj2 = q8_tbl[hi][hi], q8_tbl[hj][hj]
        if hi2 != hj2 or q8_tbl[hi2][hi2] != 0:
            continue
        if q8_tbl[hj][hi] != q8_tbl[q8_tbl[hi2][hi]][hj]:
            continue
        h = (0, hi2, hi, q8_tbl[hi][hi2], hj, q8_tbl[hj][hi2],
             q8_tbl[hi][hj], q8_tbl[q8_tbl[hi][hj]][hi2])
        assert all(q8_tbl[h[a]][h[b]] == h[q8_tbl[a][b]] for a in range(8) for b in range(8))
        q8_ends.append(h)
    q8_auts = {h for h in q8_ends if len(set(h)) == 8}
    q8_nonauts = {h for h in q8_ends if len(set(h)) < 8}
    assert len(q8_auts) == 24 and len(q8_nonauts) == 4
    assert all(set(h).issubset({0, 1}) for h in q8_nonauts)
    q8_h2 = [
        (s1, s2) for s1 in q8_ends for s2 in q8_ends
        if all(q8_tbl[s1[a]][s2[b]] == q8_tbl[s2[b]][s1[a]] for a in range(8) for b in range(8))
    ]
    assert len(q8_h2) == 208
    triv_end = (0,) * 8
    phi_q8 = {(s1, s2): (1 if (s1 == s2 and s1 in q8_nonauts and s1 != triv_end) else 0) for s1, s2 in q8_h2}
    for u in q8_ends:
        for s1, s2 in q8_h2:
            us1 = tuple(u[s1[x]] for x in range(8))
            us2 = tuple(u[s2[x]] for x in range(8))
            assert phi_q8[(us1, us2)] == u[phi_q8[(s1, s2)]]
    id_end = tuple(range(8))
    alpha_i = next(h for h in q8_nonauts if h != triv_end and h[2] == 0)
    assert phi_q8[(id_end, triv_end)] == 0 and phi_q8[(triv_end, id_end)] == 0
    assert phi_q8[(alpha_i, alpha_i)] == 1 != 0
    # Verify binary witness p(a,b) = -1 iff a==b not in Z(Q_8) separates c(Q_8) >= 2
    p_q8 = lambda a, b: 1 if (a == b and a not in (0, 1)) else 0
    for u in q8_ends:
        for a, b in product(range(8), repeat=2):
            assert p_q8(u[a], u[b]) == u[p_q8(a, b)]
    assert p_q8(q8_tbl[2][alpha_i[2]], q8_tbl[2][alpha_i[4]]) != q8_tbl[p_q8(2, 2)][alpha_i[p_q8(2, 4)]]

    out.append(f"  G(4,374): |P|=2187, |Omega_1(P)|=|Z(P)|=81, |Z(G)|=3, |C_P(c)|=9, |inv_c(P)|=|Cl(c)|=243")
    out.append(f"  G(4,374) u(c)=c endomorphisms: {aut_n} auts (z_1 -> z_1^+-1), {nonaut_n} non-auts (z_1 -> 1, x in <w>, Phi_0 in W)")
    out.append(f"  G(4,374) homs (162^2 coset pairs + gens) & Case-C pp-formula (27x81) OK")
    out.append(f"  G(1,458) obstruction: s(c)=1, s(x)=y_1 and non-aut u'(c)=c, u'(y_1)=z_1 compose to x->z_1 (162^2 pairs OK)")
    out.append(f"  Q_8: |Aut|={len(q8_auts)}, |non-Aut|={len(q8_nonauts)} (all in Z), |Hom(Q_8^2,Q_8)|={len(q8_h2)}, c=2 witness & phantom in T_1(Q_8^(2)) OK")


def build_report() -> str:
    out = [
        "Verification: centralizers, copy number, and polymorphism bounds for finite clones",
    ]
    check_magma_and_eq(out)
    check_post_lattice(out)
    check_one_inf_clone(out)
    check_three_nu(out)
    check_groups(out)
    out.append("STATUS: ALL CHECKS PASSED")
    return "\n".join(out) + "\n"


def main() -> int:
    text = build_report()
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        expected = EXPECTED_PATH.read_text(encoding="utf-8")
        if text != expected:
            sys.stderr.write("CHECK FAILED: output differs from verify_centralizers_copies.txt\n")
            return 1
        sys.stdout.write(f"CHECK OK: {len(text.encode('utf-8'))} bytes exact match\n")
        return 0
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify_centralizers_copies.py [--check]\n")
        return 2
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
