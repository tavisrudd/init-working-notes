#!/usr/bin/env python3
"""Deterministic verification script for Homotopy Types and Finite Choice
for Categories of Algebras.

Uses only the Python 3 standard library, runs single-threaded with zero
randomness, and checks finite algebraic witnesses, functorial strong
amalgamation constructions, small-category nerves, homology/pi_1, covering
sections, and combinatorial reduction steps.

Usage:
  python3 -B verify_homotopy_algebras.py            # print certificate to stdout
  python3 -B verify_homotopy_algebras.py --check    # compare byte-for-byte with verify_homotopy_algebras.txt
"""

from __future__ import annotations

import itertools
import sys
from collections import deque
from pathlib import Path
from typing import Dict, FrozenSet, List, Sequence, Set, Tuple


# ---------------------------------------------------------------------------
# Basic permutation, group, and linear-algebra helpers
# ---------------------------------------------------------------------------

def comp_p(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return a o b, i.e. x -> a[b[x]]."""
    return tuple(a[x] for x in b)


def gen_group(gens: Sequence[Tuple[int, ...]], deg: int) -> FrozenSet[Tuple[int, ...]]:
    e = tuple(range(deg))
    seen = {e}
    q = deque([e])
    while q:
        x = q.popleft()
        for g in gens:
            for y in (comp_p(x, g), comp_p(g, x)):
                if y not in seen:
                    seen.add(y)
                    q.append(y)
    return frozenset(seen)


def modp_rank(rows: List[List[int]], ncols: int, p: int) -> int:
    """Exact rank of a matrix over F_p by row reduction."""
    mat = [[x % p for x in r] for r in rows if any(x % p for x in r)]
    rank = 0
    nrows = len(mat)
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col], p - 2, p)
        prow = mat[rank]
        for c in range(col, ncols):
            prow[c] = (prow[c] * inv) % p
        for r in range(rank + 1, nrows):
            factor = mat[r][col]
            if factor != 0:
                row = mat[r]
                for c in range(col, ncols):
                    row[c] = (row[c] - factor * prow[c]) % p
        rank += 1
        if rank == nrows:
            break
    return rank


def smith_invariants(mat: List[List[int]], ncols: int) -> List[int]:
    """Return invariant factors of an integer matrix (0 repeated for free rank)."""
    m = len(mat)
    n = ncols
    A = [list(r) for r in mat]
    i = 0
    diag: List[int] = []
    while i < m and i < n:
        while True:
            best = None
            for r in range(i, m):
                for c in range(i, n):
                    v = abs(A[r][c])
                    if v > 0 and (best is None or v < best[0]):
                        best = (v, r, c)
            if best is None:
                return sorted(d for d in diag if d != 1) + [0] * (n - i)
            _, pr, pc = best
            A[i], A[pr] = A[pr], A[i]
            if pc != i:
                for r in range(m):
                    A[r][i], A[r][pc] = A[r][pc], A[r][i]
            if A[i][i] < 0:
                for c in range(i, n):
                    A[i][c] = -A[i][c]
            changed = False
            for r in range(i + 1, m):
                if A[r][i] != 0:
                    q = A[r][i] // A[i][i]
                    for c in range(i, n):
                        A[r][c] -= q * A[i][c]
                    if A[r][i] != 0:
                        changed = True
            for c in range(i + 1, n):
                if A[i][c] != 0:
                    q = A[i][c] // A[i][i]
                    for r in range(i, m):
                        A[r][c] -= q * A[r][i]
                    if A[i][c] != 0:
                        changed = True
            if changed:
                continue
            bad = None
            for r in range(i + 1, m):
                for c in range(i + 1, n):
                    if A[r][c] % A[i][i] != 0:
                        bad = r
                        break
                if bad is not None:
                    break
            if bad is not None:
                for c in range(i, n):
                    A[i][c] += A[bad][c]
                continue
            break
        if A[i][i] != 1:
            diag.append(A[i][i])
        i += 1
    return sorted(d for d in diag if d != 1) + [0] * (n - i)


class SmallCat:
    """Finite small category with hashable objects and morphisms (src, dst, label)."""

    def __init__(
        self,
        objects: Sequence,
        arrows: Sequence[Tuple],
        identities: Dict,
        comp: Dict[Tuple, Tuple],
    ) -> None:
        self.objects = list(objects)
        self.arrows = list(arrows)
        self.identities = dict(identities)
        self.comp = dict(comp)
        self._id_set = set(self.identities.values())

    def check_axioms(self) -> None:
        obj_set = set(self.objects)
        arr_set = set(self.arrows)
        for o in self.objects:
            e = self.identities[o]
            assert e in arr_set and e[0] == o and e[1] == o
        for f in self.arrows:
            assert f[0] in obj_set and f[1] in obj_set
            assert self.comp[(self.identities[f[1]], f)] == f
            assert self.comp[(f, self.identities[f[0]])] == f
        by_src: Dict = {o: [] for o in self.objects}
        for f in self.arrows:
            by_src[f[0]].append(f)
        for f in self.arrows:
            for g in by_src[f[1]]:
                gf = self.comp[(g, f)]
                assert gf in arr_set and gf[0] == f[0] and gf[1] == g[1]
                for h in by_src[g[1]]:
                    hg = self.comp[(h, g)]
                    assert self.comp[(h, gf)] == self.comp[(hg, f)]

    def nerve_betti_modp(self, p: int, max_dim: int = 2) -> Tuple[List[int], List[int]]:
        """Compute (nondegenerate simplex counts, Betti numbers over F_p) up to max_dim."""
        non_id = [f for f in self.arrows if f not in self._id_set]
        by_src: Dict = {o: [] for o in self.objects}
        for f in non_id:
            by_src[f[0]].append(f)
        simplices: List[List[Tuple]] = [list(self.objects)]
        if max_dim >= 1:
            simplices.append([(f,) for f in non_id])
        for d in range(2, max_dim + 2):
            prev = simplices[d - 1]
            cur = []
            for s in prev:
                end = s[-1][1]
                for g in by_src[end]:
                    cur.append(s + (g,))
            simplices.append(cur)

        idx = [{s: i for i, s in enumerate(simplices[d])} for d in range(len(simplices))]
        ranks = [0]
        for d in range(1, max_dim + 2):
            ncols = len(simplices[d])
            rows_dict: Dict[int, Dict[int, int]] = {}
            for col, s in enumerate(simplices[d]):
                if d == 1:
                    f = s[0]
                    r0 = idx[0][f[1]]
                    r1 = idx[0][f[0]]
                    if r0 != r1:
                        rows_dict.setdefault(r0, {})[col] = (
                            rows_dict.get(r0, {}).get(col, 0) + 1
                        ) % p
                        rows_dict.setdefault(r1, {})[col] = (
                            rows_dict.get(r1, {}).get(col, 0) - 1
                        ) % p
                else:
                    faces: List[Tuple[int, Tuple]] = [(1, s[1:])]
                    for i in range(1, d):
                        merged = self.comp[(s[i], s[i - 1])]
                        sign = 1 if i % 2 == 0 else -1
                        if merged not in self._id_set:
                            faces.append((sign, s[: i - 1] + (merged,) + s[i + 1 :]))
                    faces.append((1 if d % 2 == 0 else -1, s[:-1]))
                    for sign, face in faces:
                        r = idx[d - 1][face]
                        rd = rows_dict.setdefault(r, {})
                        rd[col] = (rd.get(col, 0) + sign) % p
            dense_rows = []
            for r in sorted(rows_dict):
                row = [0] * ncols
                for col_i, val in rows_dict[r].items():
                    if val % p:
                        row[col_i] = val % p
                if any(row):
                    dense_rows.append(row)
            ranks.append(modp_rank(dense_rows, ncols, p))

        counts = [len(simplices[d]) for d in range(max_dim + 1)]
        betti = [counts[d] - ranks[d] - ranks[d + 1] for d in range(max_dim + 1)]
        return counts, betti

    def pi1_abelianization_invariants(self) -> Tuple[int, List[int]]:
        """Check connectedness and compute H_1(Z) invariant factors via integer SNF."""
        if not self.objects:
            return 0, []
        root = self.objects[0]
        seen = {root}
        tree_arrows = set()
        adj: Dict = {o: [] for o in self.objects}
        for f in self.arrows:
            if f not in self._id_set:
                adj[f[0]].append(f)
                adj[f[1]].append(f)
        q = deque([root])
        while q:
            u = q.popleft()
            for f in adj[u]:
                v = f[1] if f[0] == u else f[0]
                if v not in seen:
                    seen.add(v)
                    tree_arrows.add(f)
                    q.append(v)
        assert len(seen) == len(self.objects), "category not connected"
        gens = [f for f in self.arrows if f not in self._id_set and f not in tree_arrows]
        g_idx = {f: i for i, f in enumerate(gens)}
        n = len(gens)
        if n == 0:
            return 1, []
        rels: Set[Tuple[int, ...]] = set()
        by_src: Dict = {o: [] for o in self.objects}
        for f in self.arrows:
            by_src[f[0]].append(f)
        for f in self.arrows:
            for g in by_src[f[1]]:
                gf = self.comp[(g, f)]
                row = [0] * n
                for arr, sgn in ((g, 1), (f, 1), (gf, -1)):
                    if arr in g_idx:
                        row[g_idx[arr]] += sgn
                if any(row):
                    rels.add(tuple(row))
        return 1, smith_invariants([list(r) for r in sorted(rels)], n)


def has_covering_section(
    cat: SmallCat, fiber_size: int, action: Dict[Tuple, Tuple[int, ...]]
) -> bool:
    """Exact BFS search for a section of a covering functor cat^op -> FinSet.

    For f: src -> dst, restriction along f maps fibre(dst) to fibre(src) via action[f].
    """
    adj: Dict = {o: [] for o in cat.objects}
    for f in cat.arrows:
        src, dst = f[0], f[1]
        perm = action[f]
        inv = [0] * fiber_size
        for k, v in enumerate(perm):
            inv[v] = k
        adj[dst].append((src, perm))
        adj[src].append((dst, tuple(inv)))

    unvisited = set(cat.objects)
    while unvisited:
        root = min(unvisited, key=str)
        comp_ok = False
        visited_comp: Set = set()
        for start in range(fiber_size):
            assign = {root: start}
            q = deque([root])
            ok = True
            while q and ok:
                u = q.popleft()
                for v, mp in adj[u]:
                    expected = mp[assign[u]]
                    if v in assign:
                        if assign[v] != expected:
                            ok = False
                            break
                    else:
                        assign[v] = expected
                        q.append(v)
            visited_comp |= set(assign)
            if ok:
                comp_ok = True
                break
        if not comp_ok:
            return False
        unvisited -= visited_comp
    return True


# ---------------------------------------------------------------------------
# 1. Constant-free strict test theory T_{f,d}: piecewise coproduct witness
# ---------------------------------------------------------------------------

def check_fd_theory() -> List[str]:
    out = ["[1] Constant-free theory T_{f,d} (d(x,x,y)=x, d(f(x),x,y)=y)"]
    M2 = (0, 1)
    M3 = (2, 3, 4)

    def f(x: int) -> int:
        return (1 - x) if x in M2 else (2 + ((x - 2 + 1) % 3))

    def d_M2(a: int, b: int, c: int) -> int:
        return a if a == b else c

    def d_M3_alt(a: int, b: int, c: int) -> int:
        # Non-discriminator model: (2, 3, 4) has a != b and a != f(b) = 4.
        return 2 if (a, b, c) == (2, 3, 4) else (a if a == b else c)

    for X, dX in ((M2, d_M2), (M3, d_M3_alt)):
        for x in X:
            assert f(x) != x
            for y in X:
                assert dX(x, x, y) == x
                assert dX(f(x), x, y) == y

    # Global discriminator fails to embed M3_alt; piecewise coproduct embeds both.
    def d_global(a: int, b: int, c: int) -> int:
        return a if a == b else c

    global_embeds_M3 = all(
        d_global(a, b, c) == d_M3_alt(a, b, c)
        for a in M3 for b in M3 for c in M3
    )
    assert not global_embeds_M3

    # Piecewise coproduct keeps d_R on R^3, d_S on S^3, discriminator on mixed triples.
    U = M2 + M3

    def d_coprod(a: int, b: int, c: int) -> int:
        if a in M2 and b in M2 and c in M2:
            return d_M2(a, b, c)
        if a in M3 and b in M3 and c in M3:
            return d_M3_alt(a, b, c)
        return a if a == b else c

    for x in U:
        assert f(x) != x
        for y in U:
            assert d_coprod(x, x, y) == x
            assert d_coprod(f(x), x, y) == y
    assert all(d_coprod(a, b, c) == d_M2(a, b, c) for a in M2 for b in M2 for c in M2)
    assert all(d_coprod(a, b, c) == d_M3_alt(a, b, c) for a in M3 for b in M3 for c in M3)
    out.append(
        "  M2, M3' valid; global discriminator embeds M3'? False "
        f"(d_M3'(2,3,4)={d_M3_alt(2,3,4)} != {d_global(2,3,4)}); "
        "piecewise coproduct valid & embeds both: True"
    )
    return out


# ---------------------------------------------------------------------------
# 2. Idem and CentralIdem bijections for finite nonzero rings
# ---------------------------------------------------------------------------

def check_idem_bijections() -> List[str]:
    out = ["[2] Idem bijection for finite nonzero commutative rings (and Z/n-algebras)"]

    # R = Z/4, S = Z/4 x F_2, unique unital map f(r) = (r, r mod 2).
    def r_add(a, b):
        return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2)

    def r_mul(a, b):
        return ((a[0] * b[0]) % 4, (a[1] * b[1]) % 2)

    S = [(i, j) for i in range(4) for j in range(2)]
    idems = [e for e in S if r_mul(e, e) == e]
    assert len(idems) == 4
    valid_phi = 0
    for e in idems:
        ome = r_add((1, 1), (-e[0] % 4, -e[1] % 2))

        def phi(r1: int, r2: int, e=e, ome=ome):
            return r_add(r_mul((r1, r1 % 2), e), r_mul((r2, r2 % 2), ome))

        assert phi(1, 1) == (1, 1) and phi(1, 0) == e
        assert all(phi(r, r) == (r, r % 2) for r in range(4))
        for r1, r2, s1, s2 in itertools.product(range(4), repeat=4):
            assert phi((r1 + s1) % 4, (r2 + s2) % 4) == r_add(phi(r1, r2), phi(s1, s2))
            assert phi((r1 * s1) % 4, (r2 * s2) % 4) == r_mul(phi(r1, r2), phi(s1, s2))
        valid_phi += 1
    assert valid_phi == len(idems) == 4
    out.append(f"  R=Z/4 -> S=Z/4 x F_2: |Idem(S)|={len(idems)} == valid phi ({valid_phi})")

    # Non-functoriality sanity check for central idempotents on noncommutative rings:
    # e=(1,0) is central in F_2 x F_2, yet its image diag(1,0) is not central in M_2(F_2).
    def m_mul(A, B):
        return (
            (A[0] & B[0]) ^ (A[1] & B[2]),
            (A[0] & B[1]) ^ (A[1] & B[3]),
            (A[2] & B[0]) ^ (A[3] & B[2]),
            (A[2] & B[1]) ^ (A[3] & B[3]),
        )

    e_img = (1, 0, 0, 0)
    witness = (0, 1, 0, 0)
    assert m_mul(e_img, e_img) == e_img
    assert m_mul(e_img, witness) != m_mul(witness, e_img)
    out.append("  noncomm check: diag(1,0) from F_2 x F_2 -> M_2(F_2) is non-central (CentralIdem not functorial)")
    return out


# ---------------------------------------------------------------------------
# 3. Finite lattice helpers, non-Ore / contraction, and functorial SAP
# ---------------------------------------------------------------------------

class Lat:
    def __init__(self, name: str, n: int, edges: Sequence[Tuple[int, int]]) -> None:
        self.name = name
        self.elems = list(range(n))
        le = {(i, i) for i in self.elems} | set(edges)
        ch = True
        while ch:
            ch = False
            for a, b in list(le):
                for c, d in list(le):
                    if b == c and (a, d) not in le:
                        le.add((a, d))
                        ch = True
        self.le = frozenset(le)
        for a, b in self.le:
            assert a == b or (b, a) not in self.le
        self.join: Dict[Tuple[int, int], int] = {}
        self.meet: Dict[Tuple[int, int], int] = {}
        for a in self.elems:
            for b in self.elems:
                ub = [u for u in self.elems if (a, u) in self.le and (b, u) in self.le]
                lub = [u for u in ub if all((u, v) in self.le for v in ub)]
                assert len(lub) == 1
                self.join[(a, b)] = lub[0]
                lb = [l for l in self.elems if (l, a) in self.le and (l, b) in self.le]
                glb = [l for l in lb if all((v, l) in self.le for v in lb)]
                assert len(glb) == 1
                self.meet[(a, b)] = glb[0]
        self.bot = next(x for x in self.elems if all((x, y) in self.le for y in self.elems))
        self.top = next(x for x in self.elems if all((y, x) in self.le for y in self.elems))


def lat_embs(A: Lat, B: Lat, bounded: bool = False) -> List[Tuple[int, ...]]:
    res = []
    for f in itertools.permutations(B.elems, len(A.elems)):
        if bounded and (f[A.bot] != B.bot or f[A.top] != B.top):
            continue
        if all(
            f[A.join[(x, y)]] == B.join[(f[x], f[y])]
            and f[A.meet[(x, y)]] == B.meet[(f[x], f[y])]
            for x in A.elems
            for y in A.elems
        ):
            res.append(f)
    return res


def mk_meet(n: int, edges: Sequence[Tuple[int, int]]) -> Dict[Tuple[int, int], int]:
    le = {(i, i) for i in range(n)} | set(edges)
    ch = True
    while ch:
        ch = False
        for a, b in list(le):
            for c, d in list(le):
                if b == c and (a, d) not in le:
                    le.add((a, d))
                    ch = True
    mt = {}
    for a in range(n):
        for b in range(n):
            lb = [l for l in range(n) if (l, a) in le and (l, b) in le]
            glb = [l for l in lb if all((v, l) in le for v in lb)]
            assert len(glb) == 1
            mt[(a, b)] = glb[0]
    return mt


def check_lat_non_ore_and_contraction() -> List[str]:
    out = ["[3] Non-reversed FinLat/FinSLat non-Ore, FinBLat split, and L -> L + top"]
    C1 = Lat("C1", 1, [])
    C2 = Lat("C2", 2, [(0, 1)])
    C3 = Lat("C3", 3, [(0, 1), (1, 2)])
    C2x2 = Lat("C2x2", 4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    N5 = Lat("N5", 5, [(0, 1), (1, 2), (2, 4), (0, 3), (3, 4)])
    M3 = Lat("M3", 5, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4)])

    embs_1_2 = lat_embs(C1, C2, bounded=False)
    assert len(embs_1_2) == 2
    assert lat_embs(C1, C2, bounded=True) == []
    assert lat_embs(C2, C1, bounded=True) == []
    for L in (C2, C3, C2x2, N5, M3):
        assert len(lat_embs(C2, L, bounded=True)) == 1
    out.append(
        f"  |Hom_Lat(C1,C2)|={len(embs_1_2)} (disjoint images => Ore fails); "
        "FinBLat^{emb}: Hom(C1,C2)=Hom(C2,C1)=[] (disconnected); C2 initial in FinBLat^{!=0,emb} (5/5)"
    )

    def add_top(L: Lat) -> Lat:
        t = len(L.elems)
        edges = list(L.le) + [(x, t) for x in L.elems]
        return Lat(L.name + "+", t + 1, edges)

    for B, Bp in ((C3, N5), (C2x2, C2x2), (C2, M3)):
        Bt, Bpt = add_top(B), add_top(Bp)
        tb, tbp = len(B.elems), len(Bp.elems)
        for g in lat_embs(B, Bp, bounded=False):
            gt = g + (tbp,)
            assert gt in lat_embs(Bt, Bpt, bounded=False)
            assert all(gt[x] == g[x] for x in B.elems)
            assert gt[tb] == tbp

    # Meet-semilattice V-fork -> C2 x C2 under L -> L + top
    mtVt = mk_meet(4, [(0, 1), (0, 2), (0, 3), (1, 3), (2, 3)])
    mtWt = mk_meet(5, [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)])
    gt = (0, 1, 2, 4)
    assert all(gt[mtVt[(x, y)]] == mtWt[(gt[x], gt[y])] for x in range(4) for y in range(4))
    out.append("  contraction L -> L + top natural on FinLat (C3->N5, Aut(C2x2), C2->M3) and FinSLat (V->C2x2): OK")
    return out


# ---------------------------------------------------------------------------
# 4. 3-ring non-amalgamation (commutative, noncommutative, rng, semiring)
# ---------------------------------------------------------------------------

def check_ring_obstruction() -> List[str]:
    out = ["[4] Three-ring AP obstruction (comm, noncomm, non-unital rng, unital semiring)"]
    for n in (2, 3, 4):
        def make_mul(dim: int, table: Dict[Tuple[int, int], int]):
            def mul(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
                res = [0] * dim
                for i, ai in enumerate(a):
                    if not ai:
                        continue
                    for j, bj in enumerate(b):
                        if not bj:
                            continue
                        if i == 0:
                            res[j] = (res[j] + ai * bj) % n
                        elif j == 0:
                            res[i] = (res[i] + ai * bj) % n
                        elif (i, j) in table:
                            k = table[(i, j)]
                            res[k] = (res[k] + ai * bj) % n
                return tuple(res)
            return mul

        mB = make_mul(4, {(1, 3): 2, (3, 1): 2})
        mC = make_mul(5, {(2, 3): 4, (3, 2): 4})

        if n == 2:
            def add(a, b):
                return tuple((x + y) % n for x, y in zip(a, b))

            for dim, mul in ((4, mB), (5, mC)):
                elems = list(itertools.product((0, 1), repeat=dim))
                e0 = (1,) + (0,) * (dim - 1)
                for a in elems:
                    assert mul(e0, a) == a and mul(a, e0) == a
                    for b in elems:
                        assert mul(a, b) == mul(b, a)
                        for c in elems[:4]:
                            assert mul(mul(a, b), c) == mul(a, mul(b, c))
                            assert mul(a, add(b, c)) == add(mul(a, b), mul(a, c))

        for dim, mul in ((4, mB), (5, mC)):
            bs = [tuple(1 if k == i else 0 for k in range(dim)) for i in range(dim)]
            for i in range(dim):
                assert mul(bs[0], bs[i]) == bs[i] and mul(bs[i], bs[0]) == bs[i]
                for j in range(dim):
                    assert mul(bs[i], bs[j]) == mul(bs[j], bs[i])
                    for k in range(dim):
                        assert mul(mul(bs[i], bs[j]), bs[k]) == mul(bs[i], mul(bs[j], bs[k]))

        eB = [tuple(1 if k == i else 0 for k in range(4)) for i in range(4)]
        eC = [tuple(1 if k == i else 0 for k in range(5)) for i in range(5)]
        # Noncommutative chain uses only u*x = y in B, x*v = 0 and y*v = z != 0 in C.
        assert mB(eB[3], eB[1]) == eB[2]
        assert mC(eC[1], eC[3]) == (0,) * 5
        assert mC(eC[2], eC[3]) == eC[4] and eC[4] != (0,) * 5
        # Non-unital rng subalgebras A0=span{x,y}, B0=span{x,y,u}, C0=span{x,y,v,z} are closed.
        for i in range(1, 4):
            for j in range(1, 4):
                assert mB(eB[i], eB[j])[0] == 0
        for i in range(1, 5):
            for j in range(1, 5):
                assert mC(eC[i], eC[j])[0] == 0
        # Semiring check: all basis-product structure constants lie in {0, 1} (no negation).
        for i in range(4):
            for j in range(4):
                assert all(c in (0, 1) for c in mB(eB[i], eB[j]))
        for i in range(5):
            for j in range(5):
                assert all(c in (0, 1) for c in mC(eC[i], eC[j]))
        out.append(
            f"  n={n}: |A|={n**3}, |B|={n**4}, |C|={n**5} (rng {n**2},{n**3},{n**4}); "
            "z = yv = (ux)v = u(xv) = u*0 = 0 (no commutativity or negation): OK"
        )
    return out


# ---------------------------------------------------------------------------
# 5. FinLat / FinBLat functorial SAP (BFS closure) and FinSLat / FinBSLat
# ---------------------------------------------------------------------------

def lat_amalgam_bfs(
    A: Lat, B: Lat, C: Lat, fB: Tuple[int, ...], fC: Tuple[int, ...], bounded: bool = False
) -> Tuple[Lat, Dict[int, int], Dict[int, int], List[FrozenSet]]:
    """Build F(B, C) (or F_b(B, C)) by BFS closure of principal ideals."""
    c_to_a = {fC[a]: a for a in A.elems}
    P = [("B", b) for b in B.elems] + [("C", c) for c in C.elems if c not in c_to_a]

    def inB(b: int):
        return ("B", b)

    def inC(c: int):
        return ("B", fB[c_to_a[c]]) if c in c_to_a else ("C", c)

    le0: Set[Tuple[Tuple, Tuple]] = set()
    for x, y in B.le:
        le0.add((inB(x), inB(y)))
    for x, y in C.le:
        le0.add((inC(x), inC(y)))
    ch = True
    while ch:
        ch = False
        for u, v in list(le0):
            for w, z in list(le0):
                if v == w and (u, z) not in le0:
                    le0.add((u, z))
                    ch = True
    for u, v in le0:
        assert u == v or (v, u) not in le0
    down = {p: frozenset(q for q in P if (q, p) in le0) for p in P}
    b_inv = {inB(b): b for b in B.elems}
    c_inv = {inC(c): c for c in C.elems}

    def close(S: Set[Tuple]) -> FrozenSet[Tuple]:
        cur = set(S)
        changed = True
        while changed:
            changed = False
            for p in list(cur):
                if not down[p].issubset(cur):
                    cur |= down[p]
                    changed = True
            bs = [b_inv[p] for p in cur if p in b_inv]
            for x in bs:
                for y in bs:
                    j = inB(B.join[(x, y)])
                    if j not in cur:
                        cur.add(j)
                        changed = True
            cs = [c_inv[p] for p in cur if p in c_inv]
            for x in cs:
                for y in cs:
                    j = inC(C.join[(x, y)])
                    if j not in cur:
                        cur.add(j)
                        changed = True
        return frozenset(cur)

    base = [down[p] for p in P]
    for d in base:
        assert close(set(d)) == d
    seen: Set[FrozenSet[Tuple]] = set(base)
    if not bounded:
        seen.add(frozenset())
    q = deque(seen)
    while q:
        I = q.popleft()
        for d in base:
            if not d.issubset(I):
                J = close(set(I) | set(d))
                if J not in seen:
                    seen.add(J)
                    q.append(J)
    F_list = sorted(seen, key=lambda s: (len(s), sorted(s)))
    idx = {s: i for i, s in enumerate(F_list)}
    leF = [(i, j) for i, si in enumerate(F_list) for j, sj in enumerate(F_list) if si.issubset(sj)]
    L = Lat(f"F({B.name},{C.name})", len(F_list), leF)
    jB = {b: idx[down[inB(b)]] for b in B.elems}
    jC = {c: idx[down[inC(c)]] for c in C.elems}
    for x in B.elems:
        for y in B.elems:
            assert jB[B.join[(x, y)]] == L.join[(jB[x], jB[y])]
            assert jB[B.meet[(x, y)]] == L.meet[(jB[x], jB[y])]
    for x in C.elems:
        for y in C.elems:
            assert jC[C.join[(x, y)]] == L.join[(jC[x], jC[y])]
            assert jC[C.meet[(x, y)]] == L.meet[(jC[x], jC[y])]
    for a in A.elems:
        assert jB[fB[a]] == jC[fC[a]]
    assert set(jB.values()) & set(jC.values()) == {jB[fB[a]] for a in A.elems}
    if bounded:
        assert jB[B.bot] == L.bot and jB[B.top] == L.top
        assert jC[C.bot] == L.bot and jC[C.top] == L.top
        assert L.bot != L.top
    return L, jB, jC, F_list


def build_psi(
    A: Lat,
    B: Lat,
    Bp: Lat,
    C: Lat,
    fB: Tuple[int, ...],
    fBp: Tuple[int, ...],
    fC: Tuple[int, ...],
    g: Tuple[int, ...],
    FB: List[FrozenSet],
    FBp: List[FrozenSet],
) -> Tuple[int, ...]:
    c_to_a = {fC[a]: a for a in A.elems}
    Pp = [("B", b) for b in Bp.elems] + [("C", c) for c in C.elems if c not in c_to_a]
    inBp = lambda b: ("B", b)
    inC = lambda c: ("B", fBp[c_to_a[c]]) if c in c_to_a else ("C", c)
    le0 = {(inBp(x), inBp(y)) for x, y in Bp.le} | {(inC(x), inC(y)) for x, y in C.le}
    ch = True
    while ch:
        ch = False
        for u, v in list(le0):
            for w, z in list(le0):
                if v == w and (u, z) not in le0:
                    le0.add((u, z))
                    ch = True
    down_p = {p: frozenset(q for q in Pp if (q, p) in le0) for p in Pp}
    fp_idx = {s: i for i, s in enumerate(FBp)}
    psi = []
    for I in FB:
        img = {(("B", g[x]) if tag == "B" else ("C", x)) for tag, x in I}
        cl = frozenset().union(*(down_p[p] for p in img)) if img else frozenset()
        # Verify bar_g^{-1}(psi_g(I)) == I (covering all 4 element-pair cases).
        pre = {("B", b) for b in B.elems if ("B", g[b]) in cl} | {
            ("C", c) for c in C.elems if c not in c_to_a and ("C", c) in cl
        }
        assert pre == I
        assert cl in fp_idx
        psi.append(fp_idx[cl])
    return tuple(psi)


def check_lat_and_slat_sap() -> List[str]:
    out = ["[5] FinLat, FinBLat, FinSLat, and FinBSLat functorial SAP"]
    C1 = Lat("C1", 1, [])
    C2 = Lat("C2", 2, [(0, 1)])
    C3 = Lat("C3", 3, [(0, 1), (1, 2)])
    C2x2 = Lat("C2x2", 4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    N5 = Lat("N5", 5, [(0, 1), (1, 2), (2, 4), (0, 3), (3, 4)])
    M3 = Lat("M3", 5, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4)])
    D5_top = Lat("C2x2+top", 5, [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)])
    D5_bot = Lat("bot+C2x2", 5, [(0, 1), (1, 2), (1, 3), (2, 4), (3, 4)])

    _, _, _, F1 = lat_amalgam_bfs(C1, C2x2, C3, (1,), (1,), bounded=False)
    _, _, _, F2 = lat_amalgam_bfs(C3, N5, M3, (0, 1, 4), (0, 1, 4), bounded=True)
    _, _, _, Fa = lat_amalgam_bfs(C2, D5_bot, D5_top, (0, 4), (0, 4), bounded=True)

    # Preimage check including Case 4 (p in b\a, q in c\a).
    fA_id, fC_id = (0, 1, 2, 3), (1, 2, 3, 4)
    LB, jB, jCB, FB = lat_amalgam_bfs(C2x2, C2x2, D5_bot, fA_id, fC_id, bounded=False)
    LBp, jBp, jCBp, FBp = lat_amalgam_bfs(C2x2, D5_top, D5_bot, fA_id, fC_id, bounded=False)
    psi_d = build_psi(C2x2, C2x2, D5_top, D5_bot, fA_id, fA_id, fC_id, fA_id, FB, FBp)
    assert len(set(psi_d)) == len(psi_d)
    assert all(psi_d[LB.join[(x, y)]] == LBp.join[(psi_d[x], psi_d[y])] for x in LB.elems for y in LB.elems)
    assert all(psi_d[LB.meet[(x, y)]] == LBp.meet[(psi_d[x], psi_d[y])] for x in LB.elems for y in LB.elems)
    assert all(psi_d[jB[b]] == jBp[b] for b in C2x2.elems)
    assert all(psi_d[jCB[c]] == jCBp[c] for c in D5_bot.elems)

    # Bounded A=C2, B=C3 -> B'=N5 (all 3 embeddings), C=C3.
    f_c3, f_n5 = (0, 2), (0, 4)
    L_b, _, _, F_b = lat_amalgam_bfs(C2, C3, C3, f_c3, f_c3, bounded=True)
    L_bp, _, _, F_bp = lat_amalgam_bfs(C2, N5, C3, f_n5, f_c3, bounded=True)
    gs_c3_n5 = [g for g in lat_embs(C3, N5, bounded=True) if g[0] == 0 and g[2] == 4]
    assert len(gs_c3_n5) == 3
    for g in gs_c3_n5:
        psi = build_psi(C2, C3, N5, C3, f_c3, f_n5, f_c3, g, F_b, F_bp)
        assert len(set(psi)) == len(psi)
        assert all(psi[L_b.join[(x, y)]] == L_bp.join[(psi[x], psi[y])] for x in L_b.elems for y in L_b.elems)
        assert all(psi[L_b.meet[(x, y)]] == L_bp.meet[(psi[x], psi[y])] for x in L_b.elems for y in L_b.elems)

    # Automorphism functoriality on A=C2, B=B'=C2x2, C=N5 (bounded).
    f_22 = (0, 3)
    L_aut, _, _, F_aut = lat_amalgam_bfs(C2, C2x2, N5, f_22, f_n5, bounded=True)
    auts = [g for g in lat_embs(C2x2, C2x2, bounded=True) if g[0] == 0 and g[3] == 3]
    psi_aut = {g: build_psi(C2, C2x2, C2x2, N5, f_22, f_22, f_n5, g, F_aut, F_aut) for g in auts}
    assert len(auts) == 2 and psi_aut[(0, 1, 2, 3)] == tuple(L_aut.elems)
    for g1, p1 in psi_aut.items():
        for g2, p2 in psi_aut.items():
            g21 = tuple(g2[g1[x]] for x in C2x2.elems)
            assert tuple(p2[p1[x]] for x in L_aut.elems) == psi_aut[g21]

    # Composition C2 -> C3 -> N5 over A=C2 with C=C3 (bounded).
    f_c2 = (0, 1)
    L0, _, _, F0 = lat_amalgam_bfs(C2, C2, C3, f_c2, f_c3, bounded=True)
    g1, g2 = (0, 2), (0, 1, 4)
    g21 = tuple(g2[g1[x]] for x in C2.elems)
    p1 = build_psi(C2, C2, C3, C3, f_c2, f_c3, f_c3, g1, F0, F_b)
    p2 = build_psi(C2, C3, N5, C3, f_c3, f_n5, f_c3, g2, F_b, F_bp)
    p21 = build_psi(C2, C2, N5, C3, f_c2, f_n5, f_c3, g21, F0, F_bp)
    assert tuple(p2[p1[x]] for x in L0.elems) == p21

    out.append(
        f"  FinLat/FinBLat: |F(C2x2,C3/C1)|={len(F1)}, |F_b(N5,M3/C3)|={len(F2)}, "
        f"|F_b(bot+C2x2,C2x2+top/C2)|={len(Fa)}"
    )
    out.append(
        f"  preimage (incl. Case 4) & functoriality: C2x2->C2x2+top ({len(FB)}->{len(FBp)}), "
        f"C3->N5 ({len(F_b)}->{len(F_bp)}, 3 embs), Aut(C2x2) (2 maps), C2->C3->N5: OK"
    )

    # FinSLat pushout on non-topped A = V-fork, B = bot+V, B' = bot+C2x2, C = C2x2.
    mtA = mk_meet(3, [(0, 1), (0, 2)])
    mtB = mk_meet(4, [(0, 1), (1, 2), (1, 3)])
    mtBp = mk_meet(5, [(0, 1), (1, 2), (1, 3), (2, 4), (3, 4)])
    mtC = mk_meet(4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    fA_B, fA_Bp, fA_C = (1, 2, 3), (1, 2, 3), (0, 1, 2)

    def filters(n: int, mt: Dict[Tuple[int, int], int], bounded: bool = False) -> List[Tuple[int, ...]]:
        res = []
        for phi in itertools.product((0, 1), repeat=n):
            if bounded and (phi[0] != 0 or phi[n - 1] != 1):
                continue
            if all(phi[mt[(x, y)]] == (phi[x] & phi[y]) for x in range(n) for y in range(n)):
                res.append(phi)
        return res

    def build_pushout(nB, mtB_, fB_, nC, mtC_, fC_, kA, bounded=False):
        pB = filters(nB, mtB_, bounded=bounded)
        pC = filters(nC, mtC_, bounded=bounded)
        pairs = [(pb, pc) for pb in pB for pc in pC if all(pb[fB_[a]] == pc[fC_[a]] for a in range(kA))]
        evB = [tuple(pb[b] for pb, _ in pairs) for b in range(nB)]
        evC = [tuple(pc[c] for _, pc in pairs) for c in range(nC)]
        assert len(set(evB)) == nB and len(set(evC)) == nC
        assert set(evB) & set(evC) == {evB[fB_[a]] for a in range(kA)}
        elems = set(evB) | set(evC)
        q = deque(elems)
        while q:
            u = q.popleft()
            for v in list(elems):
                w = tuple(a & b for a, b in zip(u, v))
                if w not in elems:
                    elems.add(w)
                    q.append(w)
        return sorted(elems), evB, evC, pairs

    el1, evB1, evC1, pairs1 = build_pushout(4, mtB, fA_B, 4, mtC, fA_C, 3)
    el2, _, _, pairs2 = build_pushout(5, mtBp, fA_Bp, 4, mtC, fA_C, 3)
    for tgt_n, tgt_mt in ((3, mk_meet(3, [(0, 1), (1, 2)])), (3, mtA)):
        hBs = [h for h in itertools.product(range(tgt_n), repeat=4)
               if all(h[mtB[(x, y)]] == tgt_mt[(h[x], h[y])] for x in range(4) for y in range(4))]
        hCs = [h for h in itertools.product(range(tgt_n), repeat=4)
               if all(h[mtC[(x, y)]] == tgt_mt[(h[x], h[y])] for x in range(4) for y in range(4))]
        for hB in hBs:
            for hC in hCs:
                if not all(hB[fA_B[a]] == hC[fA_C[a]] for a in range(3)):
                    continue
                ext = {evB1[b]: hB[b] for b in range(4)}
                for c in range(4):
                    ext[evC1[c]] = hC[c]
                ch = True
                while ch:
                    ch = False
                    for u in list(ext):
                        for v in list(ext):
                            w = tuple(a & b for a, b in zip(u, v))
                            val = tgt_mt[(ext[u], ext[v])]
                            if w in ext:
                                assert ext[w] == val
                            else:
                                ext[w] = val
                                ch = True
                assert len(ext) == len(el1)
    assert {(pb[:4], pc) for pb, pc in pairs2} == set(pairs1)

    # Bounded meet-semilattice check: A = C2, B = C2 x C2 (0..3), C = C3 (0..2), bounded homs.
    mtC3 = mk_meet(3, [(0, 1), (1, 2)])
    mt22 = mk_meet(4, [(0, 1), (0, 2), (1, 3), (2, 3)])
    elb, evBb, evCb, pb1 = build_pushout(4, mt22, (0, 3), 3, mtC3, (0, 2), 2, bounded=True)
    assert evBb[0] == (0,) * len(pb1) and evBb[3] == (1,) * len(pb1)
    assert evCb[0] == (0,) * len(pb1) and evCb[2] == (1,) * len(pb1)
    out.append(
        f"  FinSLat A=V-fork, B=bot+V -> B'=bot+C2x2, C=C2x2: |push|={len(el1)}->{len(el2)}, "
        "univ_prop(C3,V)=OK, SAP=True, inj=True"
    )
    out.append(
        f"  FinBSLat A=C2, B=C2x2, C=C3: |pairs|={len(pb1)}, |push|={len(elb)}, SAP=True"
    )
    return out


# ---------------------------------------------------------------------------
# 6. FinGrp SAP on R_B x R_C x A_0
# ---------------------------------------------------------------------------

def check_fingrp_sap() -> List[str]:
    out = ["[6] FinGrp^{emb} strong amalgamation on R_B x R_C x A_0"]

    def test_span(label: str, B, idB, C, idC, A_list, iso_map) -> str:
        def rtrans(G, idG, sub_list):
            reps = [idG]
            cov = set(sub_list)
            for g in G:
                if g not in cov:
                    reps.append(g)
                    for a in sub_list:
                        cov.add(comp_p(a, g))
            assert len(cov) == len(G) and len(reps) * len(sub_list) == len(G)
            dec = {}
            for ri, r in enumerate(reps):
                for ai, a in enumerate(sub_list):
                    p = comp_p(a, r)
                    assert p not in dec
                    dec[p] = (ai, ri)
            return reps, dec

        A_C = [iso_map[a] for a in A_list]
        RB, decB = rtrans(B, idB, A_list)
        RC, decC = rtrans(C, idC, A_C)
        X = [(rb, rc, ai) for rb in range(len(RB)) for rc in range(len(RC)) for ai in range(len(A_list))]
        xidx = {p: i for i, p in enumerate(X)}
        mB = {
            b: tuple(
                xidx[(decB[comp_p(b, comp_p(A_list[ai], RB[rb]))][1], rc,
                      decB[comp_p(b, comp_p(A_list[ai], RB[rb]))][0])]
                for rb, rc, ai in X
            )
            for b in B
        }
        mC = {
            c: tuple(
                xidx[(rb, decC[comp_p(c, comp_p(A_C[ai], RC[rc]))][1],
                      decC[comp_p(c, comp_p(A_C[ai], RC[rc]))][0])]
                for rb, rc, ai in X
            )
            for c in C
        }
        assert len(set(mB.values())) == len(B) and len(set(mC.values())) == len(C)
        assert all(mB[comp_p(x, y)] == comp_p(mB[x], mB[y]) for x in B for y in B)
        assert all(mC[comp_p(x, y)] == comp_p(mC[x], mC[y]) for x in C for y in C)
        assert all(mB[a] == mC[iso_map[a]] for a in A_list)
        assert set(mB.values()) & set(mC.values()) == {mB[a] for a in A_list}
        return f"  {label}: |X|={len(X)}, faithful, hom, agree, SAP=True"

    S3 = sorted(itertools.permutations(range(3)))
    id3 = (0, 1, 2)
    S4 = sorted(itertools.permutations(range(4)))
    id4 = (0, 1, 2, 3)
    D4 = sorted(gen_group([(1, 2, 3, 0), (1, 0, 3, 2)], 4))
    A4 = sorted(
        p for p in itertools.permutations(range(4))
        if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0
    )
    r6, s6 = (1, 2, 3, 4, 5, 0), (0, 5, 4, 3, 2, 1)
    D6 = sorted(gen_group([r6, s6], 6))
    id6 = (0, 1, 2, 3, 4, 5)
    r2 = comp_p(r6, r6)
    S3_in_S4 = sorted(p for p in S4 if p[3] == 3)
    S3_in_D6 = sorted(gen_group([r2, s6], 6))
    iso_s3: Dict[Tuple[int, ...], Tuple[int, ...]] = {id4: id6}
    q = deque([id4])
    while q:
        u = q.popleft()
        for ga, gb in (((1, 2, 0, 3), r2), ((1, 0, 2, 3), s6)):
            v, w = comp_p(u, ga), comp_p(iso_s3[u], gb)
            if v in iso_s3:
                assert iso_s3[v] == w
            else:
                iso_s3[v] = w
                q.append(v)
    assert set(iso_s3.values()) == set(S3_in_D6)

    out.append(test_span("S_3 -> S_4, D_6", S4, id4, D6, id6, S3_in_S4, iso_s3))
    out.append(test_span(
        "Z/2 -> S_3, D_4",
        S3, id3, D4, id4,
        [id3, (1, 0, 2)], {id3: id4, (1, 0, 2): (1, 0, 3, 2)},
    ))
    c3a, c3s = (1, 2, 0, 3), (1, 2, 0)
    out.append(test_span(
        "Z/3 -> A_4, S_3",
        A4, id4, S3, id3,
        [id4, c3a, comp_p(c3a, c3a)],
        {id4: id3, c3a: c3s, comp_p(c3a, c3a): comp_p(c3s, c3s)},
    ))
    return out


# ---------------------------------------------------------------------------
# 7. FinFields_p J_k sieves, non-Ore circle, and Universal Automorphism Lemma
# ---------------------------------------------------------------------------

def check_fields_circle_aut() -> List[str]:
    out = ["[7] FinFields_p J_k truncations, non-Ore circle, and Universal Automorphism Lemma"]
    cases = [
        (2, [2, 4]),
        (2, [2, 4, 8]),
        (2, [2, 4, 6]),
        (2, [2, 4, 12]),
        (3, [3, 6]),
        (3, [3, 9]),
        (5, [5, 10]),
    ]
    for k, objs in cases:
        s_objs = list(objs)
        ids = {m: (m, m, 0) for m in s_objs}
        arrows = [(m, n, r) for m in s_objs for n in s_objs if m % n == 0 for r in range(n)]
        comp = {}
        for f in arrows:
            m, n, s = f
            for g in arrows:
                if g[0] == n:
                    _, l, r = g
                    comp[(g, f)] = (m, l, (r + s) % l)
        cat = SmallCat(s_objs, arrows, ids, comp)
        cat.check_axioms()
        for m in s_objs:
            for g in range(k):
                hits = [r for r in range(k) if m % k == 0 and (0 + r) % k == g]
                assert hits == [g]
        conn, ab_inv = cat.pi1_abelianization_invariants()
        assert conn == 1 and ab_inv == [k]
        other_p = 3 if k == 2 else 2
        counts, betti_k = cat.nerve_betti_modp(k, max_dim=2)
        _, betti_o = cat.nerve_betti_modp(other_p, max_dim=2)
        assert betti_k == [1, 1, 1] and betti_o == [1, 0, 0]
        action = {f: tuple((i + f[2]) % k for i in range(k)) for f in cat.arrows}
        assert not has_covering_section(cat, k, action)
        out.append(
            f"  J_{k} objs={objs}: nondeg={counts}, H_*(F_{k})={betti_k}, "
            f"H_*(F_{other_p})={betti_o}, H_1_inv={ab_inv}, C_{k}_section=False"
        )

    # 4-object circle nerve from two disjoint sieves on one object.
    c_objs = ["1f", "1g", "2a", "2b"]
    c_ids = {o: (o, o, "id") for o in c_objs}
    c_arrows = list(c_ids.values()) + [
        ("1f", "2a", 0), ("1f", "2b", 0),
        ("1g", "2a", 0), ("1g", "2b", 0),
    ]
    c_comp = {}
    for f in c_arrows:
        for g in c_arrows:
            if g[0] == f[1]:
                c_comp[(g, f)] = g if f[0] == f[1] else f
    ccat = SmallCat(c_objs, c_arrows, c_ids, c_comp)
    ccat.check_axioms()
    cc_counts, cc_b2 = ccat.nerve_betti_modp(2, max_dim=2)
    cc_conn, cc_ab = ccat.pi1_abelianization_invariants()
    assert cc_conn == 1 and cc_ab == [0] and cc_b2 == [1, 1, 0]
    cc_act = {f: (0, 1) for f in c_arrows}
    cc_act[("1g", "2b", 0)] = (1, 0)
    assert not has_covering_section(ccat, 2, cc_act)
    out.append(f"  non-Ore 4-object circle: nondeg={cc_counts}, H_*(F_2)={cc_b2}, H_1_inv={cc_ab}, C_2_section=False")

    # Universal Automorphism Lemma truncation on FinSet_{>=1}^{inj,op} <= 3, a=2, H=Z/2.
    u_objs = [(2, (0, 1)), (3, (0, 1)), (3, (0, 2)), (3, (1, 2))]
    u_ids = {o: (o, o, tuple(range(o[0]))) for o in u_objs}
    u_arrows = []
    for c, S in u_objs:
        for cp, Sp in u_objs:
            if cp < c:
                continue
            for f in itertools.permutations(range(cp), c):
                if tuple(sorted(f[i] for i in S)) == Sp:
                    u_arrows.append(((cp, Sp), (c, S), f))
    u_comp = {}
    for f1 in u_arrows:
        src1, dst1, m1 = f1
        for f2 in u_arrows:
            src2, dst2, m2 = f2
            if dst2 == src1:
                u_comp[(f1, f2)] = (src2, dst1, tuple(m2[m1[i]] for i in range(len(m1))))
    ucat = SmallCat(u_objs, u_arrows, u_ids, u_comp)
    ucat.check_axioms()
    u_counts, u_b2 = ucat.nerve_betti_modp(2, max_dim=2)
    _, u_b3 = ucat.nerve_betti_modp(3, max_dim=2)
    u_conn, u_ab = ucat.pi1_abelianization_invariants()
    assert u_conn == 1 and u_ab == [2] and u_b2 == [1, 1, 1] and u_b3 == [1, 0, 0]
    u_act = {f: ((0, 1) if f[2][f[1][1][0]] < f[2][f[1][1][1]] else (1, 0)) for f in u_arrows}
    assert not has_covering_section(ucat, 2, u_act)
    out.append(
        f"  UnivAut (FinSet^{{inj,op}}<=3, a=2, H=Z/2): nondeg={u_counts}, "
        f"H_*(F_2)={u_b2}, H_*(F_3)={u_b3}, H_1_inv={u_ab}, C_2_section=False"
    )
    return out


# ---------------------------------------------------------------------------
# 8. Cantor-space Case A (d=3) and exhaustive matrix reduction (|E|=2,3,4)
# ---------------------------------------------------------------------------

def check_cantor_reduction() -> List[str]:
    out = ["[8] Cantor-space partition bijection (Case A, d=3) and matrix reduction (|E|=2,3,4)"]

    def apply_map(mp: Dict[str, Set[str]], S: Set[str]) -> Set[str]:
        res: Set[str] = set()
        for tok in S:
            res |= mp[tok]
        return res

    h1 = {"r0": {"r0", "u0"}, "u0": {"y1"}, "x1": {"z1"}, "x2": {"x2"}, "x3": {"x3"}}
    h2 = {"r0": {"r0"}, "u0": {"u0"}, "y1": {"y2"}, "z1": {"y1", "z1"}, "x2": {"z2"}, "x3": {"x3"}}
    h3 = {"r0": {"r0"}, "u0": {"u0"}, "y1": {"y1"}, "z1": {"z1"}, "y2": {"y3"}, "z2": {"y2", "z2"}, "x3": {"z3"}}
    h_comp = {k: apply_map(h3, apply_map(h2, v)) for k, v in h1.items()}
    assert h_comp["r0"] == {"r0", "u0"}
    assert h_comp["u0"] == {"y3"}
    assert h_comp["x1"] == {"y1", "z1"}
    assert h_comp["x2"] == {"y2", "z2"}
    assert h_comp["x3"] == {"z3"}
    all_imgs = list(h_comp.values())
    assert sum(len(s) for s in all_imgs) == len(set().union(*all_imgs)) == 8

    def preimage(atoms_t: Set[str]) -> Set[str]:
        return {k for k, v in h_comp.items() if v.issubset(atoms_t)}

    hinv_v = [
        preimage({"r0", "u0"}),
        preimage({"y1", "z1"}),
        preimage({"y2", "z2"}),
        preimage({"y3", "z3"}),
    ]
    assert hinv_v == [{"r0"}, {"x1"}, {"x2"}, {"u0", "x3"}]
    g_hits = {"r0": {0}, "u0": {3}, "x1": {1}, "x2": {2}, "x3": {0, 3}}
    init_atoms = [{"r0", "u0"}, {"x1"}, {"x2"}, {"x3"}]

    def count_off(hits_of_atom: List[Set[int]]) -> int:
        return sum(1 for a in range(4) for b in hits_of_atom[a] if a != b)

    n_before = count_off([set().union(*(g_hits[t] for t in s)) for s in init_atoms])
    n_after = count_off([set().union(*(g_hits[t] for t in s)) for s in hinv_v])
    assert n_before == 2 and n_after == 1
    out.append(f"  Case A symbolic bijection (d=3): N(g)={n_before} -> N(g')={n_after}, OK")

    for k in (2, 3, 4):
        valid = 0
        max_steps = 0
        for bits in range(1 << (k * k)):
            M = [[(bits >> (a * k + b)) & 1 for b in range(k)] for a in range(k)]
            if not all(any(M[a]) for a in range(k)):
                continue
            if not all(any(M[a][b] for a in range(k)) for b in range(k)):
                continue
            valid += 1
            steps = 0
            while True:
                off = [(a, b) for a in range(k) for b in range(k) if a != b and M[a][b] == 1]
                if not off:
                    break
                a_hit = next(((a, b) for a, b in off if sum(M[a]) >= 2), None)
                if a_hit is not None:
                    a, b = a_hit
                    M[a][b] = 0
                    M[b][b] = 1
                    assert all(any(M[r]) for r in range(k))
                    assert all(any(M[r][c] for r in range(k)) for c in range(k))
                    steps += 1
                    continue
                cur = off[0][0]
                path = [cur]
                pos = {cur: 0}
                while True:
                    assert M[cur][cur] == 0
                    nxt = next(e for e in range(k) if e != cur and M[e][cur] == 1)
                    if nxt in pos:
                        cyc = path[pos[nxt]:]
                        assert len(cyc) >= 2
                        for e in cyc:
                            M[e] = [1 if b == e else 0 for b in range(k)]
                        steps += 1
                        break
                    pos[nxt] = len(path)
                    path.append(nxt)
                    cur = nxt
            max_steps = max(max_steps, steps)
        out.append(f"  |E|={k}: all {valid} valid matrices reduce to identity (max_steps={max_steps}), OK")
    return out


def generate_report() -> str:
    sections = [
        check_fd_theory(),
        check_idem_bijections(),
        check_lat_non_ore_and_contraction(),
        check_ring_obstruction(),
        check_lat_and_slat_sap(),
        check_fingrp_sap(),
        check_fields_circle_aut(),
        check_cantor_reduction(),
    ]
    lines = ["Deterministic verification output (pure Python stdlib, zero randomness)"]
    for sec in sections:
        lines.extend(sec)
    lines.append("ALL_CHECKS_PASSED")
    return "\n".join(lines) + "\n"


def main(argv: List[str]) -> int:
    out_path = Path(__file__).resolve().with_name("verify_homotopy_algebras.txt")
    text = generate_report()
    if "--check" in argv:
        existing = out_path.read_text(encoding="utf-8")
        if existing != text:
            print("MISMATCH against verify_homotopy_algebras.txt", file=sys.stderr)
            return 1
        print("CHECK OK: regenerated output matches verify_homotopy_algebras.txt byte-for-byte.")
        return 0
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
