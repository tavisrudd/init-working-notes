#!/usr/bin/env python3
"""
Verification script for vertex-supported switching polynomials.

Checks:
1. Rank-3 crystallographic & root-system examples (A3, B3, C3 in root lattice, G2 x A1)
   and non-Weyl crystallographic counterexamples (A(7,1), CH8_1, CH8_2, B3+diags).
2. Exhaustive over all w in R^3 single-vector vertex-supported extensions of
   A2 x A1, B2 x A1, G2 x A1, A3, B3, C3 (using difference-of-same-sign-vertices filter).
3. Partition-Simplex family S(P) for all partitions P of d+1 for d=2 (3 partitions),
   d=4 (7 partitions), and selected partitions for d=6, checking exact support size,
   exact zonotope vertex count via deletion-contraction of T_{M(S)}(2,0), and the
   closed formula prod(p_t + 1)! - 2 prod(p_t)!.
4. Exhaustive graphic-realization verification for all 2-connected graphs on n=4, 5
   vertices and all 2-connected (C_4, K_4 - e)-free graphs on n=6 vertices.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd


def poly_F(S):
    """Exact expansion of F_S(X) = prod_{v in S} (1 - X^v)."""
    d = len(S[0])
    poly = {(0,) * d: 1}
    for v in S:
        new_poly = defaultdict(int)
        for k, c in poly.items():
            new_poly[k] += c
            kv = tuple(k[i] + v[i] for i in range(d))
            new_poly[kv] -= c
        poly = {k: c for k, c in new_poly.items() if c != 0}
    return poly


def count_zonotope_vertices(S):
    """Exact count of |Vert(Z(S))| = T_{M(S)}(2, 0) via hyperplane deletion-contraction."""
    vecs = [tuple(Fraction(x) for x in v) for v in S]

    def project_out(v, vs):
        idx = next(i for i, x in enumerate(v) if x != 0)
        pv = v[idx]
        res = []
        for u in vs:
            f = u[idx] / pv
            w = tuple(u[j] - f * v[j] for j in range(len(v)) if j != idx)
            res.append(w)
        return res

    def num_regions(vs):
        uniq = []
        for v in vs:
            if all(x == 0 for x in v):
                continue
            idx = next(i for i, x in enumerate(v) if x != 0)
            nv = tuple(x / v[idx] for x in v)
            if nv not in uniq:
                uniq.append(nv)
        if not uniq:
            return 1
        v = uniq[0]
        rest = uniq[1:]
        return num_regions(rest) + num_regions(project_out(v, rest))

    return num_regions(vecs)


def canon_ray(v):
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    v = tuple(x // g for x in v)
    for x in v:
        if x != 0:
            return v if x > 0 else tuple(-y for y in v)
    return v


def check_set(label, S, expected_ok=None, expected_verts=None):
    p = poly_F(S)
    nv = count_zonotope_vertices(S)
    max_c = max(abs(c) for c in p.values())
    ok = (len(p) == nv and max_c == 1)
    if expected_ok is not None:
        assert ok == expected_ok, f"Mismatch for {label}: ok={ok} != {expected_ok}"
    if expected_verts is not None:
        assert nv == expected_verts, f"Mismatch for {label}: nv={nv} != {expected_verts}"
    print(f"  {label:28s}: d={len(S[0])}, m={len(S):2d}, |supp|={len(p):5d}, |Vert|={nv:5d}, max|c|={max_c}, vertex_supp={ok}")


def build_SP(part):
    d = sum(part) - 1
    u = [tuple(1 if r == c else 0 for c in range(d)) for r in range(d)] + [(-1,) * d]
    S = list(u)
    idx = 0
    for p in part:
        block = list(range(idx, idx + p))
        for a in range(len(block)):
            for b in range(a + 1, len(block)):
                ii, jj = block[a], block[b]
                S.append(tuple(u[ii][t] - u[jj][t] for t in range(d)))
        idx += p
    return S


def formula_SP(part):
    p1 = 1
    p0 = 1
    for p in part:
        p1 *= factorial(p + 1)
        p0 *= factorial(p)
    return p1 - 2 * p0


def check_all_single_extensions_R(name, S0):
    """Exhaustive over ALL w in R^d: any w with cancellation must equal p - q for two same-sign vertices."""
    d = len(S0[0])
    p0 = poly_F(S0)
    pos = [k for k, c in p0.items() if c == 1]
    neg = [k for k, c in p0.items() if c == -1]
    cands = set()
    for group in (pos, neg):
        for i in range(len(group)):
            p = group[i]
            for j in range(i + 1, len(group)):
                q = group[j]
                w = tuple(p[t] - q[t] for t in range(d))
                for x in w:
                    if x != 0:
                        if x < 0:
                            w = tuple(-y for y in w)
                        break
                cands.add(w)
    rays0 = {canon_ray(v) for v in S0}
    hits = []
    for w in sorted(cands):
        if canon_ray(w) in rays0:
            continue
        new_p = defaultdict(int)
        for k, c in p0.items():
            new_p[k] += c
            new_p[tuple(k[t] + w[t] for t in range(d))] -= c
        new_p = {k: c for k, c in new_p.items() if c != 0}
        if max(abs(c) for c in new_p.values()) > 1:
            continue
        nv = count_zonotope_vertices(S0 + [w])
        if len(new_p) == nv:
            hits.append((w, nv))
    print(f"  {name:12s} (|V0|={len(p0):2d}, {len(cands):3d} diff-cands): {len(hits)} hits -> {hits}")
    return hits


def check_graphic():
    def ao(edges):
        ed = list(set((min(u, v), max(u, v)) for u, v in edges if u != v))
        if not ed:
            return 1
        u, v = ed[0]
        rest = ed[1:]
        contracted = [(u if a == v else a, u if b == v else b) for a, b in rest]
        return ao(rest) + ao(contracted)

    def is_2conn(n, adj):
        for drop in range(n):
            start = 0 if drop != 0 else 1
            vis = 1 << start
            st = [start]
            while st:
                u = st.pop()
                nb = adj[u] & ~(1 << drop) & ~vis
                while nb:
                    lsb = nb & -nb
                    v = lsb.bit_length() - 1
                    vis |= lsb
                    st.append(v)
                    nb ^= lsb
            if bin(vis).count("1") != n - 1:
                return False
        return True

    def has_forb4(n, adj):
        for a, b, c, d in combinations(range(n), 4):
            m = (1 << a) | (1 << b) | (1 << c) | (1 << d)
            e = sum(bin(adj[x] & m).count("1") for x in (a, b, c, d)) // 2
            if e == 5:
                return True
            if e == 4 and [bin(adj[x] & m).count("1") for x in (a, b, c, d)] == [2, 2, 2, 2]:
                return True
        return False

    for n in (4, 5, 6):
        all_edges = list(combinations(range(n), 2))
        found = set()
        tested = 0
        for mask in range(1, 1 << len(all_edges)):
            adj = [0] * n
            edges = []
            for i, (u, v) in enumerate(all_edges):
                if (mask >> i) & 1:
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
                    edges.append((u, v))
            if any(bin(adj[i]).count("1") < 2 for i in range(n)):
                continue
            if n == 6 and has_forb4(n, adj):
                continue
            if not is_2conn(n, adj):
                continue
            tested += 1
            deg = tuple(sorted(bin(adj[i]).count("1") for i in range(n)))
            key = (len(edges), deg)
            if key in found:
                continue
            S = []
            for u, v in edges:
                vec = [0] * (n - 1)
                if u < n - 1:
                    vec[u] = 1
                if v < n - 1:
                    vec[v] = -1
                S.append(tuple(vec))
            p = poly_F(S)
            nv = ao(edges)
            if len(p) == nv and max(abs(c) for c in p.values()) == 1:
                found.add(key)
        print(f"  n={n} (2-conn tested={tested:4d}): vertex-supported (m, deg) = {sorted(found)}")


def main():
    print("=== 1. Rank-3 root systems & non-Weyl crystallographic checks ===")
    A3 = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1)]
    B3 = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]
    # C3 in its root lattice Z^3 (every root is primitive in Z^3!):
    C3_rootlat = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1),(0,2,1),(1,2,1),(2,2,1)]
    G2xA1 = [(1,0,0),(0,1,0),(1,1,0),(2,1,0),(3,1,0),(3,2,0),(0,0,1)]
    check_set("A3", A3, True, 24)
    check_set("B3", B3, True, 48)
    check_set("C3 (primitive in Z^3)", C3_rootlat, True, 48)
    check_set("G2 x A1", G2xA1, True, 24)
    # Non-Weyl rank-3 crystallographic arrangements:
    CH7 = A3 + [(1,2,1)]
    CH8_C3 = C3_rootlat[:-1]
    CH8_B3 = [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1),(0,1,2),(1,1,2)]
    B3_diags = B3 + [(1,1,1),(1,1,-1),(1,-1,1),(1,-1,-1)]
    check_set("A(7,1) [CH m=7]", CH7, False, 32)
    check_set("CH8_1 (C3 minus high)", CH8_C3, False, 40)
    check_set("CH8_2 (B3 minus high)", CH8_B3, False, 40)
    check_set("B3 + 4 diags (m=13)", B3_diags, False, 96)

    print("\n=== 2. Exhaustive single-vector extensions in R^3 ===")
    h_a2a1 = check_all_single_extensions_R("A2 x A1", [(1,0,0),(0,1,0),(1,1,0),(0,0,1)])
    assert len(h_a2a1) == 3 and all(nv == 16 for _, nv in h_a2a1)
    for nm, S0 in [
        ("B2 x A1", [(1,0,0),(0,1,0),(1,1,0),(1,-1,0),(0,0,1)]),
        ("G2 x A1", G2xA1),
        ("A3", A3),
        ("B3", B3),
        ("C3", C3_rootlat),
    ]:
        assert check_all_single_extensions_R(nm, S0) == []

    print("\n=== 3. Partition-Simplex family S(P) ===")
    for part in [(1,1,1), (2,1), (3,)]:
        check_set(f"d=2 S{part}", build_SP(part), True, formula_SP(part))
    for part in [(1,1,1,1,1), (2,1,1,1), (2,2,1), (3,1,1), (3,2), (4,1), (5,)]:
        check_set(f"d=4 S{part}", build_SP(part), True, formula_SP(part))
    for part in [(1,1,1,1,1,1,1), (2,1,1,1,1,1), (2,2,1,1,1), (2,2,2,1), (3,2,2), (3,3,1)]:
        check_set(f"d=6 S{part}", build_SP(part), True, formula_SP(part))

    print("\n=== 4. 2-connected vertex-supported graphic matroids (n=4,5,6) ===")
    check_graphic()
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
