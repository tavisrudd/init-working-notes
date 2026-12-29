#!/usr/bin/env python3
"""
Independent computational verification and certificate check for post-product
support gaps of general-position discrete tomography ghosts:
  1. Exact-rational verification of the d=3 (4,4,4,6) 6-cycle shift-elimination:
     all 14x14x6x8 = 9,408 linear systems over Q have 0 non-degenerate solutions.
  2. Exact-rational verification of the d=4 (8,8,8,14) B0 shift-elimination
     (symmetry-reduced: 2x12x6x64 = 9,216 linear systems over Q): 0 solutions.
  3. Exact verification of the explicit d=3 polynomial witnesses P_even_m
     (half-support 2m+6) and P_odd_m (half-support 2m+7) for m = 2..12,
     checking vanishing S3 line sums and binary {0, +-1} values.
  4. Exhaustive check of Q in {-1,0,1}^{[0,2)^3} for d=3 (producing ghosts
     Q * F_{S3} supported in [0,4)^3): confirms half-L1 = 9 and total support
     in {17,18,19} are absent, and algorithmically verifies that the 6 binary
     n=10 solutions coincide with the S4-orbit of (1 - X2 X3) F_{S3}.

Use --check to run only the fast witness check (check 3 above, < 1s).
"""
import itertools
import sys
from fractions import Fraction


def make_FS(d):
    FS = {}
    for bits in itertools.product([0, 1], repeat=d + 1):
        pt = tuple(bits[i] + bits[d] for i in range(d))
        FS[pt] = FS.get(pt, 0) + ((-1) ** sum(bits))
    return {k: v for k, v in FS.items() if v != 0}


def mul_poly(A, B):
    C = {}
    for pa, va in A.items():
        for pb, vb in B.items():
            p = tuple(pa[i] + pb[i] for i in range(len(pa)))
            C[p] = C.get(p, 0) + va * vb
    return {k: v for k, v in C.items() if v != 0}


def check_line_sums_S3(P):
    for key_fn in [
        lambda p: (p[1], p[2]),
        lambda p: (p[0], p[2]),
        lambda p: (p[0], p[1]),
        lambda p: (p[1] - p[0], p[2] - p[0]),
    ]:
        sums = {}
        for pt, v in P.items():
            k = key_fn(pt)
            sums[k] = sums.get(k, 0) + v
        if any(val != 0 for val in sums.values()):
            return False
    return True


def verify_witnesses():
    FS3 = make_FS(3)
    # Verify n=8 stepped product
    G8 = mul_poly({(0, 0, 0): 1, (1, 0, 0): 1}, FS3)
    assert check_line_sums_S3(G8)
    assert max(abs(v) for v in G8.values()) == 1
    assert sum(1 for v in G8.values() if v == 1) == 8
    assert sum(1 for v in G8.values() if v == -1) == 8

    # Verify P_even_m (half-support 2m+6) and P_odd_m (half-support 2m+7) for m = 2..12
    for m in range(2, 13):
        Qe = {(0, j, j): (-1) ** j for j in range(m)}
        Pe = mul_poly(Qe, FS3)
        assert check_line_sums_S3(Pe), f"Pe failed line sums at m={m}"
        assert max(abs(v) for v in Pe.values()) == 1, f"Pe not binary at m={m}"
        assert sum(1 for v in Pe.values() if v == 1) == 2 * m + 6
        assert sum(1 for v in Pe.values() if v == -1) == 2 * m + 6

        Qo = dict(Qe)
        Qo[(1, 0, 0)] = Qo.get((1, 0, 0), 0) + 1
        Po = mul_poly(Qo, FS3)
        assert check_line_sums_S3(Po), f"Po failed line sums at m={m}"
        assert max(abs(v) for v in Po.values()) == 1, f"Po not binary at m={m}"
        assert sum(1 for v in Po.values() if v == 1) == 2 * m + 7
        assert sum(1 for v in Po.values() if v == -1) == 2 * m + 7

    print("Witnesses verified: n=8 and P_even_m (2m+6), P_odd_m (2m+7) for m=2..12 (all n in {8} U [10..31]).")


def rref_q(rows, nvars):
    M = [list(r) for r in rows]
    m = len(M)
    pivots = []
    r = 0
    for c in range(nvars):
        piv = None
        for i in range(r, m):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(nvars)]
        pivots.append((r, c))
        r += 1
    return M[:r], pivots


def is_forced_zero_q(M, pivots, expr, nvars):
    v = list(expr)
    for r, c in pivots:
        if v[c] != 0:
            f = v[c]
            v = [v[j] - f * M[r][j] for j in range(nvars)]
    return all(x == 0 for x in v)


def verify_d3_4446():
    r0, r1, r2 = "r0", "r1", "r2"
    c0, c1, c2 = "c0", "c1", "c2"

    def make_decomps(tag):
        x = f"x_{tag}"
        res = [
            ("Ib-col", [((r0, x), (c0, c1)), ((r1, x), (c1, c2)), ((r2, x), (c2, c0))]),
            ("Ib-row", [((r0, r2), (c0, x)), ((r1, r0), (c1, x)), ((r2, r1), (c2, x))]),
        ]
        splits = [
            [((r0, r1), (c0, c1)), ((r1, r2), (c0, c2))],
            [((r1, r2), (c1, c2)), ((r2, r0), (c1, c0))],
            [((r2, r0), (c2, c0)), ((r0, r1), (c2, c1))],
        ]
        for si, (R1, R2) in enumerate(splits):
            for which, (Ra, Rb) in enumerate([(R1, R2), (R2, R1)]):
                (a, b), (p, q) = Ra
                res.append((f"Ia-col-{si}-{which}", [((a, x), (p, q)), ((x, b), (p, q)), Rb]))
                res.append((f"Ia-row-{si}-{which}", [((a, b), (p, x)), ((a, b), (x, q)), Rb]))
        return res

    vars_list = ["r0", "r1", "r2", "c0", "c1", "c2", "x_U", "x_S", "s0", "s1", "s2"]
    vidx = {v: i for i, v in enumerate(vars_list)}
    nvars = len(vars_list)

    def vec_diff(u, v=None):
        e = [Fraction(0)] * nvars
        e[vidx[u]] += 1
        if v is not None:
            e[vidx[v]] -= 1
        return e

    dU = make_decomps("U")
    dS = make_decomps("S")
    checked = 0
    survivors = 0
    for _, rectsU in dU:
        for _, rectsS in dS:
            for perm in itertools.permutations(range(3)):
                for flips in itertools.product([0, 1], repeat=3):
                    checked += 1
                    rows = []
                    for i in range(3):
                        (a, b), (p, q) = rectsU[i]
                        (a2, b2), (p2, q2) = rectsS[perm[i]]
                        if flips[i]:
                            a2, b2 = b2, a2
                            p2, q2 = q2, p2
                        si = f"s{i}"
                        for u, v in [(a, a2), (b, b2), (p, p2), (q, q2)]:
                            row = [Fraction(0)] * nvars
                            row[vidx[u]] += 1
                            row[vidx[si]] += 1
                            row[vidx[v]] -= 1
                            rows.append(row)
                    M, pivots = rref_q(rows, nvars)
                    bad = False
                    for u, v in [
                        ("r0", "r1"), ("r1", "r2"), ("r0", "r2"),
                        ("c0", "c1"), ("c1", "c2"), ("c0", "c2"),
                        ("s0", "s1"), ("s1", "s2"), ("s0", "s2"),
                    ]:
                        if is_forced_zero_q(M, pivots, vec_diff(u, v), nvars):
                            bad = True
                            break
                    if bad:
                        continue
                    for s in ["s0", "s1", "s2"]:
                        if is_forced_zero_q(M, pivots, vec_diff(s), nvars):
                            bad = True
                            break
                    if bad:
                        continue
                    for R in rectsU + rectsS:
                        (a, b), (p, q) = R
                        if is_forced_zero_q(M, pivots, vec_diff(a, b), nvars) or is_forced_zero_q(M, pivots, vec_diff(p, q), nvars):
                            bad = True
                            break
                    if not bad:
                        survivors += 1
    assert survivors == 0
    print(f"d=3 (4,4,4,6) exact-Q check: {checked} linear systems tested, {survivors} survivors.")


def verify_d4_88814():
    a0, a1, a2 = "a0", "a1", "a2"
    b0, b1, b2 = "b0", "b1", "b2"
    c0, c1, c2 = "c0", "c1", "c2"

    def make_decomps(tag):
        w = f"w_{tag}"
        C1 = ((a0, a1), (b0, b1), (c0, c1))
        C2 = ((a1, a2), (b1, b2), (c1, c2))
        return [
            ("split-C1-x", [((a0, w), (b0, b1), (c0, c1)), ((w, a1), (b0, b1), (c0, c1)), C2]),
            ("split-C1-y", [((a0, a1), (b0, w), (c0, c1)), ((a0, a1), (w, b1), (c0, c1)), C2]),
            ("split-C1-z", [((a0, a1), (b0, b1), (c0, w)), ((a0, a1), (b0, b1), (w, c1)), C2]),
            ("split-C2-x", [C1, ((a1, w), (b1, b2), (c1, c2)), ((w, a2), (b1, b2), (c1, c2))]),
            ("split-C2-y", [C1, ((a1, a2), (b1, w), (c1, c2)), ((a1, a2), (w, b2), (c1, c2))]),
            ("split-C2-z", [C1, ((a1, a2), (b1, b2), (c1, w)), ((a1, a2), (b1, b2), (w, c2))]),
            ("tri-x-1", [((a0, a1), (b0, b1), (c0, c2)), ((a1, a2), (b0, b2), (c1, c2)), ((a2, a0), (b0, b1), (c1, c2))]),
            ("tri-x-2", [((a0, a1), (b0, b2), (c0, c1)), ((a1, a2), (b1, b2), (c0, c2)), ((a2, a0), (b1, b2), (c0, c1))]),
            ("tri-y-1", [((a0, a2), (b0, b1), (c0, c1)), ((a1, a2), (b1, b2), (c0, c2)), ((a1, a2), (b2, b0), (c0, c1))]),
            ("tri-y-2", [((a0, a1), (b0, b1), (c0, c2)), ((a0, a2), (b1, b2), (c1, c2)), ((a0, a1), (b2, b0), (c1, c2))]),
            ("tri-z-1", [((a0, a2), (b0, b1), (c0, c1)), ((a1, a2), (b0, b2), (c1, c2)), ((a1, a2), (b0, b1), (c2, c0))]),
            ("tri-z-2", [((a0, a1), (b0, b2), (c0, c1)), ((a0, a2), (b1, b2), (c1, c2)), ((a0, a1), (b1, b2), (c2, c0))]),
        ]

    vars_list = ["a0", "a1", "a2", "b0", "b1", "b2", "c0", "c1", "c2", "w_U", "w_S", "s0", "s1", "s2"]
    vidx = {v: i for i, v in enumerate(vars_list)}
    nvars = len(vars_list)

    def vec_diff(u, v=None):
        e = [Fraction(0)] * nvars
        e[vidx[u]] += 1
        if v is not None:
            e[vidx[v]] -= 1
        return e

    # By S3 axis symmetry + C1<->C2 swap symmetry of B0, WLOG nameU in {split-C1-x, tri-x-1}.
    dU = [x for x in make_decomps("U") if x[0] in ("split-C1-x", "tri-x-1")]
    dS = make_decomps("S")
    even_flips = [(fx, fy, fz) for fx in [0, 1] for fy in [0, 1] for fz in [0, 1] if (fx + fy + fz) % 2 == 0]

    checked = 0
    survivors = 0
    for _, boxesU in dU:
        for _, boxesS in dS:
            for perm in itertools.permutations(range(3)):
                for fl in itertools.product(even_flips, repeat=3):
                    checked += 1
                    rows = []
                    for i in range(3):
                        B1 = boxesU[i]
                        B2 = boxesS[perm[i]]
                        si = f"s{i}"
                        for ax in range(3):
                            u1, u2 = B1[ax]
                            v1, v2 = B2[ax]
                            if fl[i][ax]:
                                v1, v2 = v2, v1
                            for u, v in [(u1, v1), (u2, v2)]:
                                row = [Fraction(0)] * nvars
                                row[vidx[u]] += 1
                                row[vidx[si]] += 1
                                row[vidx[v]] -= 1
                                rows.append(row)
                    M, pivots = rref_q(rows, nvars)
                    bad = False
                    for u, v in [
                        ("a0", "a1"), ("a1", "a2"), ("a0", "a2"),
                        ("b0", "b1"), ("b1", "b2"), ("b0", "b2"),
                        ("c0", "c1"), ("c1", "c2"), ("c0", "c2"),
                        ("s0", "s1"), ("s1", "s2"), ("s0", "s2"),
                    ]:
                        if is_forced_zero_q(M, pivots, vec_diff(u, v), nvars):
                            bad = True
                            break
                    if bad:
                        continue
                    for s in ["s0", "s1", "s2"]:
                        if is_forced_zero_q(M, pivots, vec_diff(s), nvars):
                            bad = True
                            break
                    if bad:
                        continue
                    for B in boxesU + boxesS:
                        for u, v in B:
                            if is_forced_zero_q(M, pivots, vec_diff(u, v), nvars):
                                bad = True
                                break
                        if bad:
                            break
                    if not bad:
                        survivors += 1
    assert survivors == 0
    print(f"d=4 (8,8,8,14) exact-Q check (mod B0 symmetry): {checked} linear systems tested, {survivors} survivors.")


def canonicalize_poly(P):
    mins = [min(pt[i] for pt in P) for i in range(3)]
    shifted = sorted(((pt[0] - mins[0], pt[1] - mins[1], pt[2] - mins[2]), v) for pt, v in P.items())
    sign = 1 if shifted[0][1] > 0 else -1
    return tuple((pt, sign * v) for pt, v in shifted)


def verify_small_Q_d3():
    FS3 = make_FS(3)
    pts3 = list(itertools.product(range(2), repeat=3))
    hl1_9 = 0
    supp_17_19 = 0
    bin_10_count = 0
    bin_10_polys = set()
    for coeffs in itertools.product([-1, 0, 1], repeat=8):
        if all(c == 0 for c in coeffs):
            continue
        if next(c for c in coeffs if c != 0) < 0:
            continue
        Q = {pt: c for pt, c in zip(pts3, coeffs) if c != 0}
        P = mul_poly(Q, FS3)
        hl1 = sum(v for v in P.values() if v > 0)
        if hl1 == 9:
            hl1_9 += 1
        if len(P) in {17, 18, 19}:
            supp_17_19 += 1
        if max(abs(v) for v in P.values()) == 1 and len(P) == 20:
            bin_10_count += 1
            bin_10_polys.add(canonicalize_poly(P))
    assert hl1_9 == 0
    assert supp_17_19 == 0
    assert bin_10_count == 6
    # Compute the exact S4-orbit of (1 - X2*X3) F_{S3} under permutations of {e1, e2, e3, -u},
    # modulo translation and global sign (3 distinct orbit representatives, each occurring with a
    # unit translate in [0,2)^3 for 6 multipliers total).
    base = mul_poly({(0, 0, 0): 1, (0, 1, 1): -1}, FS3)
    vecs = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]
    s4_orbit = set()
    for perm in itertools.permutations(range(4)):
        cols = [vecs[perm[0]], vecs[perm[1]], vecs[perm[2]]]
        img = {}
        for (x, y, z), v in base.items():
            pt = (
                x * cols[0][0] + y * cols[1][0] + z * cols[2][0],
                x * cols[0][1] + y * cols[1][1] + z * cols[2][1],
                x * cols[0][2] + y * cols[1][2] + z * cols[2][2],
            )
            img[pt] = v
        s4_orbit.add(canonicalize_poly(img))
    assert len(s4_orbit) == 3
    assert bin_10_polys == s4_orbit
    print(
        f"d=3 Q in {{-1,0,1}}^{{[0,2)^3}} exhaustive check: half-L1=9 count={hl1_9}, "
        f"support in {{17,18,19}} count={supp_17_19}, binary n=10 count={bin_10_count} "
        f"(3 modulo translation and sign, verified equal to S4-orbit of (1 - X2*X3) F_{{S3}})."
    )


def main():
    verify_witnesses()
    if "--check" in sys.argv:
        return
    verify_small_Q_d3()
    verify_d3_4446()
    verify_d4_88814()


if __name__ == "__main__":
    main()
