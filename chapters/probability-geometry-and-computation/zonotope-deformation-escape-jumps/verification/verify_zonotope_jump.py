r"""Supporting verification script for zonotope-deformation-escape-jumps.

Checks:
1. Linear-jump sharpness for d=3,4,5: Q_cube = conv({0,1}^d \ {1^d}) and
   Q_deep = Z_d \ {0} both give |vert(Z_d + Q)| = 2^{d+1} + d - 3
   (float64 HiGHS LP extreme-point filtering).
2. Same-facet-normals (no-new-rays) sharpness: Q_tri = conv(0, e_1, e_1+e_2) gives
   |vert(Z_d + Q_tri)| = 5*2^{d-1} - 4 for d=3,4,5, and exhaustive float64 rank
   check in d=4 confirms no no-new-rays support function splits <= 5 chambers.
3. Non-2-cubical zonotope counterexample to +(d-1): U = {e1, e2, e3, e1+e2, e1+e3}
   in R^3 has |vert(Z(U))| = 18 and a no-new-rays facet-inward perturbation with
   |vert(P)| = 19 (jump +1 < 2), verified to preserve the set of facet normals.
4. Sharpness of the universal empty window (2^{d+1}, 9*2^{d-2}) at d=3 over F_2:
   exact integer/mod-2 arithmetic confirms (1 + X_1 + X_1 X_2) * atom_3 mod 2
   has vanishing U_3-X-rays and support size 18.
"""

from collections import defaultdict
from itertools import combinations, product
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection


def float64_extreme_points(pts):
    pts = np.unique(np.round(pts, 8), axis=0)
    hull = ConvexHull(pts)
    hv = pts[hull.vertices]
    true_v = []
    for i in range(len(hv)):
        others = np.delete(hv, i, axis=0)
        res = linprog(
            np.zeros(len(others)),
            A_eq=np.vstack([others.T, np.ones(len(others))]),
            b_eq=np.append(hv[i], 1.0),
            bounds=(0, None),
            method="highs",
        )
        if not res.success:
            true_v.append(hv[i])
    return np.array(true_v)


def minkowski_verts(A, B):
    pts = np.array([a + b for a in A for b in B], dtype=float)
    return float64_extreme_points(pts)


def unique_unit_normals(verts):
    hull = ConvexHull(verts)
    normals = []
    for eq in hull.equations:
        n = eq[:-1]
        n = n / np.linalg.norm(n)
        if not any(np.allclose(n, u, atol=1e-7) for u in normals):
            normals.append(n)
    return np.array(normals)


def check_truncations_and_triangles():
    for d in [3, 4, 5]:
        Z = np.array(
            [
                p
                for p in product([0, 1, 2], repeat=d)
                if max(p) - min(p) <= 1 and not all(x == 1 for x in p)
            ],
            dtype=float,
        )
        assert len(Z) == 2 ** (d + 1) - 2

        Q_cube = np.array(
            [q for q in product([0, 1], repeat=d) if not all(x == 1 for x in q)],
            dtype=float,
        )
        v_cube = minkowski_verts(Z, Q_cube)
        expected_lin = 2 ** (d + 1) + d - 3
        assert len(v_cube) == expected_lin

        Q_deep = np.array([p for p in Z if not all(x == 0 for x in p)], dtype=float)
        v_deep = minkowski_verts(Z, Q_deep)
        assert len(v_deep) == expected_lin

        e1 = np.zeros(d)
        e1[0] = 1.0
        e12 = np.zeros(d)
        e12[0] = 1.0
        e12[1] = 1.0
        Q_tri = np.array([np.zeros(d), e1, e12], dtype=float)
        v_tri = minkowski_verts(Z, Q_tri)
        expected_exp = 5 * 2 ** (d - 1) - 4
        assert len(v_tri) == expected_exp

        print(
            f"d={d}: |vert(Z_d)|={len(Z)}, |vert(Z_d+Q_cube)|={len(v_cube)}, "
            f"|vert(Z_d+Q_deep)|={len(v_deep)} (lin={expected_lin}), "
            f"|vert(Z_d+Q_tri)|={len(v_tri)} (exp={expected_exp}) [float64 LP]"
        )


def check_d4_no_new_rays_exhaustive():
    rays = [(a, b) for a in range(5) for b in range(5) if a != b]
    ridx = {r: i for i, r in enumerate(rays)}
    chambers = [S for k in [2, 3] for S in combinations(range(5), k)]
    quads = []
    for A in combinations(range(5), 2):
        rem = [x for x in range(5) if x not in A]
        for B in combinations(rem, 2):
            quads.append((A, B))
    M = np.zeros((len(quads), len(rays)))
    for i, (A, B) in enumerate(quads):
        a, b = A
        c, d = B
        M[i, ridx[(a, c)]] = 1
        M[i, ridx[(b, d)]] = 1
        M[i, ridx[(a, d)]] = -1
        M[i, ridx[(b, c)]] = -1
    full_rk = np.linalg.matrix_rank(M)
    assert full_rk == 11

    S_rows = {
        S: [
            i
            for i, (A, B) in enumerate(quads)
            if set(A).issubset(S) and set(B).isdisjoint(S)
        ]
        for S in chambers
    }
    for k in range(1, 6):
        for leave_out in combinations(range(len(chambers)), k):
            keep = [i for i in range(len(chambers)) if i not in leave_out]
            rows = sorted(set(r for i in keep for r in S_rows[chambers[i]]))
            assert np.linalg.matrix_rank(M[rows, :]) == full_rk
    print("d=4 no-new-rays exhaustive: min split chambers >= 6 (float64 rank check, full_rk=11)")


def check_non_2cubical_zonotope():
    U = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1]], dtype=float)
    pts = [np.zeros(3)]
    for v in U:
        pts = pts + [p + v for p in pts]
    Z = float64_extreme_points(np.array(pts))
    assert len(Z) == 18

    Z_normals = unique_unit_normals(Z)
    hull = ConvexHull(Z)
    eqs = []
    for eq in hull.equations:
        if not any(np.allclose(eq, u, atol=1e-7) for u in eqs):
            eqs.append(eq)
    eqs = np.array(eqs)
    # Push one facet incident to a degree-4 vertex inward slightly
    interior = np.mean(Z, axis=0)
    found_19 = False
    for i in range(len(eqs)):
        hs = eqs.copy()
        hs[i, -1] += 0.05
        hsi = HalfspaceIntersection(hs, interior)
        verts = float64_extreme_points(hsi.intersections)
        if len(verts) == 19:
            P_normals = unique_unit_normals(verts)
            assert len(P_normals) == len(Z_normals)
            for n in P_normals:
                assert any(np.allclose(n, zn, atol=1e-7) for zn in Z_normals)
            found_19 = True
            break
    assert found_19
    print(
        f"d=3 non-2-cubical zonotope: |vert(Z)|=18, |vert(P)|=19 (jump=+1 < d-1=2), "
        f"all {len(Z_normals)} facet normals preserved [float64]"
    )


def check_f2_d3_sharpness():
    d = 3
    atom = defaultdict(int)
    for bits in product([0, 1], repeat=d + 1):
        pt = tuple(bits[i] + bits[d] for i in range(d))
        atom[pt] += (-1) ** sum(bits)
    Q = {(0, 0, 0): 1, (1, 0, 0): 1, (1, 1, 0): 1}
    F = defaultdict(int)
    for q, vq in Q.items():
        for a, va in atom.items():
            pt = tuple(q[i] + a[i] for i in range(d))
            F[pt] += vq * va
    supp = sorted(k for k, v in F.items() if v % 2 != 0)
    assert len(supp) == 18
    # Verify all U_3-X-rays vanish mod 2
    for direction in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]:
        lines = defaultdict(int)
        k = next(i for i in range(3) if direction[i] != 0)
        for p in supp:
            key = tuple(p[i] - p[k] * direction[i] for i in range(3))
            lines[key] ^= 1
        assert all(v == 0 for v in lines.values())
    print(
        "d=3 F_2 sharpness: (1+X_1+X_1 X_2)*atom_3 mod 2 has |supp|=18 = 9*2^(3-2), "
        "all U_3-X-rays vanish [exact mod-2]"
    )


if __name__ == "__main__":
    check_truncations_and_triangles()
    check_d4_no_new_rays_exhaustive()
    check_non_2cubical_zonotope()
    check_f2_d3_sharpness()
    print("ALL VERIFICATION CHECKS PASSED.")
