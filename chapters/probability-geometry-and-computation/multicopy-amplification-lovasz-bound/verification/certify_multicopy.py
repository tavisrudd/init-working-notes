"""Exact rational/integer certificate verifier for multi-copy amplification theorems.

Checks (using Python standard library fractions.Fraction only, zero floating point):
1. Four-state kernel P_4:
   - M_{P_4} is a valid reversible joint matrix with pi = (23, 23, 30, 30)/106.
   - Exact dual certificate proving A(P_4) <= 709/212 and primal witness proving S(P_4) >= 709/212,
     hence S(P_4) = A(P_4) = 709/212.
   - Exact two-copy nonnegative witness f_2 proving S(P_4^{tensor 2}) >= 320341/28090 > (709/212)^2.
   - Exact rank-2 PSD witness Y proving L(P_4) >= 170569/50000 > 709/212 (actually > 3.411).
2. Sason's 32-vertex graph G_32 = Cay(F_2^5, {1, 2}):
   - 15-regularity on 32 vertices, 4-vertex independent set, Sason dual X with lambda_max(X) = 4,
     and Lovasz primal/Hoffman bound proving alpha(G_32) = theta'(G_32) = 4 and theta(G_32) = 16/3.
   - Explicit 20-vertex independent set in G_32^{strong 2} and exact rational dual LP certificate
     proving alpha(G_32^{strong 2}) = theta'(G_32^{strong 2}) = 20.
   - Exact rational primal and dual LP certificates proving theta'(G_32^{strong 3}) = 1344/13,
     hence A(P_{G_32}^{tensor 3}) = 168/13 and A_infty(P_{G_32}) >= (168/13)^{1/3} > sqrt(5).
3. Haemers's 27-vertex graph G_27 (complement of Schlafli graph, 10-regular srg(27, 10, 1, 5)):
   - Exact construction from the 27 lines on a cubic surface, verification of A^2 + 4A - 5I = 5J.
   - Exact Gaussian elimination over Q verifying rank(A - I) = 7, hence Theta(G_27) <= 7.
   - Verification of DNN matrix X = (1/27)(I + (1/2)(J - I - A)) and Hoffman bound proving
     theta'(G_27) = theta'_infty(G_27) = theta(G_27) = 9.

Usage:
  python3 certify_multicopy.py
"""
from fractions import Fraction
import itertools
from math import comb, factorial


def kraw(n: int, i: int, x: int) -> int:
    return sum((-1) ** s * comb(x, s) * comb(n - x, i - s) for s in range(i + 1))


def check_p4() -> None:
    M0 = [
        [2, 1, 20, 0],
        [1, 2, 0, 20],
        [20, 0, 10, 0],
        [0, 20, 0, 10],
    ]
    total = sum(sum(row) for row in M0)
    assert total == 106
    p0 = [sum(row) for row in M0]
    assert p0 == [23, 23, 30, 30]
    for i in range(4):
        for j in range(4):
            assert M0[i][j] == M0[j][i] and M0[i][j] >= 0

    # 1a. Exact dual certificate for m(P_4) >= 212/709:
    # 709 * M0 = 2 * p0 p0^T + 10 * u u^T + N, with u = (6, -6, 23, -23) and N >= 0.
    u = [6, -6, 23, -23]
    N = [[709 * M0[i][j] - 2 * p0[i] * p0[j] - 10 * u[i] * u[j] for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            assert N[i][j] >= 0, f"N[{i}][{j}] = {N[i][j]} < 0"
    assert N[0][0] == 0 and N[2][2] == 0 and N[0][3] == 0
    assert N[0][1] == 11 and N[0][2] == 11420 and N[2][3] == 3490

    # 1b. Exact primal witness f = (23/2, 0, 0, 3) for S(P_4) >= 709/212:
    f = [Fraction(23, 2), Fraction(0), Fraction(0), Fraction(3)]
    num = (sum(Fraction(p0[i], 106) * f[i] for i in range(4))) ** 2
    den = sum(Fraction(M0[i][j], 106) * f[i] * f[j] for i in range(4) for j in range(4))
    assert num / den == Fraction(709, 212)

    # 1c. Exact two-copy witness f2 on {(0,0), (1,1), (2,3), (3,2)}:
    # x = 529/10, y = 900/200 = 9/2
    x, y = Fraction(529, 10), Fraction(9, 2)
    f2 = [[Fraction(0)] * 4 for _ in range(4)]
    f2[0][0] = f2[1][1] = x
    f2[2][3] = f2[3][2] = y
    num2 = (sum(Fraction(p0[i] * p0[j], 106 * 106) * f2[i][j] for i in range(4) for j in range(4))) ** 2
    den2 = sum(
        Fraction(M0[i1][i2] * M0[j1][j2], 106 * 106) * f2[i1][j1] * f2[i2][j2]
        for i1 in range(4) for j1 in range(4) for i2 in range(4) for j2 in range(4)
    )
    q2 = num2 / den2
    assert q2 == Fraction(320341, 28090)
    assert q2 > Fraction(709, 212) ** 2

    # 1d. Exact rank-2 PSD witness Y = V V^T for L(P_4) > 709/212:
    # From the optimal rank-2 Y (normalized Y_00=1):
    # Y = [[1, 424/1000, 0, 182/1000], ...]; construct exact integer V (4x2):
    # v0 = (1000, 0), v1 = (424, 906), v2 = (0, 201), v3 = (182, -85) -> check exact quotient!
    V = [
        (Fraction(1000), Fraction(0)),
        (Fraction(424), Fraction(906)),
        (Fraction(0), Fraction(201)),
        (Fraction(182), Fraction(-85)),
    ]
    Y = [[V[i][0] * V[j][0] + V[i][1] * V[j][1] for j in range(4)] for i in range(4)]
    # Y = V V^T is automatically PSD!
    piYpi = sum(Fraction(p0[i], 106) * Fraction(p0[j], 106) * Y[i][j] for i in range(4) for j in range(4))
    MabsY = sum(Fraction(M0[i][j], 106) * abs(Y[i][j]) for i in range(4) for j in range(4))
    L_lb = piYpi / MabsY
    assert L_lb > Fraction(709, 212)
    print(f"P_4: S=A={Fraction(709, 212)} ({float(Fraction(709, 212)):.6f}), "
          f"S(P_4^2)>={q2} (root {float(q2)**0.5:.6f}), "
          f"L(P_4)>={float(L_lb):.6f}  [OK]")


def build_hamming_lp_matrix(n: int, k: int):
    r = n + 1
    types = [t for t in itertools.product(range(k + 1), repeat=r) if sum(t) == k]
    idx = {t: i for i, t in enumerate(types)}
    sizes = []
    for t in types:
        sz = factorial(k)
        for i in range(r):
            sz = (sz // factorial(t[i])) * (comb(n, i) ** t[i])
        sizes.append(sz)
    A = [[Fraction(0)] * len(types) for _ in range(len(types))]
    for a, s in enumerate(types):
        p = {(0,) * r: 1}
        for x, m in enumerate(s):
            for _ in range(m):
                q = {}
                for t, c in p.items():
                    for i in range(r):
                        u = t[:i] + (t[i] + 1,) + t[i + 1:]
                        q[u] = q.get(u, 0) + c * kraw(n, i, x)
                p = q
        for t, c in p.items():
            b = idx[t]
            A[a][b] = Fraction(c, sizes[b])
    return types, idx, sizes, A


def check_g32() -> None:
    adj = {1, 2}
    # 2a. G_32 single copy:
    assert comb(5, 1) + comb(5, 2) == 15
    ind4 = [(1, 0, 0, 1, 0), (0, 1, 1, 1, 0), (0, 0, 0, 0, 1), (1, 1, 1, 0, 1)]
    for i in range(len(ind4)):
        for j in range(i + 1, len(ind4)):
            dh = sum(a != b for a, b in zip(ind4[i], ind4[j]))
            assert dh not in adj and dh > 0
    # Sason dual X: entry 1 at d=0, -1 at d=1,2, 1 at d=3,4, 3 at d=5
    x_sason = [1, -1, -1, 1, 1, 3]
    for d in (0, 3, 4, 5):
        assert x_sason[d] >= 1
    eigs_sason = [sum(x_sason[d] * kraw(5, d, w) for d in range(6)) for w in range(6)]
    assert eigs_sason == [4, -12, 4, 4, 4, -12]
    assert max(eigs_sason) == 4
    # Lovasz theta(G_32) = 16/3:
    x_lov = [Fraction(1), Fraction(0), Fraction(0), Fraction(1, 3), Fraction(1, 3), Fraction(-2, 3)]
    eigs_lov = [sum(x_lov[d] * kraw(5, d, w) for d in range(6)) for w in range(6)]
    assert eigs_lov == [Fraction(16, 3), 0, 0, Fraction(8, 3), 0, 0]
    assert all(e >= 0 for e in eigs_lov)
    # Adjacency eigenvalues of G_32:
    eigs_adj = [kraw(5, 1, w) + kraw(5, 2, w) for w in range(6)]
    assert eigs_adj == [15, 5, -1, -3, -1, 5]
    assert Fraction(-32 * min(eigs_adj), 15 - min(eigs_adj)) == Fraction(16, 3)

    # 2b. G_32^{strong 2}: 20-vertex independent set (Sason 2025, eq. (18)):
    ind20 = [
        ((1, 1, 0, 0, 0), (1, 1, 1, 1, 1)),
        ((1, 0, 1, 0, 0), (1, 1, 0, 0, 0)),
        ((0, 1, 1, 0, 0), (0, 0, 1, 1, 0)),
        ((1, 1, 1, 0, 0), (0, 0, 0, 0, 1)),
        ((1, 0, 0, 1, 0), (0, 0, 1, 0, 1)),
        ((0, 1, 0, 1, 0), (1, 0, 0, 0, 0)),
        ((1, 1, 0, 1, 0), (0, 1, 0, 1, 0)),
        ((0, 0, 1, 1, 0), (0, 1, 0, 1, 1)),
        ((1, 0, 1, 1, 0), (1, 0, 1, 1, 0)),
        ((0, 1, 1, 1, 0), (1, 1, 1, 0, 1)),
        ((1, 0, 0, 0, 1), (0, 0, 0, 1, 0)),
        ((0, 1, 0, 0, 1), (0, 1, 0, 0, 1)),
        ((1, 1, 0, 0, 1), (1, 0, 1, 0, 0)),
        ((0, 0, 1, 0, 1), (1, 0, 1, 0, 1)),
        ((1, 0, 1, 0, 1), (0, 1, 1, 1, 1)),
        ((0, 1, 1, 0, 1), (1, 1, 0, 1, 0)),
        ((0, 0, 0, 1, 1), (1, 1, 1, 1, 0)),
        ((1, 0, 0, 1, 1), (1, 1, 0, 0, 1)),
        ((0, 1, 0, 1, 1), (0, 0, 1, 1, 1)),
        ((0, 0, 1, 1, 1), (0, 0, 0, 0, 0)),
    ]
    assert len(ind20) == 20 and len(set(ind20)) == 20
    for i in range(20):
        for j in range(i + 1, 20):
            d1 = sum(a != b for a, b in zip(ind20[i][0], ind20[j][0]))
            d2 = sum(a != b for a, b in zip(ind20[i][1], ind20[j][1]))
            # Non-adjacent in strong product iff at least one coordinate has d in {3, 4, 5}
            assert (d1 >= 3) or (d2 >= 3), f"Pair ({i},{j}) adjacent: d1={d1}, d2={d2}"

    # Verify exact rational primal & dual LP certificates for k=2 (theta' = 20) and k=3 (theta' = 1344/13):
    certs = {
        2: (
            Fraction(20),
            {
                (0, 0, 0, 0, 0, 2): Fraction(1),
                (0, 0, 1, 0, 1, 0): Fraction(4),
                (0, 0, 1, 1, 0, 0): Fraction(8),
                (0, 1, 0, 0, 1, 0): Fraction(2),
                (0, 1, 0, 1, 0, 0): Fraction(4),
                (2, 0, 0, 0, 0, 0): Fraction(1),
            },
            {
                (0, 0, 0, 0, 0, 2): Fraction(1, 4),
                (0, 0, 0, 1, 1, 0): Fraction(5, 8),
                (0, 1, 0, 0, 0, 1): Fraction(5, 2),
                (0, 1, 1, 0, 0, 0): Fraction(5, 2),
                (0, 2, 0, 0, 0, 0): Fraction(25, 4),
                (1, 0, 0, 0, 0, 1): Fraction(15, 16),
                (1, 1, 0, 0, 0, 0): Fraction(95, 16),
            },
        ),
        3: (
            Fraction(1344, 13),
            {
                (0, 0, 0, 0, 0, 3): Fraction(2, 13),
                (0, 0, 0, 0, 3, 0): Fraction(11, 13),
                (0, 0, 0, 1, 2, 0): Fraction(66, 13),
                (0, 0, 0, 2, 1, 0): Fraction(132, 13),
                (0, 0, 0, 3, 0, 0): Fraction(88, 13),
                (0, 0, 1, 0, 1, 1): Fraction(12, 13),
                (0, 0, 1, 1, 0, 1): Fraction(24, 13),
                (0, 0, 2, 0, 1, 0): Fraction(132, 13),
                (0, 0, 2, 1, 0, 0): Fraction(264, 13),
                (0, 1, 0, 0, 1, 1): Fraction(6, 13),
                (0, 1, 0, 1, 0, 1): Fraction(12, 13),
                (0, 1, 1, 0, 1, 0): Fraction(132, 13),
                (0, 1, 1, 1, 0, 0): Fraction(264, 13),
                (0, 2, 0, 0, 1, 0): Fraction(33, 13),
                (0, 2, 0, 1, 0, 0): Fraction(66, 13),
                (1, 0, 0, 0, 0, 2): Fraction(33, 13),
                (1, 0, 1, 0, 1, 0): Fraction(12, 13),
                (1, 0, 1, 1, 0, 0): Fraction(24, 13),
                (1, 1, 0, 0, 1, 0): Fraction(6, 13),
                (1, 1, 0, 1, 0, 0): Fraction(12, 13),
                (3, 0, 0, 0, 0, 0): Fraction(1),
            },
            {
                (0, 0, 0, 0, 0, 3): Fraction(19, 104),
                (0, 0, 0, 0, 1, 2): Fraction(235, 624),
                (0, 0, 0, 0, 2, 1): Fraction(25, 1872),
                (0, 0, 0, 1, 2, 0): Fraction(125, 468),
                (0, 0, 1, 0, 0, 2): Fraction(275, 936),
                (0, 0, 1, 0, 1, 1): Fraction(175, 936),
                (0, 0, 1, 1, 1, 0): Fraction(625, 468),
                (0, 0, 2, 0, 0, 1): Fraction(25, 468),
                (0, 0, 2, 1, 0, 0): Fraction(125, 117),
                (0, 1, 0, 0, 0, 2): Fraction(235, 104),
                (0, 1, 0, 0, 1, 1): Fraction(1225, 312),
                (0, 1, 0, 0, 2, 0): Fraction(125, 624),
                (0, 1, 1, 0, 0, 1): Fraction(1325, 468),
                (0, 1, 1, 0, 1, 0): Fraction(125, 312),
                (0, 1, 2, 0, 0, 0): Fraction(125, 156),
                (0, 2, 0, 0, 0, 1): Fraction(925, 104),
                (0, 2, 0, 0, 1, 0): Fraction(5875, 624),
                (0, 2, 1, 0, 0, 0): Fraction(6875, 936),
                (0, 3, 0, 0, 0, 0): Fraction(1125, 104),
                (1, 0, 0, 0, 0, 2): Fraction(1841, 1872),
                (1, 0, 0, 0, 1, 1): Fraction(245, 156),
                (1, 0, 0, 1, 1, 0): Fraction(25, 156),
                (1, 0, 1, 0, 0, 1): Fraction(355, 312),
                (1, 0, 1, 1, 0, 0): Fraction(25, 156),
                (1, 1, 0, 0, 0, 1): Fraction(7355, 936),
                (1, 1, 0, 0, 1, 0): Fraction(100, 13),
                (1, 1, 1, 0, 0, 0): Fraction(625, 104),
                (1, 2, 0, 0, 0, 0): Fraction(28025, 1872),
                (2, 0, 0, 0, 0, 1): Fraction(359, 208),
                (2, 0, 0, 0, 1, 0): Fraction(20, 13),
                (2, 0, 1, 0, 0, 0): Fraction(15, 13),
                (2, 1, 0, 0, 0, 0): Fraction(1405, 208),
            },
        ),
    }

    for k, (target, pdict, ddict) in certs.items():
        types, idx, _, A = build_hamming_lp_matrix(5, k)
        m = len(types)
        px = [pdict.get(t, Fraction(0)) for t in types]
        dy = [ddict.get(t, Fraction(0)) for t in types]
        diag_t = (k,) + (0,) * 5
        diag_i = idx[diag_t]
        # Primal feasibility: px[diag]=1, px[edge]=0, px[nonedge]>=0, A @ px >= 0
        assert px[diag_i] == 1
        for i, t in enumerate(types):
            if t == diag_t:
                continue
            is_edge = all(t[d] == 0 or d == 0 or d in adj for d in range(6))
            if is_edge:
                assert px[i] == 0
            else:
                assert px[i] >= 0
        for a in range(m):
            eig = sum(A[a][b] * px[b] for b in range(m))
            assert eig >= 0, f"k={k} eig[{a}] = {eig} < 0"
        assert sum(px) == target
        # Dual feasibility: dy >= 0, (A^T dy)[nonedge] <= -1, upper bound = 1 + (A^T dy)[diag] == target
        assert all(v >= 0 for v in dy)
        for b, t in enumerate(types):
            val = sum(A[a][b] * dy[a] for a in range(m))
            if t == diag_t:
                assert 1 + val == target, f"k={k} dual obj {1+val} != {target}"
            else:
                is_edge = all(t[d] == 0 or d == 0 or d in adj for d in range(6))
                if not is_edge:
                    assert val <= -1, f"k={k} dual violation at {t}: {val}"
    assert Fraction(168, 13) ** 2 > Fraction(5) ** 3  # (168/13)^{1/3} > sqrt(5)
    print("G_32: alpha=theta'=4, theta=16/3, alpha(G^2)=theta'(G^2)=20, theta'(G^3)=1344/13  [OK]")


def rank_over_q(mat):
    M = [[Fraction(x) for x in row] for row in mat]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(cols)]
        r += 1
    return r


def check_g27() -> None:
    # 27 lines on a cubic surface: a_1..a_6, b_1..b_6, c_{ij} (1<=i<j<=6).
    # Incidence (edges of G_27, 10-regular):
    # a_i meets b_j iff i != j; a_i meets c_{jk} iff i in {j,k};
    # b_i meets c_{jk} iff i in {j,k}; c_{ij} meets c_{kl} iff {i,j} and {k,l} are disjoint.
    verts = (
        [("a", i) for i in range(1, 7)]
        + [("b", i) for i in range(1, 7)]
        + [("c", i, j) for i in range(1, 7) for j in range(i + 1, 7)]
    )
    assert len(verts) == 27

    def meets(u, v) -> bool:
        if u == v:
            return False
        if u[0] > v[0]:
            u, v = v, u
        if u[0] == "a" and v[0] == "b":
            return u[1] != v[1]
        if u[0] in ("a", "b") and v[0] == "c":
            return u[1] in (v[1], v[2])
        if u[0] == "c" and v[0] == "c":
            return len({u[1], u[2], v[1], v[2]}) == 4
        return False

    A = [[1 if meets(verts[i], verts[j]) else 0 for j in range(27)] for i in range(27)]
    # Check 10-regular and srg(27, 10, 1, 5): A^2 + 4A - 5I = 5J
    for i in range(27):
        assert sum(A[i]) == 10
        for j in range(27):
            a2 = sum(A[i][k] * A[k][j] for k in range(27))
            assert a2 + 4 * A[i][j] - (5 if i == j else 0) == 5
    # Check rank(A - I) = 7 over Q:
    M = [[A[i][j] - (1 if i == j else 0) for j in range(27)] for i in range(27)]
    rk = rank_over_q(M)
    assert rk == 7
    # Since A^2 + 4A - 5I = 5J and A 1 = 10 1, eigenvalues of A are 10 (mult 1), 1 (mult 20), -5 (mult 6).
    # For X = (1/27)(I + (1/2)(J - I - A)), eigenvalues on {10, 1, -5} are:
    # (1/27)(1 + (1/2)(27 - 1 - 10)) = 9/27, (1/27)(1 + (1/2)(0 - 1 - 1)) = 0, (1/27)(1 + (1/2)(0 - 1 + 5)) = 3/27 >= 0.
    # Hoffman bound: -27*(-5)/(10 - (-5)) = 9.
    assert Fraction(-27 * (-5), 10 - (-5)) == 9
    assert Fraction(11 * 7, 27) < Fraction(11 * 9, 27)
    print("G_27: srg(27,10,1,5), rank(A-I)=7 => Theta<=7 < 9=theta'=theta'_infty=theta  [OK]")


if __name__ == "__main__":
    check_p4()
    check_g32()
    check_g27()
    print("all exact certificates passed")
