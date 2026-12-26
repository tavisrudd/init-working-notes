"""Deterministic exact checks for triangle-free Lovasz theta extremals.

Uses only the Python standard library (exact integer and rational arithmetic,
plus floating-point sanity checks for explicit real upper bounds and the
degree-4 spectral barrier).

Checks:
  1. Algebraic identities behind tr(X(2X-3I)^2) = n, the pointwise bound
     lam*(2*lam-3)^2 * y_i^2 <= 1, the Bessel factorization, and the explicit
     global bounds on theta(G_bar) and Delta_n (2 <= n <= 10000).
  2. Parameter family srg(2r^2(2r+3), r(2r+1), 0, r): closed-form eigenvalue
     multiplicities f = (8r^3+12r^2-2r-3)/3 and g = 2r(r+1)(2r+1)/3,
     integrality, strict Krein gaps, and absolute bounds for 1 <= r <= 1000,
     reporting r = 1..5.
  3. Explicit graphs: K_2 (both signs), C_5 (exact in Q(sqrt(5))),
     Petersen srg(10,3,0,1) (r=1) and Petersen U K_1 (n=11),
     Gewirtz srg(56,10,0,2) (r=2, plus sign-flip check on sum norm),
     Clebsch srg(16,5,0,2) and Higman-Sims srg(100,22,0,6) (strict inequality),
     Hoffman-Singleton srg(50,7,0,1) (girth >= 5), and K_3 (C_4-free with a
     triangle).
  4. Degree-4 trace identities and bounds for C_4-free and girth >= 5 graphs,
     plus numerical check of the continuous degree-4 barrier spectrum.
  5. Exact cubic identity (unordered edges coefficient 4, triangles -12) and
     weighted Mantel supersaturation bound on 7 graphs x 10 deterministic
     vectors, plus complete-bipartite zero-locus checks on C_5 and Petersen.

Replay (from this directory):
  python3 verify_theta.py
Check against recorded output:
  python3 verify_theta.py --check
Expected last line:
  ALL PASS
"""
from fractions import Fraction as F
from itertools import combinations, product
import pathlib
import sys


def check_srg(A):
    n = len(A)
    k = sum(A[0])
    lam, mu = set(), set()
    for i in range(n):
        assert sum(A[i]) == k and A[i][i] == 0
        for j in range(n):
            assert A[i][j] == A[j][i] and A[i][j] in (0, 1)
            if i != j:
                c = sum(A[i][t] & A[j][t] for t in range(n))
                (lam if A[i][j] else mu).add(c)
    assert len(lam) == len(mu) == 1
    return n, k, lam.pop(), mu.pop()


def matmul(A, B):
    n = len(A)
    Bt = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in Bt] for row in A]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def has_c4(A):
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            if sum(A[i][t] & A[j][t] for t in range(n)) >= 2:
                return True
    return False


def has_triangle(A):
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                for t in range(j + 1, n):
                    if A[i][t] and A[j][t]:
                        return True
    return False


def pg24_lines_and_hyperoval_class():
    # PG(2,4) over GF(4) = {0,1,2,3} with addition = xor.
    mul = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
    pts = (
        [(1, a, b) for a in range(4) for b in range(4)]
        + [(0, 1, a) for a in range(4)]
        + [(0, 0, 1)]
    )
    dot = lambda u, v: mul[u[0]][v[0]] ^ mul[u[1]][v[1]] ^ mul[u[2]][v[2]]
    lines = [frozenset(i for i, p in enumerate(pts) if dot(p, l) == 0) for l in pts]
    line_of = {}
    for l in lines:
        for a, b in combinations(sorted(l), 2):
            line_of[a, b] = l
    hyp = []

    def ext(s, avail):
        if len(s) == 6:
            hyp.append(frozenset(s))
            return
        if len(s) + len(avail) < 6:
            return
        for t, p in enumerate(avail):
            bad = set().union(*[line_of[q, p] for q in s]) if s else set()
            ext(s + [p], [x for x in avail[t + 1:] if x not in bad])

    ext([], list(range(21)))
    assert len(lines) == 21 and len(hyp) == 168
    cls = [h for h in hyp if len(h & hyp[0]) % 2 == 0]
    assert len(cls) == 56
    return lines, cls


def build_petersen():
    P = list(combinations(range(5), 2))
    return [[int(not (set(a) & set(b))) for b in P] for a in P]


def build_clebsch():
    # Folded 5-cube: GF(2)^4 with edges at Hamming distance 1 or 4.
    return [[int((i ^ j).bit_count() in (1, 4)) for j in range(16)] for i in range(16)]


def build_gewirtz(cls):
    return [[int(not (a & b)) for b in cls] for a in cls]


def build_higman_sims(lines, cls):
    # Steiner system S(3,6,22) on 22 points = PG(2,4) U {21}, 77 blocks.
    blocks = [l | {21} for l in lines] + cls
    assert len(blocks) == 77
    assert {len(a & b) for a, b in combinations(blocks, 2)} == {0, 2}
    A = [[0] * 100 for _ in range(100)]
    for p in range(22):
        A[0][1 + p] = A[1 + p][0] = 1
    for bi, blk in enumerate(blocks):
        u = 23 + bi
        for p in blk:
            A[u][1 + p] = A[1 + p][u] = 1
    for bi in range(77):
        for bj in range(bi + 1, 77):
            if not (blocks[bi] & blocks[bj]):
                A[23 + bi][23 + bj] = A[23 + bj][23 + bi] = 1
    return A


def build_hoffman_singleton():
    # 5 pentagons P_i (0..24) and 5 pentagrams Q_j (25..49).
    n = 50
    A = [[0] * n for _ in range(n)]
    for i in range(5):
        for x in range(5):
            u = 5 * i + x
            for dx in (1, 4):
                A[u][5 * i + (x + dx) % 5] = 1
    for j in range(5):
        for y in range(5):
            u = 25 + 5 * j + y
            for dy in (2, 3):
                A[u][25 + 5 * j + (y + dy) % 5] = 1
    for i in range(5):
        for j in range(5):
            for x in range(5):
                u = 5 * i + x
                v = 25 + 5 * j + (x + i * j) % 5
                A[u][v] = A[v][u] = 1
    return A


def check_polynomial_and_global_bounds(out):
    for b in range(-5, 6):
        assert (1 + b) * (2 * b - 1) ** 2 == 4 * b ** 3 - 3 * b + 1
    for lam, p in product(range(-4, 5), repeat=2):
        assert (1 + lam * (2 * lam - 3) * p) ** 2 - 4 * lam * (lam - 1) ** 2 * p == (
            1 - lam * p
        ) * (1 - lam * (2 * lam - 3) ** 2 * p)
    for lam, z in product(range(-4, 5), repeat=2):
        a = lam - 1
        assert (1 - 2 * a) * z * z + 2 * a * z - 1 == (z - 1) * (1 - (2 * lam - 3) * z)
    for t in range(1, 10):
        nn = 4 * t ** 3
        L_ex = t * (2 * t + 1)
        assert 2 * L_ex ** 3 - 3 * nn * L_ex == nn ** 2 + nn // 2
        assert L_ex * L_ex > nn // 2
    for n in range(2, 10001):
        t0 = (n / 4.0) ** (1.0 / 3.0)
        lam_hi = t0 + 1.0 + 1.0 / (4.0 * t0)
        assert lam_hi > 1.5
        assert lam_hi * (2 * lam_hi - 3) ** 2 > n
        L_hi = 2.0 * t0 * t0 + t0
        assert L_hi * L_hi > n / 2.0
        assert 2 * L_hi ** 3 - 3 * n * L_hi > n ** 2
    out("1. Polynomial identities and explicit global bounds PASS for 2 <= n <= 10000")


def check_srg_family(out):
    for r in range(1, 1001):
        n = 2 * r * r * (2 * r + 3)
        k = r * (2 * r + 1)
        s = -2 * r
        f_num = 8 * r ** 3 + 12 * r ** 2 - 2 * r - 3
        g_num = 2 * r * (r + 1) * (2 * r + 1)
        assert f_num % 3 == 0 and g_num % 3 == 0
        f = f_num // 3
        g = g_num // 3
        assert 1 + f + g == n and f > g > 0
        assert k + f * r + g * s == 0
        assert k * (k - 1) == (n - k - 1) * r
        # Strict Krein inequalities and exact gaps
        assert (r + 1) * (k + r + 2 * r * s) == -2 * r * (r * r - 1) <= 0 < (k + r) * (s + 1) ** 2
        assert (s + 1) * (k + s + 2 * r * s) == r * (4 * r * r - 1)
        assert (k + s) * (r + 1) ** 2 - (s + 1) * (k + s + 2 * r * s) == r ** 3 * (2 * r - 1) > 0
        # Strict absolute bounds
        assert 2 * n < f * (f + 3) and 2 * n < g * (g + 3)
        if r <= 5:
            lam = F(2 * r + 3, 2)
            L = r * (2 * r + 3)
            assert lam * (2 * lam - 3) ** 2 == n and n * lam == L * L
            assert 2 * L ** 3 - 3 * n * L == n ** 2
            out(f"2. Family r={r}: srg({n}, {k}, 0, {r}), f={f}, g={g}, lam1={lam}, L={L}")
    out("2. Family srg(2r^2(2r+3), r(2r+1), 0, r): f=(8r^3+12r^2-2r-3)/3, Krein, absolute bounds PASS for 1 <= r <= 1000")


def scaled_trace_identity(A, m):
    # X = I + A/m => X_int = m*I + A, (2X-3I)_int = 2*A - m*I; tr(X(2X-3I)^2) = tr(X_int * M_int^2) / m^3.
    n = len(A)
    X_int = [[A[i][j] + (m if i == j else 0) for j in range(n)] for i in range(n)]
    M_int = [[2 * A[i][j] - (m if i == j else 0) for j in range(n)] for i in range(n)]
    tr_num = trace(matmul(X_int, matmul(M_int, M_int)))
    assert tr_num == n * m ** 3
    return F(tr_num, m ** 3)


def check_srg_spectral_identity(A, r_eig, s_eig, mu):
    # (A - r_eig*I)(A - s_eig*I) = mu*J
    n = len(A)
    A2 = matmul(A, A)
    for i in range(n):
        for j in range(n):
            val = A2[i][j] - (r_eig + s_eig) * A[i][j] + (r_eig * s_eig if i == j else 0)
            assert val == mu


def check_explicit_graphs(out):
    # K_2 with both sign choices
    k2 = [[0, 1], [1, 0]]
    assert not has_triangle(k2)
    for sgn in (1, -1):
        X = [[1, sgn], [sgn, 1]]
        M = [[2 * X[i][j] - 3 * (i == j) for j in range(2)] for i in range(2)]
        assert trace(matmul(X, matmul(M, M))) == 2
        assert sum(X[i][j] for i in range(2) for j in range(2)) == (4 if sgn == 1 else 0)
    out("3. K_2: exact tr(X(2X-3I)^2)=2, lam1=2, lam1*(2*lam1-3)^2=2, L=2 (aligned) / 0 (negated)")

    # C_5 exact in Q(sqrt(5)): represent u + v*sqrt(5) as (u, v)
    def q5_add(a, b): return (a[0] + b[0], a[1] + b[1])
    def q5_mul(a, b): return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    lam_c5 = [(F(0), F(1))] + [(F(5, 2), F(-1, 2))] * 2 + [(F(0), F(0))] * 2
    s_c5 = (F(0), F(0))
    for lam in lam_c5:
        t = q5_add(q5_mul((F(2), F(0)), lam), (F(-3), F(0)))
        s_c5 = q5_add(s_c5, q5_mul(lam, q5_mul(t, t)))
    assert s_c5 == (F(5), F(0))
    # Pointwise value at lam1 = sqrt(5), y_i^2 = 1/5: (29 - 12*sqrt(5))/sqrt(5) = -12 + (29/5)*sqrt(5) < 1
    pw_c5 = (F(-12), F(29, 5))
    assert (F(29, 5)) ** 2 * 5 < (F(13)) ** 2  # (29/5)*sqrt(5) < 13 => pw_c5 < 1
    # Degree-4 trace check for C_5 with X_{ij} = (sqrt(5)-1)/2 on edges
    inv_phi = (F(-1, 2), F(1, 2))
    inv_phi2 = q5_mul(inv_phi, inv_phi)
    inv_phi4 = q5_mul(inv_phi2, inv_phi2)
    b_c5 = [(F(-1), F(1))] + [q5_add((F(5, 2), F(-1, 2)), (F(-1), F(0)))] * 2 + [(F(-1), F(0))] * 2
    tr_b2 = (F(0), F(0))
    tr_b4 = (F(0), F(0))
    for bi in b_c5:
        b2 = q5_mul(bi, bi)
        tr_b2 = q5_add(tr_b2, b2)
        tr_b4 = q5_add(tr_b4, q5_mul(b2, b2))
    a_c5 = q5_mul((F(2), F(0)), inv_phi2)
    rhs_c5 = q5_add(q5_mul((F(10), F(0)), q5_mul(a_c5, a_c5)), q5_mul((F(-10), F(0)), inv_phi4))
    assert tr_b4 == rhs_c5
    diff_c5 = q5_add(q5_mul((F(2), F(0)), tr_b2), (-tr_b4[0], -tr_b4[1]))
    # 2*tr(B^2) - tr(B^4) = -75 + 35*sqrt(5) > 0 since 5*35^2 = 6125 > 5625 = 75^2
    assert diff_c5 == (F(-75), F(35)) and 5 * diff_c5[1] ** 2 > diff_c5[0] ** 2
    out(f"3. C_5: Q(sqrt(5)) tr(X(2X-3I)^2)={s_c5[0]}, tr(B^4)={tr_b4} (exact 2*sum(a^2)-sum(X^4)), tr(B^4)<2*tr(B^2)")

    lines, cls = pg24_lines_and_hyperoval_class()
    pet = build_petersen()
    gew = build_gewirtz(cls)
    cleb = build_clebsch()
    hs = build_higman_sims(lines, cls)
    hosi = build_hoffman_singleton()

    # Equality-family realizations: Petersen (r=1) and Gewirtz (r=2)
    for name, A, r, length in (("Petersen", pet, 1, 5), ("Gewirtz", gew, 2, 14)):
        n, k, l_srg, mu = check_srg(A)
        assert (n, k, l_srg, mu) == (2 * r * r * (2 * r + 3), r * (2 * r + 1), 0, r)
        assert not has_triangle(A)
        check_srg_spectral_identity(A, r, -2 * r, r)
        tr_id = scaled_trace_identity(A, 2 * r)
        lam = 1 + F(k, 2 * r)
        assert lam == F(2 * r + 3, 2) and lam * (2 * lam - 3) ** 2 == n
        assert lam * (2 * lam - 3) ** 2 * F(1, n) == 1
        assert n * lam == length * length and length == r * (2 * r + 3)
        assert 2 * length ** 3 - 3 * n * length == n ** 2
        # Sign-flip check: flipping vertex 0 strictly reduces 1^T D X D 1 below n*lam
        s = [-1] + [1] * (n - 1)
        quad_flip = sum(s[i] * s[j] * (F(A[i][j], 2 * r) + (i == j)) for i in range(n) for j in range(n))
        assert quad_flip < n * lam
        out(f"3. {name}: srg{(n, k, l_srg, mu)}, tr={tr_id}, lam1={lam}, g(lam1)={n}, L={length}, flip_quad={quad_flip}<{n*lam}")

    # Disconnected triangle-free graph: Petersen U K_1 (n=11, lam=5/2)
    pet_k1 = [row + [0] for row in pet] + [[0] * 11]
    assert not has_triangle(pet_k1)
    assert scaled_trace_identity(pet_k1, 2) == 11
    assert F(5, 2) * (2 * F(5, 2) - 3) ** 2 * F(1, 10) == 1
    out("3. Petersen U K_1: n=11, tr=11, lam1=5/2, g(lam1)=10<11, max pointwise=1 (tight on Petersen)")

    # Non-extremal triangle-free SRGs: Clebsch and Higman-Sims
    for name, A, params, r_eig, s_eig in (
        ("Clebsch", cleb, (16, 5, 0, 2), 1, -3),
        ("Higman-Sims", hs, (100, 22, 0, 6), 2, -8),
    ):
        n, k, l_srg, mu = check_srg(A)
        assert (n, k, l_srg, mu) == params
        assert not has_triangle(A)
        check_srg_spectral_identity(A, r_eig, s_eig, mu)
        m = -s_eig
        tr_id = scaled_trace_identity(A, m)
        lam = 1 + F(k, m)
        gval = lam * (2 * lam - 3) ** 2
        assert gval < n and gval * F(1, n) < 1
        out(f"3. {name}: srg{params}, tr={tr_id}, lam1={lam}, g(lam1)={gval}<{n}, c4={has_c4(A)}")

    # Degree-4 trace identities and bounds on girth >= 5 (Petersen, Hoffman-Singleton) and C_4-free K_3
    assert check_srg(hosi) == (50, 7, 0, 1)
    assert not has_triangle(hosi) and not has_c4(hosi)
    check_srg_spectral_identity(hosi, 2, -3, 1)
    assert scaled_trace_identity(hosi, 3) == 50
    for name, A, m in (("Petersen", pet, 2), ("Hoffman-Singleton", hosi, 3)):
        assert not has_triangle(A) and not has_c4(A)
        n = len(A)
        B = [[F(A[i][j], m) for j in range(n)] for i in range(n)]
        B2 = matmul(B, B)
        B4 = matmul(B2, B2)
        a = [sum(B[i][j] ** 2 for j in range(n)) for i in range(n)]
        s4 = sum(B[i][j] ** 4 for i in range(n) for j in range(n))
        assert max(a) <= 1
        assert trace(B4) == 2 * sum(x * x for x in a) - s4
        assert trace(B4) <= 2 * trace(B2)
        out(f"4. {name} (girth>=5): a_max={max(a)}<=1, tr(B^4)={trace(B4)}<=2*tr(B^2)={2*trace(B2)}")

    k3 = [[int(i != j) for j in range(3)] for i in range(3)]
    assert has_triangle(k3) and not has_c4(k3)
    Bk3 = [[F(k3[i][j]) for j in range(3)] for i in range(3)]
    B2k3 = matmul(Bk3, Bk3)
    B4k3 = matmul(B2k3, B2k3)
    ak3 = [sum(Bk3[i][j] ** 2 for j in range(3)) for i in range(3)]
    s4k3 = sum(Bk3[i][j] ** 4 for i in range(3) for j in range(3))
    assert max(ak3) == 2
    assert trace(B4k3) == 2 * sum(x * x for x in ak3) - s4k3 == 18 <= 4 * trace(B2k3) == 24
    out("4. K_3 (C_4-free with triangle): a_max=2, tr(B^4)=18<=4*tr(B^2)=24")

    # Degree-4 barrier continuous spectrum: b_1 = t = n^(1/4)-1, weight p at u in (1/2,1), weight q at -1
    for n in (100, 10000, 100000000):
        t = n ** 0.25 - 1.0
        rho = (t ** 3 - t) / (n - 1.0 - t)
        assert 0.0 < rho < 0.25
        u = 0.5 * (1.0 + (1.0 - 4.0 * rho) ** 0.5)
        p = (n - 1.0 - t) / (1.0 + u)
        q = n - 1.0 - p
        assert p > 0.0 and q > 0.0 and 0.5 < u < 1.0
        s1 = t + p * u - q
        s2 = t ** 2 + p * u ** 2 + q
        s3 = t ** 3 + p * u ** 3 - q
        s4 = t ** 4 + p * u ** 4 + q
        assert abs(s1) < 1e-7 and abs(s3) < 1e-7
        assert s2 < n and s4 - 2.0 * s2 < 0.0
    out("4. Degree-4 barrier spectrum PASS at n=100, 10^4, 10^8 (s1=s3=0, s2<n, s4<2*s2)")

    return pet


def check_cubic_identity(pet, out):
    c5 = [[int((i - j) % 5 in (1, 4)) for j in range(5)] for i in range(5)]
    nonreg_tf6 = [
        [0, 1, 1, 0, 0, 0],
        [1, 0, 0, 1, 1, 0],
        [1, 0, 0, 1, 0, 1],
        [0, 1, 1, 0, 0, 0],
        [0, 1, 0, 0, 0, 1],
        [0, 0, 1, 0, 1, 0],
    ]
    assert not has_triangle(nonreg_tf6)
    k3 = [[int(i != j) for j in range(3)] for i in range(3)]
    k4 = [[int(i != j) for j in range(4)] for i in range(4)]
    k4e = [[int(i != j and (i, j) not in ((0, 3), (3, 0))) for j in range(4)] for i in range(4)]
    w5 = [[0] + [1] * 5] + [[1] + [int((i - j) % 5 in (1, 4)) for j in range(5)] for i in range(5)]

    for name, A in (
        ("C_5", c5),
        ("Petersen", pet),
        ("nonreg_tf6", nonreg_tf6),
        ("K_3", k3),
        ("K_4", k4),
        ("K_4-e", k4e),
        ("W_5", w5),
    ):
        n = len(A)
        for seed_idx in range(10):
            x = [F((3 * seed_idx + 5 * i + 7) % 13 - 6) for i in range(n)]
            S = sum(x)
            s = [sum(A[i][j] * x[j] for j in range(n)) for i in range(n)]
            q = S * S - 2 * sum(x[i] * s[i] for i in range(n))
            sos = sum(x[i] * (S - 2 * s[i]) ** 2 for i in range(n))
            k2k1 = sum(
                x[i] * x[j] * x[t]
                for j, t in combinations(range(n), 2) if A[j][t]
                for i in range(n) if i not in (j, t) and not A[i][j] and not A[i][t]
            )
            tris = sum(
                x[i] * x[j] * x[t]
                for i, j, t in combinations(range(n), 3) if A[i][j] and A[j][t] and A[i][t]
            )
            assert S * q == sos + 4 * k2k1 - 12 * tris
        # Uniform nonnegative vector: Mantel supersaturation T >= n*(4e - n^2)/12
        e = sum(A[i][j] for i in range(n) for j in range(n)) // 2
        T = sum(1 for i, j, t in combinations(range(n), 3) if A[i][j] and A[j][t] and A[i][t])
        assert 12 * T >= n * (4 * e - n * n)

    # Zero-locus check on C_5 (edge K_{1,1}) and Petersen (star K_{1,3})
    x_c5 = [F(1, 2), F(1, 2), F(0), F(0), F(0)]
    S = sum(x_c5)
    assert S * (S * S - 2 * sum(x_c5[i] * c5[i][j] * x_c5[j] for i in range(5) for j in range(5))) == 0
    nbrs = [j for j in range(10) if pet[0][j]]
    x_pet = [F(1, 2)] + [F(1, 6) if j in nbrs else F(0) for j in range(1, 10)]
    S = sum(x_pet)
    assert S * (S * S - 2 * sum(x_pet[i] * pet[i][j] * x_pet[j] for i in range(10) for j in range(10))) == 0
    out("5. Cubic SOS identity (coeff 4 unordered edges, -12 triangles) & Mantel supersaturation PASS on 7 graphs x 10 vectors")


def main():
    lines = []
    out = lines.append
    check_polynomial_and_global_bounds(out)
    check_srg_family(out)
    pet = check_explicit_graphs(out)
    check_cubic_identity(pet, out)
    lines.append("ALL PASS")
    text = "\n".join(lines) + "\n"
    if "--check" in sys.argv[1:]:
        ref = pathlib.Path(__file__).with_suffix(".txt").read_text()
        if text != ref:
            print("MISMATCH vs verify_theta.txt")
            sys.exit(1)
        print("CHECK OK (matches verify_theta.txt byte-for-byte)")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
