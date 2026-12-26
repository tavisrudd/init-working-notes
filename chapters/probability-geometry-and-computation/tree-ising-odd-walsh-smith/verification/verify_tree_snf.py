#!/usr/bin/env python3
"""
Deterministic pure-Python verification script for the chapter
"Exact Local Smith Invariant Factors and Dyadic Branching of Tree Ising Odd-Walsh Interfaces".

Uses only the Python 3 standard library (exact integer/rational arithmetic for all Smith normal
form, rank, valuation, and matrix-identity checks, with unimodular certificates U * M * V = S
verified on every SNF call, plus Jacobi eigensolver with residual checks for 4x4 real singular
values and condition numbers).

Replay:
  python3 verify_tree_snf.py --check
"""
from fractions import Fraction
from functools import reduce
import itertools
import math
from math import gcd, log
import sys


# ---------------------------------------------------------------------------
# Exact integer and p-adic linear algebra (pure Python stdlib)
# ---------------------------------------------------------------------------

def vp_int(n: int, p: int) -> int:
    n = abs(n)
    if n == 0:
        raise ValueError("p-adic valuation of 0")
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def vp_frac(q: Fraction, p: int) -> int:
    if q == 0:
        raise ValueError("p-adic valuation of 0")
    return vp_int(q.numerator, p) - vp_int(q.denominator, p)


def mat_mul_int(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_mul_frac(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0])
    return [[sum((A[i][t] * B[t][j] for t in range(k)), Fraction(0)) for j in range(n)] for i in range(m)]


def det_int(M) -> int:
    """Exact Bareiss fraction-free determinant of a square integer matrix."""
    n = len(M)
    if n == 0:
        return 1
    A = [row[:] for row in M]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap_row = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    swap_row = i
                    break
            if swap_row is None:
                return 0
            A[k], A[swap_row] = A[swap_row], A[k]
            sign = -sign
        pivot = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * pivot - A[i][k] * A[k][j]) // prev_pivot
            A[i][k] = 0
        prev_pivot = pivot
    return sign * A[n - 1][n - 1]


def smith_normal_form_certified(M_in):
    """
    Compute the exact integer Smith normal form S = U * M_in * V of an m x n integer matrix,
    returning (diag_entries, U, V, S) and certifying:
      1. U * M_in * V == S exactly,
      2. |det(U)| == 1 and |det(V)| == 1,
      3. S is diagonal with nonnegative entries d_1 | d_2 | ... | d_r, followed by zeros.
    """
    m = len(M_in)
    n = len(M_in[0])
    A = [row[:] for row in M_in]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def swap_rows(i, j):
        if i != j:
            A[i], A[j] = A[j], A[i]
            U[i], U[j] = U[j], U[i]

    def swap_cols(i, j):
        if i != j:
            for r in range(m):
                A[r][i], A[r][j] = A[r][j], A[r][i]
            for r in range(n):
                V[r][i], V[r][j] = V[r][j], V[r][i]

    def neg_row(i):
        A[i] = [-x for x in A[i]]
        U[i] = [-x for x in U[i]]

    def add_row(dst, src, factor):
        if factor != 0:
            for c in range(n):
                A[dst][c] += factor * A[src][c]
            for c in range(m):
                U[dst][c] += factor * U[src][c]

    def add_col(dst, src, factor):
        if factor != 0:
            for r in range(m):
                A[r][dst] += factor * A[r][src]
            for r in range(n):
                V[r][dst] += factor * V[r][src]

    k = 0
    lim = min(m, n)
    while k < lim:
        # Find smallest nonzero entry in submatrix A[k:, k:]
        best = None
        for i in range(k, m):
            for j in range(k, n):
                val = abs(A[i][j])
                if val > 0 and (best is None or val < best[0]):
                    best = (val, i, j)
        if best is None:
            break
        _, bi, bj = best
        swap_rows(k, bi)
        swap_cols(k, bj)
        if A[k][k] < 0:
            neg_row(k)

        # Reduce row k and column k until A[k][k] divides every entry in submatrix
        while True:
            # Clear column k below row k
            changed = False
            for i in range(k + 1, m):
                if A[i][k] != 0:
                    q = A[i][k] // A[k][k]
                    add_row(i, k, -q)
                    if A[i][k] != 0:
                        swap_rows(k, i)
                        if A[k][k] < 0:
                            neg_row(k)
                        changed = True
                        break
            if changed:
                continue
            # Clear row k right of col k
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    q = A[k][j] // A[k][k]
                    add_col(j, k, -q)
                    if A[k][j] != 0:
                        swap_cols(k, j)
                        if A[k][k] < 0:
                            neg_row(k)
                        changed = True
                        break
            if changed:
                continue
            # Check divisibility of remaining submatrix by A[k][k]
            bad = None
            piv = A[k][k]
            for i in range(k + 1, m):
                for j in range(k + 1, n):
                    if A[i][j] % piv != 0:
                        bad = (i, j)
                        break
                if bad is not None:
                    break
            if bad is not None:
                add_row(k, bad[0], 1)
                continue
            break

        if A[k][k] < 0:
            neg_row(k)
        k += 1

    # Certify unimodular equivalence U * M_in * V == A
    prod_mat = mat_mul_int(mat_mul_int(U, M_in), V)
    assert prod_mat == A, "SNF certificate mismatch U * M * V != S"
    assert abs(det_int(U)) == 1, "Left multiplier U is not unimodular"
    assert abs(det_int(V)) == 1, "Right multiplier V is not unimodular"
    diag = []
    for i in range(m):
        for j in range(n):
            if i != j:
                assert A[i][j] == 0, "SNF off-diagonal entry nonzero"
            elif A[i][i] != 0:
                assert A[i][i] > 0
                diag.append(A[i][i])
    for idx in range(len(diag) - 1):
        assert diag[idx + 1] % diag[idx] == 0, "SNF divisibility chain failed"
    return diag, U, V, A


def p_adic_snf(M_frac, p: int):
    """Exact p-adic Smith invariant exponents of a rational matrix M_frac over Z_(p)."""
    denoms = [x.denominator for row in M_frac for x in row]
    L = reduce(lambda a, b: a * b // gcd(a, b), denoms, 1)
    M_int = [[int(x * L) for x in row] for row in M_frac]
    diag, _, _, _ = smith_normal_form_certified(M_int)
    vL = vp_int(L, p)
    return sorted(vp_int(d, p) - vL for d in diag)


def rank_mod_p(M_int, p: int) -> int:
    """Exact rank of an integer matrix over F_p."""
    m = len(M_int)
    n = len(M_int[0])
    A = [[x % p for x in row] for row in M_int]
    r = 0
    for col in range(n):
        piv = None
        for row in range(r, m):
            if A[row][col] != 0:
                piv = row
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][col], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for row in range(m):
            if row != r and A[row][col] != 0:
                fac = A[row][col]
                A[row] = [(A[row][j] - fac * A[r][j]) % p for j in range(n)]
        r += 1
    return r


def rank_rational(M_frac) -> int:
    """Exact rank of a rational matrix over Q."""
    m = len(M_frac)
    n = len(M_frac[0])
    A = [row[:] for row in M_frac]
    r = 0
    for col in range(n):
        piv = None
        for row in range(r, m):
            if A[row][col] != 0:
                piv = row
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = Fraction(1, 1) / A[r][col]
        A[r] = [x * inv for x in A[r]]
        for row in range(m):
            if row != r and A[row][col] != 0:
                fac = A[row][col]
                A[row] = [A[row][j] - fac * A[r][j] for j in range(n)]
        r += 1
    return r


def f2_rank(bitmasks) -> int:
    """Exact F_2-rank of a list of integer bitmasks."""
    basis = []
    for v in bitmasks:
        x = v
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def jacobi_sym_eigenvalues(A_in):
    """
    Pure-Python Jacobi eigensolver for a small real symmetric matrix A_in.
    Certifies orthogonality Q^T Q = I and residual ||Q^T A Q - diag(eigs)||_max < 1e-12.
    """
    n = len(A_in)
    A = [[float(x) for x in row] for row in A_in]
    Q = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(100):
        max_off = 0.0
        p_idx, q_idx = 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > max_off:
                    max_off = abs(A[i][j])
                    p_idx, q_idx = i, j
        if max_off < 1e-15:
            break
        app, aqq, apq = A[p_idx][p_idx], A[q_idx][q_idx], A[p_idx][q_idx]
        if abs(app - aqq) < 1e-30:
            theta = math.pi / 4.0 if apq > 0 else -math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * apq, app - aqq)
        cs = math.cos(theta)
        sn = math.sin(theta)
        for i in range(n):
            if i != p_idx and i != q_idx:
                aip, aiq = A[i][p_idx], A[i][q_idx]
                A[i][p_idx] = A[p_idx][i] = cs * aip + sn * aiq
                A[i][q_idx] = A[q_idx][i] = -sn * aip + cs * aiq
        A[p_idx][p_idx] = cs * cs * app + 2.0 * cs * sn * apq + sn * sn * aqq
        A[q_idx][q_idx] = sn * sn * app - 2.0 * cs * sn * apq + cs * cs * aqq
        A[p_idx][q_idx] = A[q_idx][p_idx] = 0.0
        for i in range(n):
            qip, qiq = Q[i][p_idx], Q[i][q_idx]
            Q[i][p_idx] = cs * qip + sn * qiq
            Q[i][q_idx] = -sn * qip + cs * qiq
    eigs = [A[i][i] for i in range(n)]
    # Verify orthogonality and reconstruction
    scale_a = max(abs(float(x)) for row in A_in for x in row)
    tol = 1e-12 * max(1.0, scale_a)
    for i in range(n):
        for j in range(n):
            dot_q = sum(Q[k][i] * Q[k][j] for k in range(n))
            assert abs(dot_q - (1.0 if i == j else 0.0)) < 1e-12
            rec = sum(Q[i][k] * eigs[k] * Q[j][k] for k in range(n))
            assert abs(rec - float(A_in[i][j])) <= tol
    return sorted(eigs, reverse=True)


def singular_values_float(M):
    """Exact-checked singular values of a small real matrix via M * M^T (or M^T * M)."""
    m = len(M)
    n = len(M[0])
    Mf = [[float(x) for x in row] for row in M]
    if m <= n:
        G = [[sum(Mf[i][k] * Mf[j][k] for k in range(n)) for j in range(m)] for i in range(m)]
    else:
        G = [[sum(Mf[k][i] * Mf[k][j] for k in range(m)) for j in range(n)] for i in range(n)]
    eigs = jacobi_sym_eigenvalues(G)
    return [math.sqrt(max(0.0, ev)) for ev in eigs]


# ---------------------------------------------------------------------------
# Ising boundary matrices for any finite graph G = (V, E) with boundary S
# ---------------------------------------------------------------------------

def ising_odd_walsh_data(n_int: int, s: int, edges, t_map):
    """
    Vertices are indexed 0..n_int-1 (internal U) and n_int..n_int+s-1 (boundary S).
    Returns N, B, N_cfg, Z_omega, H_odd, odd_subsets, omega_cfgs.
    Root boundary spin o is index 0 of S (vertex n_int), fixed to +1 on omega_cfgs.
    """
    n_tot = n_int + s
    odd_subsets = [I for r in range(1, s + 1, 2) for I in itertools.combinations(range(s), r)]
    omega_cfgs = [(1,) + tail for tail in itertools.product([-1, 1], repeat=s - 1)]
    int_cfgs = list(itertools.product([-1, 1], repeat=n_int))
    inv_u = Fraction(1, 2 ** n_int)

    Z_omega = {}
    N_cfg = [[Fraction(0) for _ in omega_cfgs] for _ in range(n_tot)]

    for col_idx, sc in enumerate(omega_cfgs):
        z_acc = Fraction(0)
        nu_acc = [Fraction(0)] * n_tot
        for ic in int_cfgs:
            full = ic + sc
            w = Fraction(1)
            for (u, v) in edges:
                w *= (1 + t_map[(u, v)] * full[u] * full[v])
            z_acc += w
            for v in range(n_tot):
                nu_acc[v] += full[v] * w
        Z_omega[sc] = z_acc * inv_u
        for v in range(n_tot):
            N_cfg[v][col_idx] = nu_acc[v] * inv_u

    H_odd = []
    for sc in omega_cfgs:
        row = []
        for I in odd_subsets:
            chi = 1
            for idx in I:
                chi *= sc[idx]
            row.append(Fraction(chi))
        H_odd.append(row)

    # Verify H_odd^T * H_odd = 2^(s-1) * I
    m_sz = len(omega_cfgs)
    for i in range(m_sz):
        for j in range(m_sz):
            dot = sum((H_odd[k][i] * H_odd[k][j] for k in range(m_sz)), Fraction(0))
            assert dot == (Fraction(m_sz) if i == j else Fraction(0))

    scale = Fraction(1, m_sz)
    N_mat = [[scale * x for x in row] for row in mat_mul_frac(N_cfg, H_odd)]

    if all(Z_omega[sc] != 0 for sc in omega_cfgs):
        F_cfg = [[N_cfg[v][j] / Z_omega[omega_cfgs[j]] for j in range(m_sz)] for v in range(n_tot)]
        B_mat = [[scale * x for x in row] for row in mat_mul_frac(F_cfg, H_odd)]
    else:
        B_mat = None

    return N_mat, B_mat, N_cfg, Z_omega, H_odd, odd_subsets, omega_cfgs


def full_vertex_tree_correlation(n_tot: int, edges, t_map):
    """Exact full-vertex tree correlation matrix M_{V,V}[u][v] = prod_{e in path(u,v)} t_e."""
    adj = [[] for _ in range(n_tot)]
    for (u, v) in edges:
        w = t_map[(u, v)]
        adj[u].append((v, w))
        adj[v].append((u, w))
    M = [[Fraction(0)] * n_tot for _ in range(n_tot)]
    for src in range(n_tot):
        M[src][src] = Fraction(1)
        stack = [(src, -1, Fraction(1))]
        while stack:
            u, par, prod_val = stack.pop()
            for v, w in adj[u]:
                if v != par:
                    nxt = prod_val * w
                    M[src][v] = nxt
                    stack.append((v, u, nxt))
    return M


def dyadic_prediction(edges, desc_masks, t_map):
    """Compute the exact p=2 Smith exponents predicted by the binary-matroid branching theorem."""
    w_map = {e: vp_frac(1 - t_map[e] ** 2, 2) for e in edges}
    deltas = [0]
    for k in range(1, len(edges) + 1):
        best = min(
            sum(w_map[e] for e in J) + k - f2_rank([desc_masks[e] for e in J])
            for J in itertools.combinations(edges, k)
        )
        deltas.append(best)
    return sorted([0] + [deltas[k] - deltas[k - 1] for k in range(1, len(edges) + 1)])


# ---------------------------------------------------------------------------
# Verification sections
# ---------------------------------------------------------------------------

def check_section1_plucker_and_hadamard():
    print("=== SECTION 1: Exterior-power Plucker L2 height & Hadamard H_2 ===")
    M_rect = [[2, 4, 6], [4, 14, 18]]
    d, _, _, _ = smith_normal_form_certified(M_rect)
    assert d == [2, 6]
    svals = singular_values_float(M_rect)
    for k in [1, 2]:
        Dk = math.prod(d[:k])
        Pk = math.prod(svals[:k])
        assert Dk <= Pk + 1e-12
    minors = [det_int([[M_rect[r][c] for c in cols] for r in range(2)]) for cols in itertools.combinations(range(3), 2)]
    nz = [val for val in minors if val != 0]
    assert nz == [12, 12, -12]
    Delta_r = math.prod(d)
    h2_exact = 0.5 * log(sum((val // Delta_r) ** 2 for val in nz))
    h2_svd = log(math.prod(svals[:2])) - log(Delta_r)
    assert abs(h2_exact - h2_svd) < 1e-12
    assert abs(h2_exact - 0.5 * log(len(nz))) < 1e-12
    # Scale invariance M -> 7 * M
    M_scaled = [[7 * x for x in row] for row in M_rect]
    d_sc, _, _, _ = smith_normal_form_certified(M_scaled)
    svals_sc = singular_values_float(M_scaled)
    h2_sc = log(math.prod(svals_sc[:2])) - log(math.prod(d_sc))
    assert abs(h2_sc - h2_exact) < 1e-12
    print(f"  M_rect: SNF={d}, minors={minors}, N_2={len(nz)}, h2(Lambda^2 M)={h2_exact:.6f} (scale-inv diff={abs(h2_sc - h2_exact):.2e})")

    H2 = [[1, 1], [1, -1]]
    dH, _, _, _ = smith_normal_form_certified(H2)
    svH = singular_values_float(H2)
    assert dH == [1, 2]
    assert dH[-1] > svH[0] + 1e-9
    assert abs(math.prod(dH) - math.prod(svH)) < 1e-12
    print(f"  H_2: SNF={dH}, d_2={dH[-1]} > sigma_1={svH[0]:.6f}, Delta_2={math.prod(dH)} == sigma_1*sigma_2={math.prod(svH):.6f}")


def check_section2_boundary_factorization():
    print("\n=== SECTION 2: Good-prime invariance & denominator-prime rank drop ===")
    # (a) 4-leaf caterpillar at bad prime p=5
    edges_cat4 = [(0, 2), (0, 3), (0, 1), (1, 4), (1, 5)]
    t_cat4 = {
        (0, 2): Fraction(2, 3),
        (0, 3): Fraction(7, 18),
        (0, 1): Fraction(1, 2),
        (1, 4): Fraction(1, 4),
        (1, 5): Fraction(1, 3),
    }
    Nc, Bc, Nc_cfg, Zc, _, _, omega_c = ising_odd_walsh_data(2, 4, edges_cat4, t_cat4)
    v5_Z = [vp_frac(Zc[sc], 5) for sc in omega_c]
    mu5 = max(v5_Z)
    m5 = sum(1 for v in v5_Z if v == mu5)
    assert mu5 >= 1 and m5 >= 1
    # Clear 5-adic denominator of Bc by 5^mu5 (here cancellation gives c_5 = 0 < mu_5 = 1)
    den_prime_to_5 = reduce(lambda a, b: a * b // gcd(a, b), [x.denominator for row in Bc for x in row], 1)
    while den_prime_to_5 % 5 == 0:
        den_prime_to_5 //= 5
    Bc_cleared = [[int(x * (5 ** mu5) * den_prime_to_5) for x in row] for row in Bc]
    r_Q = rank_rational(Bc)
    r_mod5 = rank_mod_p(Bc_cleared, 5)
    assert r_Q == 6 and r_mod5 <= m5
    snf5_N = p_adic_snf(Nc, 5)
    snf5_B = p_adic_snf(Bc, 5)
    c5 = max(0, -min(vp_frac(x, 5) for row in Bc for x in row if x != 0))
    assert snf5_N == [0, 0, 0, 1, 1, 2]
    print(f"  Cat4 bad prime p=5: v_5(Z)={v5_Z}, mu_5={mu5}, c_5={c5}, m_5={m5}, rank_Q(B)={r_Q}, rank_F5(5^mu5 B)={r_mod5} <= m_5={m5}")
    print(f"    SNF_5(N)={snf5_N}, SNF_5(B)={snf5_B}")
    # Good prime p=13 on the same Cat4
    for p_good in [13, 17, 19]:
        if all(vp_frac(t, p_good) == 0 for t in t_cat4.values()) and all(vp_frac(Zc[sc], p_good) == 0 for sc in omega_c):
            assert p_adic_snf(Nc, p_good) == p_adic_snf(Bc, p_good) == sorted([0] + [vp_frac(1 - t ** 2, p_good) for t in t_cat4.values()])
            print(f"  Cat4 good prime p={p_good}: all Z {p_good}-units, SNF_{p_good}(N)=SNF_{p_good}(B)={p_adic_snf(Nc, p_good)}")
            break

    # (b) 3x2 planar strip (Outer3x2): 3 internal vertices {0,1,2}, 3 boundary vertices {3,4,5},
    # horizontal edges (0,3),(1,4),(2,5) and internal vertical edges (0,1),(1,2), uniform t = 1/2
    edges_grid = [(0, 3), (1, 4), (2, 5), (0, 1), (1, 2)]
    t_grid = {e: Fraction(1, 2) for e in edges_grid}
    Ng, Bg, _, Zg, _, _, omega_g = ising_odd_walsh_data(3, 3, edges_grid, t_grid)
    z_vals = [Zg[sc] for sc in omega_g]
    odd_primes = set()
    for z in z_vals:
        num = abs(z.numerator)
        while num % 2 == 0:
            num //= 2
        d_p = 3
        tmp = num
        while d_p * d_p <= tmp:
            if tmp % d_p == 0:
                odd_primes.add(d_p)
                while tmp % d_p == 0:
                    tmp //= d_p
            d_p += 2
        if tmp > 1:
            odd_primes.add(tmp)
    r_Q_g = rank_rational(Bg)
    assert r_Q_g == 4
    print(f"  Outer3x2 planar strip (t=1/2): Z(Omega_o)={[str(z) for z in z_vals]}, rank_Q(B)={r_Q_g}, odd denominator primes={sorted(odd_primes)}")
    for p in sorted(odd_primes):
        vp_z = [vp_frac(z, p) for z in z_vals]
        mu_p = max(vp_z)
        m_p = sum(1 for v in vp_z if v == mu_p)
        c_p = max(0, -min(vp_frac(x, p) for row in Bg for x in row if x != 0))
        den_ptp = reduce(lambda a, b: a * b // gcd(a, b), [x.denominator for row in Bg for x in row], 1)
        while den_ptp % p == 0:
            den_ptp //= p
        Bg_mu = [[int(x * (p ** mu_p) * den_ptp) for x in row] for row in Bg]
        Bg_cp = [[int(x * (p ** c_p) * den_ptp) for x in row] for row in Bg]
        r_mu = rank_mod_p(Bg_mu, p)
        r_cp = rank_mod_p(Bg_cp, p)
        assert r_mu <= m_p < r_Q_g
        if c_p == mu_p:
            assert r_cp <= m_p
        snf_N_p = p_adic_snf(Ng, p)
        snf_B_p = p_adic_snf(Bg, p)
        print(f"    p={p}: v_p(Z)={vp_z}, mu_p={mu_p}, c_p={c_p}, m_p={m_p}, rank_Fp(p^mu_p B)={r_mu}, rank_Fp(p^c_p B)={r_cp}; SNF_p(N)={snf_N_p}, SNF_p(B)={snf_B_p}")


def check_section3_odd_prime_tree_snf():
    print("\n=== SECTION 3: Exact odd-prime Smith invariant factors & universal full rank ===")
    # 1. Single edge (s = 2)
    edges_k2 = [(0, 1)]
    t_k2 = {(0, 1): Fraction(2, 3)}
    Nk2, Bk2, _, Zk2, _, _, om_k2 = ising_odd_walsh_data(0, 2, edges_k2, t_k2)
    assert rank_rational(Nk2) == rank_rational(Bk2) == 2
    assert p_adic_snf(Nk2, 5) == [0, 1]
    assert all(vp_frac(Zk2[sc], 7) == 0 for sc in om_k2)
    assert p_adic_snf(Nk2, 7) == p_adic_snf(Bk2, 7) == [0, 0]
    print("  K_2 (s=2, t=2/3): rank=2, SNF_5(N)=[0, 1], SNF_7(N)=SNF_7(B)=[0, 0]")

    # 2. Tripod (s = 3) at p = 5
    edges_tri = [(0, 1), (0, 2), (0, 3)]
    t_tri = {(0, 1): Fraction(1, 4), (0, 2): Fraction(1, 2), (0, 3): Fraction(1, 2)}
    Nt, Bt, _, Zt, _, _, om_t = ising_odd_walsh_data(1, 3, edges_tri, t_tri)
    assert rank_rational(Nt) == rank_rational(Bt) == 4
    assert all(vp_frac(Zt[sc], 5) == 0 for sc in om_t)
    assert p_adic_snf(Nt, 5) == p_adic_snf(Bt, 5) == [0, 0, 0, 1]
    print("  Tripod (s=3, t=(1/4,1/2,1/2)) at p=5: all Z 5-units, SNF_5(N)=SNF_5(B)=[0, 0, 0, 1], rank=4")

    # 3. K_{1,4} star (s = 4) at p = 5 and p = 7
    edges_s4 = [(0, 1), (0, 2), (0, 3), (0, 4)]
    t_s4 = {(0, 1): Fraction(1, 3), (0, 2): Fraction(1, 5), (0, 3): Fraction(3, 5), (0, 4): Fraction(1, 7)}
    Ns4, Bs4, _, Zs4, _, _, om_s4 = ising_odd_walsh_data(1, 4, edges_s4, t_s4)
    assert rank_rational(Ns4) == rank_rational(Bs4) == 5
    for p in [11, 13]:
        assert all(vp_frac(t, p) == 0 for t in t_s4.values())
        pred = sorted([0] + [vp_frac(1 - t ** 2, p) for t in t_s4.values()])
        assert p_adic_snf(Ns4, p) == pred
        if all(vp_frac(Zs4[sc], p) == 0 for sc in om_s4):
            assert p_adic_snf(Bs4, p) == pred
    # Also K_{1,4} at p = 5 with 5-unit couplings giving nontrivial exponents
    t_s4_5 = {(0, 1): Fraction(1, 4), (0, 2): Fraction(2, 3), (0, 3): Fraction(7, 18), (0, 4): Fraction(1, 2)}
    Ns4_5, Bs4_5, _, Zs4_5, _, _, om_s4_5 = ising_odd_walsh_data(1, 4, edges_s4, t_s4_5)
    pred_s4_5 = sorted([0] + [vp_frac(1 - t ** 2, 5) for t in t_s4_5.values()])
    assert p_adic_snf(Ns4_5, 5) == pred_s4_5 == [0, 0, 1, 1, 2]
    print(f"  K_{{1,4}} star (s=4) at p=5: SNF_5(N)={pred_s4_5}, rank=5")

    # 4. 5-leaf trivalent caterpillar (s = 5, |V| = 8 = 2s - 2) at p = 5
    # Internal vertices 0, 1, 2; leaves 3, 4, 5, 6, 7
    edges_cat5 = [(0, 3), (0, 4), (0, 1), (1, 5), (1, 2), (2, 6), (2, 7)]
    t_cat5 = {
        (0, 3): Fraction(1, 2),
        (0, 4): Fraction(1, 4),
        (0, 1): Fraction(2, 3),
        (1, 5): Fraction(1, 3),
        (1, 2): Fraction(7, 18),
        (2, 6): Fraction(1, 2),
        (2, 7): Fraction(1, 4),
    }
    Nc5, Bc5, _, _, _, _, _ = ising_odd_walsh_data(3, 5, edges_cat5, t_cat5)
    assert rank_rational(Nc5) == rank_rational(Bc5) == 8
    pred_cat5 = sorted([0] + [vp_frac(1 - t ** 2, 5) for t in t_cat5.values()])
    assert p_adic_snf(Nc5, 5) == pred_cat5 == [0, 0, 0, 0, 1, 1, 1, 2]
    print(f"  5-leaf trivalent caterpillar (s=5, |V|=8): rank=8=2s-2, SNF_5(N)={pred_cat5}")

    # 5. 5-leaf deg-(4,3) tree (s = 5, |V| = 7) at p = 3 and p = 5
    edges_t5 = [(0, 2), (0, 3), (0, 4), (0, 1), (1, 5), (1, 6)]
    t_t5_p5 = {
        (0, 2): Fraction(1, 4),
        (0, 3): Fraction(2, 3),
        (0, 4): Fraction(1, 2),
        (0, 1): Fraction(7, 18),
        (1, 5): Fraction(1, 3),
        (1, 6): Fraction(1, 4),
    }
    Nt5, Bt5, _, _, _, _, _ = ising_odd_walsh_data(2, 5, edges_t5, t_t5_p5)
    assert rank_rational(Nt5) == rank_rational(Bt5) == 7
    pred_t5_5 = sorted([0] + [vp_frac(1 - t ** 2, 5) for t in t_t5_p5.values()])
    assert p_adic_snf(Nt5, 5) == pred_t5_5 == [0, 0, 0, 1, 1, 1, 2]
    print(f"  5-leaf deg-(4,3) tree (s=5, |V|=7): rank=7, SNF_5(N)={pred_t5_5}")


def check_section4_dyadic_branching():
    print("\n=== SECTION 4: Exact p=2 binary-matroid branching formula & topology breaking ===")
    # 1. Tripod uniform t = 1/3 (w = 3): N vs B warning
    edges_tri = [(0, 1), (0, 2), (0, 3)]
    t_tri3 = {e: Fraction(1, 3) for e in edges_tri}
    Nt3, Bt3, _, Zt3, _, odd_t3, om_t3 = ising_odd_walsh_data(1, 3, edges_tri, t_tri3)
    desc_tri = {(0, 1): 0b11, (0, 2): 0b01, (0, 3): 0b10}
    pred_tri3 = dyadic_prediction(edges_tri, desc_tri, t_tri3)
    assert p_adic_snf(Nt3, 2) == pred_tri3 == [0, 3, 3, 4]
    assert Bt3[0][odd_t3.index((0, 1, 2))] == Fraction(-1, 18)
    assert p_adic_snf(Bt3, 2) == [-1, 0, 0, 0]
    print(f"  Tripod t=(1/3,1/3,1/3): SNF_2(N)={pred_tri3}, B[0,{{1,2,3}}]={Bt3[0][3]}, SNF_2(B)={p_adic_snf(Bt3, 2)}")

    # 2. Equal-coupling 6-vertex topology contrast: K_{1,5} vs Cat4 at t = 1/3 (w = 3)
    edges_k15 = [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5)]
    t_k15 = {e: Fraction(1, 3) for e in edges_k15}
    Nk15, _, _, _, _, _, _ = ising_odd_walsh_data(1, 5, edges_k15, t_k15)
    M_k15 = full_vertex_tree_correlation(6, edges_k15, t_k15)
    assert p_adic_snf(M_k15, 2) == [0, 3, 3, 3, 3, 3]
    assert p_adic_snf(Nk15, 2) == [0, 3, 3, 3, 3, 4]

    edges_cat4 = [(0, 2), (0, 3), (0, 1), (1, 4), (1, 5)]
    t_cat4_unif = {e: Fraction(1, 3) for e in edges_cat4}
    Ncat_u, _, _, _, _, _, _ = ising_odd_walsh_data(2, 4, edges_cat4, t_cat4_unif)
    M_cat_u = full_vertex_tree_correlation(6, edges_cat4, t_cat4_unif)
    assert p_adic_snf(M_cat_u, 2) == [0, 3, 3, 3, 3, 3]
    assert p_adic_snf(Ncat_u, 2) == [0, 3, 3, 3, 4, 4]
    print("  6-vertex uniform t=1/3 contrast: SNF_2(M_{V,V})=[0,3,3,3,3,3] on both K_{1,5} and Cat4;")
    print("    whereas SNF_2(N)=[0,3,3,3,3,4] on K_{1,5} vs [0,3,3,3,4,4] on Cat4!")

    # 3. Same tree (Cat4), same edge-valuation multiset {3,3,3,5,5}: dependent vs independent triple
    desc4 = {(0, 2): 0b111, (0, 3): 0b001, (0, 1): 0b110, (1, 4): 0b010, (1, 5): 0b100}
    t_dep = {
        (0, 2): Fraction(7, 9),  # w=5
        (0, 3): Fraction(7, 9),  # w=5
        (0, 1): Fraction(1, 3),  # w=3 (circuit with (1,4),(1,5))
        (1, 4): Fraction(1, 3),  # w=3
        (1, 5): Fraction(1, 3),  # w=3
    }
    t_ind = {
        (0, 2): Fraction(7, 9),  # w=5
        (0, 3): Fraction(1, 3),  # w=3 (independent leaf triple)
        (0, 1): Fraction(7, 9),  # w=5
        (1, 4): Fraction(1, 3),  # w=3
        (1, 5): Fraction(1, 3),  # w=3
    }
    N_dep, _, _, _, _, _, _ = ising_odd_walsh_data(2, 4, edges_cat4, t_dep)
    N_ind, _, _, _, _, _, _ = ising_odd_walsh_data(2, 4, edges_cat4, t_ind)
    pred_dep = dyadic_prediction(edges_cat4, desc4, t_dep)
    pred_ind = dyadic_prediction(edges_cat4, desc4, t_ind)
    assert p_adic_snf(N_dep, 2) == pred_dep == [0, 3, 3, 4, 5, 6]
    assert p_adic_snf(N_ind, 2) == pred_ind == [0, 3, 3, 3, 6, 6]
    print(f"  Cat4 weight-permutation witness ({{3,3,3,5,5}}): dependent triple -> {pred_dep}, independent triple -> {pred_ind}")

    # 4. Non-uniform Cat4, K_{1,4} star, and 5-leaf deg-(4,3) tree
    t_cat4_2 = {
        (0, 2): Fraction(1, 3),
        (0, 3): Fraction(1, 5),
        (0, 1): Fraction(3, 5),
        (1, 4): Fraction(1, 7),
        (1, 5): Fraction(3, 7),
    }
    Nc2, _, _, _, _, _, _ = ising_odd_walsh_data(2, 4, edges_cat4, t_cat4_2)
    pred_c2 = dyadic_prediction(edges_cat4, desc4, t_cat4_2)
    assert p_adic_snf(Nc2, 2) == pred_c2 == [0, 3, 3, 3, 5, 5]

    edges_s4 = [(0, 1), (0, 2), (0, 3), (0, 4)]
    t_s4_2 = {(0, 1): Fraction(1, 3), (0, 2): Fraction(1, 5), (0, 3): Fraction(3, 5), (0, 4): Fraction(1, 7)}
    desc_s4 = {(0, 1): 0b111, (0, 2): 0b001, (0, 3): 0b010, (0, 4): 0b100}
    Ns4_2, _, _, _, _, _, _ = ising_odd_walsh_data(1, 4, edges_s4, t_s4_2)
    pred_s4_2 = dyadic_prediction(edges_s4, desc_s4, t_s4_2)
    assert p_adic_snf(Ns4_2, 2) == pred_s4_2 == [0, 3, 3, 4, 5]

    edges_t5 = [(0, 2), (0, 3), (0, 4), (0, 1), (1, 5), (1, 6)]
    t_t5_2 = {
        (0, 2): Fraction(1, 3),
        (0, 3): Fraction(3, 5),
        (0, 4): Fraction(1, 7),
        (0, 1): Fraction(5, 9),
        (1, 5): Fraction(1, 5),
        (1, 6): Fraction(3, 7),
    }
    desc_t5 = {(0, 2): 0b1111, (0, 3): 0b0001, (0, 4): 0b0010, (0, 1): 0b1100, (1, 5): 0b0100, (1, 6): 0b1000}
    Nt5_2, _, _, _, _, _, _ = ising_odd_walsh_data(2, 5, edges_t5, t_t5_2)
    pred_t5_2 = dyadic_prediction(edges_t5, desc_t5, t_t5_2)
    assert p_adic_snf(Nt5_2, 2) == pred_t5_2 == [0, 3, 3, 3, 4, 4, 5]
    print(f"  Non-uniform p=2 exact matches: Cat4={pred_c2}, K_{{1,4}}={pred_s4_2}, 5-leaf deg-(4,3)={pred_t5_2}")


def check_section5_defect_conditioning_decoupling():
    print("\n=== SECTION 5: Decoupling deep 5-adic Smith defect from real conditioning ===")
    edges_tri = [(0, 1), (0, 2), (0, 3)]
    kappa_lim = (275.0 + math.sqrt(72489.0)) / 56.0
    # Part (a): Deep 5-adic defect m -> infty, bounded real condition number -> kappa_lim
    rows_a = []
    for m in range(1, 6):
        t1 = Fraction(5 ** m - 1, 2 * (5 ** m) - 1)
        tm = {(0, 1): t1, (0, 2): Fraction(1, 2), (0, 3): Fraction(1, 2)}
        _, Bm, _, Zm, _, _, om = ising_odd_walsh_data(1, 3, edges_tri, tm)
        assert all(vp_frac(Zm[sc], 5) == 0 for sc in om)
        assert p_adic_snf(Bm, 5) == [0, 0, 0, m]
        sv = singular_values_float(Bm)
        kap = sv[0] / sv[-1]
        rows_a.append((m, kap))
    assert abs(rows_a[-1][1] - kappa_lim) < 0.002
    print(f"  Family (a) t1=(5^m-1)/(2*5^m-1), SNF_5(B)=[0,0,0,m], limit kappa_2={kappa_lim:.6f}:")
    print("   ", [(m, round(k, 6)) for m, k in rows_a])

    # Part (b): Zero 5-adic defect [0,0,0,0], unbounded real condition number as t1 = 1/(5m+2) -> 0
    rows_b = []
    for m in range(1, 6):
        t1 = Fraction(1, 5 * m + 2)
        tm = {(0, 1): t1, (0, 2): Fraction(1, 2), (0, 3): Fraction(1, 2)}
        _, Bm, _, Zm, _, _, om = ising_odd_walsh_data(1, 3, edges_tri, tm)
        assert all(vp_frac(Zm[sc], 5) == 0 for sc in om)
        assert p_adic_snf(Bm, 5) == [0, 0, 0, 0]
        sv = singular_values_float(Bm)
        kap = sv[0] / sv[-1]
        rows_b.append((m, kap))
    assert rows_b[-1][1] > 3.5 * rows_b[0][1]
    print("  Family (b) t1=1/(5m+2), SNF_5(B)=[0,0,0,0] for all m:")
    print("   ", [(m, round(k, 4)) for m, k in rows_b])


def main():
    check_section1_plucker_and_hadamard()
    check_section2_boundary_factorization()
    check_section3_odd_prime_tree_snf()
    check_section4_dyadic_branching()
    check_section5_defect_conditioning_decoupling()
    print("\nALL TREE ISING ODD-WALSH SMITH VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    if "--check" in sys.argv:
        main()
    else:
        main()
