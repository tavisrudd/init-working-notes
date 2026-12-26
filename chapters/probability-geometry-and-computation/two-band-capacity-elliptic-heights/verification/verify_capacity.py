"""Verification script for two-band quartic logarithmic capacity and elliptic Neron heights.

Deterministic, single-threaded, exact integer/rational arithmetic plus 55-digit mpmath:
  1. Two-band moment identity s_k = int_E t^k * sqrt(|P(t)|)/(2*pi*|t|) dt (k = 0..7)
     and strict positivity H_n > 0 (n = 0..9) for (c, d) in {(0,1), (-1,1), (-1,2), (-3,8), (-11,8)}.
  2. Exact Somos-4(alpha, beta) and division-polynomial identities:
     - Polynomial identities in (a_0, M) for H_2, K, beta, H_3, and Xin's invariant T(n) = T(n-1).
     - Exact check of psi_6(P_0) = -a_0 * d^9 * (H_2 - M^2) = -d^9 * beta (including psi_6 = -8192 at (-1,2)).
     - H_n(c, d) = (-1)^n * psi_{2n+1}(P_0) / d^{n(n+1)} (n = 0..9) across 11 (c, d) pairs plus
       degenerate (1, 1).
     - Curve 37a1: H_n = a_{n+2} (n = 0..14) with a_0 = a_1 = a_2 = a_3 = 1, and d_{2n+1} = H_n (n = 1..7).
     - Curve 141d1: d_{2n+1} = H_n (n = 1..7).
     - Curve (-1, 2): 2*P_0 = (2, 0), 3*P_0 = (-1, -2), Delta = 784 = 2^4 * 7^2, singular point
       (5, 6) mod 7, and v_2(H_n) = floor((n^2 + n + 1)/3) for n = 0..40.
  3. 55-digit mpmath checks of the elliptic/theta capacity theorem:
     - Jacobi triple-product sign and derivative checks.
     - log cap(E) = -log|(om1/pi)*theta_1(2*v0, q)/theta_1'(0, q)| = lambda_inf(2*P_inf),
       Delta = disc(P)/256, and cross-check against direct gap quadrature on the five integral
       curves and on a generic non-rational real quartic (all four choices of base root t_0).
     - Archimedean duplication identity lambda_inf(2*z_0) - 4*lambda_inf(z_0) = -log|wp'(z_0)|.
  4. Global canonical heights and minimal/non-minimal integral models:
     - 37a1 (Delta = 37, c_p = 1), 141d1 (Delta = 141 = 3*47, c_p = 1), and (-1, 2)
       (Delta = 784, type IV at p = 2 with shift +(1/3)*log(2)); plus Tate doubling limit on 37a1.
     - Non-minimal torsion witness (-3, 8): P(t) = (t^2 - 2t - 8)^2 - 64, H_n = 2^{n(n+1)},
       u = 2, Delta_min = 17, 4-torsion P_0, log cap(E) = log(2), 2*h_BSD(P_0) = 0.
     - Non-minimal infinite-order witness (-11, 8): u = 2, Delta_min = 443, 2*P_0 = (3, -1)
       and 3*P_0 has X_min = -2/9, log cap(E) - 2*h_BSD(P_0) = log(2).
  5. Rectangular Hankel primitivity, sharp floor((b+1)/2) Smith-factor bound, and Gaussian realization:
     - Self-certified exact integer Smith normal form (verifying U*M*V = D with |det U| = |det V| = 1).
     - Exhaustive 35-pair Somos-4 grid c in [-2, 2], d in [-3, 3] for n = 1..5: M(n, n+1) primitive
       iff gcd(1-c, d) = 1, and cyclic SNF diag(1, ..., 1, |H_n|) whenever gcd(1-c, d) = 1.
     - Higher-b checks (b = 2, 3, 4) for sharpness B(1/T) = T^{-b} and irreducible examples (n = 1..6),
       plus necessity witness B(1/T) = 1 + T^{-2} (SNF(M(2, 4)) = (1, 2)).
     - Stationary Gaussian Toeplitz PSD check for (c, d) = (0, 1) with L = 5, gamma(0) = 11
       (exact rational Sylvester leading minors and 55-digit minimum eigenvalue > 0), plus
       sum log sigma_j(Gamma(n, n)) = log H_n - n(n-1) log L for n = 1..6.

Replay (from this directory):
  uv run -q --no-project --with mpmath python3 verify_capacity.py --check
Expected output:
  CHECK OK (matches verify_capacity.txt byte-for-byte)
"""
from fractions import Fraction as F
import math
import pathlib
import sys
import mpmath as mp


def det_frac(M):
    M = [[F(v) for v in r] for r in M]
    dd = F(1)
    n = len(M)
    for i in range(n):
        p = next((j for j in range(i, n) if M[j][i] != 0), None)
        if p is None:
            return F(0)
        if p != i:
            M[i], M[p] = M[p], M[i]
            dd = -dd
        dd *= M[i][i]
        for j in range(i + 1, n):
            fac = M[j][i] / M[i][i]
            M[j] = [a - fac * b for a, b in zip(M[j], M[i])]
    return dd


def series_moments(c, d, count):
    # y - y^2 = z - c*z^2 - d*z^3, s_k = [z^{k+1}](y/z - 1) = y[k+2]
    y = [F(0)] * (count + 3)
    for n in range(1, count + 3):
        y[n] = (n == 1) - c * (n == 2) - d * (n == 3) + sum(y[i] * y[n - i] for i in range(1, n))
    return y[2:]


def ec_add_general(P, Q, a1, a2, a3, a4, a6):
    # y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + a1 * x1 + a3 == 0:
            return None
        m = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) / (2 * y1 + a1 * x1 + a3)
    else:
        m = (y2 - y1) / (x2 - x1)
    x3 = m * m + a1 * m - a2 - x1 - x2
    y3 = -(m + a1) * x3 - (y1 - m * x1) - a3
    return (x3, y3)


def ec_add(P, Q, c, d):
    return ec_add_general(P, Q, F(0), F(c), F(d), F(-d), F(0))


def disc_weier(a1, a2, a3, a4, a6):
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6


def div_polys(c, d, max_m):
    # Division polynomials psi_m(P_0) at P_0 = (0, 0) on y^2 + d*y = x^3 + c*x^2 - d*x
    b2, b4, b6, b8 = 4 * c, -2 * d, d * d, (c - 1) * d * d
    psi = [F(0), F(1), d, b8, d * (b4 * b8 - b6 * b6)]
    for m in range(5, max_m + 1):
        if m % 2 == 1:
            k = (m - 1) // 2
            psi.append(psi[k + 2] * psi[k] ** 3 - psi[k - 1] * psi[k + 1] ** 3)
        else:
            k = m // 2
            psi.append(psi[k] * (psi[k + 2] * psi[k - 1] ** 2 - psi[k - 2] * psi[k + 1] ** 2) / psi[2])
    return psi


def isqrt_int(n):
    assert n >= 0
    r = math.isqrt(n)
    assert r * r == n
    return r


def v2(val):
    k = 0
    while val and val % 2 == 0:
        val //= 2
        k += 1
    return k


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def mat_mul_int(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def snf_int(mat):
    """Exact self-certified Smith normal form over Z: returns invariant factors diag."""
    n = len(mat)
    m = len(mat[0])
    A = [[int(v) for v in row] for row in mat]
    U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    V = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    r_lim = min(n, m)
    for k in range(r_lim):
        while True:
            best = None
            best_pos = None
            for i in range(k, n):
                for j in range(k, m):
                    val = abs(A[i][j])
                    if val != 0 and (best is None or val < best):
                        best = val
                        best_pos = (i, j)
            if best is None:
                break
            pi, pj = best_pos
            if pi != k:
                A[k], A[pi] = A[pi], A[k]
                U[k], U[pi] = U[pi], U[k]
            if pj != k:
                for i in range(n):
                    A[i][k], A[i][pj] = A[i][pj], A[i][k]
                for i in range(m):
                    V[i][k], V[i][pj] = V[i][pj], V[i][k]
            if A[k][k] < 0:
                A[k] = [-v for v in A[k]]
                U[k] = [-v for v in U[k]]
            piv = A[k][k]
            changed = False
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    q = A[i][k] // piv
                    for j in range(k, m):
                        A[i][j] -= q * A[k][j]
                    for j in range(n):
                        U[i][j] -= q * U[k][j]
                    if A[i][k] != 0:
                        changed = True
            if changed:
                continue
            for j in range(k + 1, m):
                if A[k][j] != 0:
                    q = A[k][j] // piv
                    for i in range(k, n):
                        A[i][j] -= q * A[i][k]
                    for i in range(m):
                        V[i][j] -= q * V[i][k]
                    if A[k][j] != 0:
                        changed = True
            if changed:
                continue
            bad_row = None
            for i in range(k + 1, n):
                for j in range(k + 1, m):
                    if A[i][j] % piv != 0:
                        bad_row = i
                        break
                if bad_row is not None:
                    break
            if bad_row is not None:
                for j in range(k, m):
                    A[k][j] += A[bad_row][j]
                for j in range(n):
                    U[k][j] += U[bad_row][j]
                continue
            break
    # Self-certify unimodularity and divisibility
    assert mat_mul_int(mat_mul_int(U, mat), V) == A
    assert abs(det_frac(U)) == 1 and abs(det_frac(V)) == 1
    for i in range(n):
        for j in range(m):
            if i != j:
                assert A[i][j] == 0
    diag = [A[i][i] for i in range(r_lim)]
    for i in range(r_lim):
        assert diag[i] >= 0
        if i + 1 < r_lim:
            if diag[i] == 0:
                assert diag[i + 1] == 0
            else:
                assert diag[i + 1] % diag[i] == 0
    return diag


def quad_hankel_series(B_coeffs, max_idx):
    # Unique solution F(T) = sum_{k>=0} s_k T^{-k-1} of F^2 + (2 - T)F + sum_{j=0}^b B_j T^{-j} = 0
    s = [0] * (max_idx + 1)
    for m in range(max_idx + 1):
        bm = B_coeffs[m] if m < len(B_coeffs) else 0
        t2 = 2 * s[m - 1] if m >= 1 else 0
        conv = sum(s[i] * s[m - 2 - i] for i in range(m - 1)) if m >= 2 else 0
        s[m] = t2 + conv + bm
    return s


def run_checks(out):
    # 1. Polynomial identities for Xin's recursion and Somos-4(alpha, beta)
    for a0 in range(1, 5):
        for M in range(-3, 5):
            d = 2 * a0 - M
            if d == 0:
                continue
            H2 = a0 ** 3 + 2 * M * a0 - M ** 2
            a1 = F(H2, a0 * a0)
            f1 = F(d, a0)
            K = 2 * a0 * a1 - M * (2 * f1 - 2)
            be = K * a0 * a1 - (a0 * a1) ** 2 - M ** 2 * (a0 + a1)
            assert be == a0 * (H2 - M ** 2)
            assert be == a0 * (a0 ** 3 + 2 * M * a0 - 2 * M ** 2)
            assert K == 2 * a0 * a1 - 2 * M + F(2 * M * M, a0)
            assert H2 * (H2 - 2 * M * a0 + 2 * M ** 2) - a0 ** 3 * M ** 2 == a0 ** 3 * H2 + d * M ** 3
            # Check Xin's invariant T(n) = T(n-1) for several steps when denominators stay nonzero
            c = 1 - a0
            psi = div_polys(F(c), F(d), 15)
            H_seq = [((-1) ** n) * psi[2 * n + 1] / (F(d) ** (n * (n + 1))) for n in range(8)]
            if all(h != 0 for h in H_seq[:7]):
                a_seq = [H_seq[n + 1] * H_seq[n - 1] / (H_seq[n] ** 2) for n in range(1, 7)]
                a_seq = [F(a0)] + a_seq
                T_vals = [
                    a_seq[n + 1] * a_seq[n] ** 2 * a_seq[n - 1] - M ** 2 * a_seq[n] - be
                    for n in range(1, 6)
                ]
                assert all(tv == 0 for tv in T_vals)

    # 2. Exact H_n = (-1)^n * psi_{2n+1}(P_0) / d^{n(n+1)} and psi_6 = -d^9 * beta
    pairs = [
        (0, 1), (-1, 1), (-1, 2), (-3, 8), (-11, 8),
        (-2, 1), (-1, 3), (2, 1), (0, -1), (0, 3), (3, -2),
    ]
    for c, d in pairs:
        s = series_moments(F(c), F(d), 20)
        H_det = [F(1)] + [det_frac([[s[i + j] for j in range(n)] for i in range(n)]) for n in range(1, 10)]
        psi = div_polys(F(c), F(d), 21)
        H_psi = [((-1) ** n) * psi[2 * n + 1] / (F(d) ** (n * (n + 1))) for n in range(10)]
        assert H_det == H_psi
        a0, M = 1 - c, 2 - 2 * c - d
        H2 = a0 ** 3 + 2 * M * a0 - M ** 2
        al, be = M ** 2, a0 * (H2 - M ** 2)
        assert psi[6] == -a0 * (F(d) ** 9) * (H2 - M ** 2)
        assert psi[6] == -(F(d) ** 9) * be
        for n in range(4, 10):
            assert H_det[n] * H_det[n - 4] == al * H_det[n - 1] * H_det[n - 3] + be * H_det[n - 2] ** 2
        if (c, d) in {(0, 1), (-1, 1), (-1, 2), (-3, 8), (-11, 8)}:
            assert all(h > 0 for h in H_det)
    s_deg = series_moments(F(1), F(1), 18)
    H_deg = [int(det_frac([[s_deg[i + j] for j in range(n)] for i in range(n)])) for n in range(1, 9)]
    assert H_deg == [0, -1, -1, 0, 1, 1, 0, -1]
    out("1. Somos-4 & psi_{2n+1} identity (11 pairs, n=0..9) + psi_6=-d^9*beta + degenerate (1,1): PASS")

    # 3. Exact 37a1, 141d1, (-1,2), (-3,8), (-11,8) arithmetic
    # 37a1: H_n = a_{n+2} with a_0=a_1=a_2=a_3=1
    s37 = series_moments(F(0), F(1), 30)
    H37 = [F(1)] + [det_frac([[s37[i + j] for j in range(n)] for i in range(n)]) for n in range(1, 15)]
    a = [1, 1, 1, 1]
    while len(a) < 20:
        a.append((a[-1] * a[-3] + a[-2] ** 2) // a[-4])
    assert [int(h) for h in H37] == a[2:17]
    assert [int(h) for h in H37[:8]] == [1, 1, 2, 3, 7, 23, 59, 314]
    pts37 = [None]
    for _ in range(16):
        pts37.append(ec_add(pts37[-1], (F(0), F(0)), F(0), F(1)))
    d37 = [0] + [isqrt_int(pts37[k][0].denominator) for k in range(1, 17)]
    assert [d37[2 * n + 1] for n in range(1, 8)] == [int(h) for h in H37[1:8]]
    assert disc_weier(0, 0, 1, -1, 0) == 37 and is_prime(37)
    assert pts37[2][0] == 1

    # 141d1
    pts141 = [None]
    for _ in range(16):
        pts141.append(ec_add(pts141[-1], (F(0), F(0)), F(-1), F(1)))
    d141 = [0] + [isqrt_int(pts141[k][0].denominator) for k in range(1, 17)]
    s141 = series_moments(F(-1), F(1), 16)
    H141 = [int(det_frac([[s141[i + j] for j in range(n)] for i in range(n)])) for n in range(1, 8)]
    assert [d141[2 * n + 1] for n in range(1, 8)] == H141
    assert disc_weier(0, -1, 1, -1, 0) == 141 == 3 * 47 and is_prime(3) and is_prime(47)
    assert pts141[2][0] == 2

    # (-1, 2): Delta = 784 = 2^4 * 7^2, 2P0=(2,0), 3P0=(-1,-2), psi_6=-8192, v_2(H_n)
    assert disc_weier(0, -1, 2, -2, 0) == 784 == (2 ** 4) * (7 ** 2)
    P0 = (F(0), F(0))
    P2_12 = ec_add(P0, P0, F(-1), F(2))
    P3_12 = ec_add(P2_12, P0, F(-1), F(2))
    assert P2_12 == (F(2), F(0))
    assert P3_12 == (F(-1), F(-2))
    x3, y3 = P3_12
    assert y3 ** 2 + 2 * y3 == x3 ** 3 - x3 ** 2 - 2 * x3
    assert (3 * x3 ** 2 - 2 * x3 - 2) % 2 == 1  # smooth mod 2
    assert div_polys(F(-1), F(2), 6)[6] == -8192 == -(2 ** 9) * 16
    # Mod 7 singular point is (5, 6), distinct from P_0 = (0, 0)
    assert (6 * 6 + 2 * 6) % 7 == (5 ** 3 - 5 ** 2 - 2 * 5) % 7
    assert (2 * 6 + 2) % 7 == 0 and (3 * 25 - 10 - 2) % 7 == 0
    # v_2(H_n) = floor((n^2 + n + 1)/3) for 0 <= n <= 40
    H12 = [1, 2, 12, 112, 3200]
    while len(H12) <= 40:
        num = 4 * H12[-1] * H12[-3] + 16 * H12[-2] ** 2
        assert num % H12[-4] == 0
        H12.append(num // H12[-4])
    s12 = series_moments(F(-1), F(2), 26)
    for n in range(1, 13):
        assert H12[n] == int(det_frac([[s12[i + j] for j in range(n)] for i in range(n)]))
    for n in range(41):
        assert v2(H12[n]) == (n * n + n + 1) // 3
    out("2. 37a1 (H_n=a_{n+2}, n=0..14; d_{2n+1}=H_n, n=1..7), 141d1 (n=1..7), (-1,2) (2P0=(2,0), 3P0=(-1,-2), psi_6=-8192, v_2(H_n) n=0..40): PASS")

    # (-3, 8): P(t) = (t^2 - 2t - 8)^2 - 64, H_n = 2^{n(n+1)}, u=2, Delta_min=17, 4-torsion P_0
    for t in range(-5, 6):
        assert t ** 4 - 4 * t ** 3 - 12 * t ** 2 + 32 * t == (t ** 2 - 2 * t - 8) ** 2 - 64
    H38 = [1, 4, 64, 4096]
    while len(H38) <= 12:
        num = 256 * H38[-2] ** 2
        assert num % H38[-4] == 0
        H38.append(num // H38[-4])
    assert all(H38[n] == 2 ** (n * (n + 1)) for n in range(13))
    s38 = series_moments(F(-3), F(8), 20)
    for n in range(1, 10):
        assert H38[n] == int(det_frac([[s38[i + j] for j in range(n)] for i in range(n)]))
    assert disc_weier(0, -3, 8, -8, 0) == (2 ** 12) * 17
    assert disc_weier(1, -1, 1, -1, 0) == 17 and is_prime(17)
    # Verify isomorphism X' = 4*Xm, Y' = 8*Ym + 4*Xm for both (-3, 8) and (-11, 8)
    for c_val, a2_min in ((-3, -1), (-11, -3)):
        for xm, ym in ((0, 0), (1, -1)):
            xp, yp = 4 * xm, 8 * ym + 4 * xm
            lhs_e = yp * yp + 8 * yp
            rhs_e = xp ** 3 + c_val * xp ** 2 - 8 * xp
            lhs_m = ym * ym + xm * ym + ym
            rhs_m = xm ** 3 + a2_min * xm ** 2 - xm
            assert lhs_e - rhs_e == 64 * (lhs_m - rhs_m)
    Pm = (F(0), F(0))
    P2m = ec_add_general(Pm, Pm, F(1), F(-1), F(1), F(-1), F(0))
    P3m = ec_add_general(P2m, Pm, F(1), F(-1), F(1), F(-1), F(0))
    P4m = ec_add_general(P3m, Pm, F(1), F(-1), F(1), F(-1), F(0))
    assert (P2m, P3m, P4m) == ((F(1), F(-1)), (F(0), F(-1)), None)
    assert ec_add(P0, P0, F(-3), F(8)) == (F(4), F(-4))
    assert ec_add((F(4), F(-4)), P0, F(-3), F(8)) == (F(0), F(-8))
    assert ec_add((F(0), F(-8)), P0, F(-3), F(8)) is None

    # (-11, 8): u=2, Delta_min = 443 (prime), 2P0 = (3,-1), 3P0 has Xm = -2/9 (infinite order)
    assert disc_weier(0, -11, 8, -8, 0) == (2 ** 12) * 443
    assert disc_weier(1, -3, 1, -1, 0) == 443 and is_prime(443)
    P2_11m = ec_add_general(Pm, Pm, F(1), F(-3), F(1), F(-1), F(0))
    P3_11m = ec_add_general(P2_11m, Pm, F(1), F(-3), F(1), F(-1), F(0))
    assert P2_11m == (F(3), F(-1))
    assert P3_11m[0] == F(-2, 9) and P3_11m[0].denominator == 9
    assert ec_add(P0, P0, F(-11), F(8)) == (F(12), F(4))
    out("3. Non-minimal witnesses (-3,8) (Delta=2^12*17, 4-torsion, H_n=2^{n(n+1)}) and (-11,8) (Delta=2^12*443, 2P0=(3,-1), X_min(3P0)=-2/9): PASS")

    # 4. 55-digit mpmath verification
    mp.mp.dps = 55

    # Triple-product sign check: theta_1(w, q) = +i * q^(1/4) * e^(-iw) * (1 - e^(2iw)) * prod...
    q_test = mp.mpf("0.17")
    for w_test in (mp.pi / 3, mp.pi / 2, mp.mpf("0.7")):
        lhs = mp.jtheta(1, w_test, q_test)
        rhs = (
            1j * q_test ** mp.mpf("0.25") * mp.exp(-1j * w_test) * (1 - mp.exp(2j * w_test))
            * mp.fprod(
                (1 - q_test ** (2 * n))
                * (1 - q_test ** (2 * n) * mp.exp(2j * w_test))
                * (1 - q_test ** (2 * n) * mp.exp(-2j * w_test))
                for n in range(1, 70)
            )
        )
        assert abs(lhs - rhs) < mp.mpf("1e-50")
    th1p_lhs = mp.jtheta(1, 0, q_test, 1)
    th1p_rhs = 2 * q_test ** mp.mpf("0.25") * mp.fprod(1 - q_test ** (2 * n) for n in range(1, 70)) ** 3
    assert abs(th1p_lhs - th1p_rhs) < mp.mpf("1e-50")

    def verify_moments(c, d):
        s_exact = series_moments(F(c), F(d), 10)
        qpoly = lambda t: t ** 3 - 4 * t ** 2 + 4 * c * t + 4 * d
        rts = sorted(mp.re(z) for z in mp.polyroots([1, -4, 4 * c, 4 * d, 0]))
        t1, t2, t3, t4 = rts
        assert t2 == 0 and t1 < 0 < t3 < t4
        for k in range(8):
            def int_left(th):
                t = t1 * mp.cos(th) ** 2
                return mp.sqrt(abs(qpoly(t))) * (2 * mp.sqrt(-t1) * mp.sin(th)) * (t ** k) / (2 * mp.pi)

            def int_right(th):
                t = t3 + (t4 - t3) * mp.sin(th) ** 2
                dt = 2 * (t4 - t3) * mp.sin(th) * mp.cos(th)
                return mp.sqrt(abs(qpoly(t))) / (2 * mp.pi * mp.sqrt(t)) * (t ** k) * dt

            val = mp.quad(int_left, [0, mp.pi / 4, mp.pi / 2]) + mp.quad(int_right, [0, mp.pi / 4, mp.pi / 2])
            assert abs(val - mp.mpf(s_exact[k].numerator) / mp.mpf(s_exact[k].denominator)) < mp.mpf("1e-28")

    def log_cap_direct(coeffs):
        rts = mp.polyroots(coeffs)
        assert all(abs(mp.im(z)) < mp.mpf("1e-45") for z in rts)
        t1, t2, t3, t4 = sorted(mp.re(z) for z in rts)
        # Cancel sqrt((t - t2)*(t3 - t)) against dt = 2*(t3 - t2)*sin(th)*cos(th) dth
        qq = lambda h: mp.quad(
            lambda th: 2 * h(t2 + (t3 - t2) * mp.sin(th) ** 2)
            / mp.sqrt(
                (t2 + (t3 - t2) * mp.sin(th) ** 2 - t1)
                * (t4 - t2 - (t3 - t2) * mp.sin(th) ** 2)
            ),
            [0, mp.pi / 4, mp.pi / 2],
        )
        cc = qq(lambda t: t) / qq(lambda t: mp.mpf(1))
        # Cancel sqrt(t - t4) = u against dt = 2*u du
        I = mp.quad(
            lambda u: 2 * (t4 + u * u - cc)
            / mp.sqrt((t4 + u * u - t1) * (t4 + u * u - t2) * (t4 + u * u - t3))
            - 2 * u / (t4 + u * u + 1),
            [0, 1, 5, 50, mp.inf],
        )
        return mp.log(t4 + 1) - I

    def theta_capacity_from_root(coeffs, root_idx):
        rts = sorted(mp.re(z) for z in mp.polyroots(coeffs))
        t0 = rts[root_idx]
        p1 = 4 * t0 ** 3 + 3 * coeffs[1] * t0 ** 2 + 2 * coeffs[2] * t0 + coeffs[3]
        p2 = 12 * t0 ** 2 + 6 * coeffs[1] * t0 + 2 * coeffs[2]
        others = [t for i, t in enumerate(rts) if i != root_idx]
        e1, e2, e3 = sorted((p1 / 4) / (t - t0) + p2 / 24 for t in others)
        om1 = mp.pi / mp.agm(mp.sqrt(e3 - e1), mp.sqrt(e3 - e2))
        om2 = mp.pi / mp.agm(mp.sqrt(e3 - e1), mp.sqrt(e2 - e1))
        T = om2 / om1
        q = mp.exp(-mp.pi * T)
        X_inf = p2 / 24
        m_par = (e2 - e1) / (e3 - e1)
        if e1 <= X_inf <= e2:
            y0 = mp.mpf("0.5")
            u0 = mp.ellipf(mp.asin(mp.sqrt((X_inf - e1) / (e2 - e1))), m_par) / mp.sqrt(e3 - e1)
        else:
            assert X_inf >= e3
            y0 = mp.mpf(0)
            u0 = mp.ellipf(mp.asin(mp.sqrt((e3 - e1) / (X_inf - e1))), m_par) / mp.sqrt(e3 - e1)
        v0 = mp.pi * u0 / om1
        lc_th = -mp.log(abs((om1 / mp.pi) * mp.jtheta(1, 2 * v0, q) / mp.jtheta(1, 0, q, 1)))
        discP = mp.mpf(1)
        for i in range(4):
            for j in range(i + 1, 4):
                discP *= (rts[i] - rts[j]) ** 2
        Delta_q = (2 * mp.pi / om1) ** 12 * q ** 2 * mp.fprod(1 - q ** (2 * n) for n in range(1, 80)) ** 24
        assert abs(Delta_q - discP / 256) < mp.mpf("1e-46") * max(mp.mpf(1), abs(discP / 256))
        return lc_th, om1, om2, T, q, u0, y0, p1 / 4, Delta_q

    def lam_inf(u_real, y_frac, om1, om2, T, q, Delta):
        B2 = y_frac ** 2 - y_frac + mp.mpf(1) / 6
        uq = mp.exp(2j * mp.pi * (u_real + 1j * y_frac * om2) / om1)
        s = -mp.log(abs(1 - uq))
        for n in range(1, 80):
            s -= mp.log(abs((1 - q ** (2 * n) * uq) * (1 - q ** (2 * n) / uq)))
        return B2 * mp.pi * T + s + mp.log(abs(Delta)) / 12

    # Globally minimal examples: 37a1, 141d1, (-1, 2)
    for name, c, d, k_max, comp_corr in (
        ("37a1", 0, 1, 9, mp.mpf(0)),
        ("141d1", -1, 1, 7, mp.mpf(0)),
        ("(-1,2)", -1, 2, 7, mp.log(2) / 3),
    ):
        verify_moments(c, d)
        coeffs = [mp.mpf(1), mp.mpf(-4), mp.mpf(4 * c), mp.mpf(4 * d), mp.mpf(0)]
        lc_dir = log_cap_direct(coeffs)
        lc_th, om1, om2, T, q, u0, y0, Y_inf, Delta = theta_capacity_from_root(coeffs, 1)
        assert abs(lc_dir - lc_th) < mp.mpf("1e-22")
        li2 = lam_inf(2 * u0, mp.mpf(0), om1, om2, T, q, Delta)
        li1 = lam_inf(u0, y0, om1, om2, T, q, Delta)
        assert abs(lc_th - li2) < mp.mpf("1e-50")
        # Duplication identity at z_0: lambda_inf(2*z_0) - 4*lambda_inf(z_0) = -log|Y(P_inf)|
        assert abs((li2 - 4 * li1) + mp.log(abs(Y_inf))) < mp.mpf("1e-48")
        pts = [None]
        for _ in range(k_max):
            pts.append(ec_add(pts[-1], (F(0), F(0)), F(c), F(d)))
        h_sil_vals = []
        for k in range(1, k_max + 1):
            yk = (mp.mpf(k) / 2) % 1
            dk = isqrt_int(pts[k][0].denominator)
            li = lam_inf(k * u0, yk, om1, om2, T, q, Delta)
            corr = comp_corr if (comp_corr != 0 and k % 3 != 0) else mp.mpf(0)
            h_sil_vals.append((li + mp.log(dk) - corr) / (k * k))
        h_sil = h_sil_vals[0]
        assert all(abs(v - h_sil) < mp.mpf("1e-48") for v in h_sil_vals)
        h_bsd = 2 * h_sil
        assert abs(lc_th - (2 * h_bsd + comp_corr)) < mp.mpf("1e-48")
        out(
            f"4. {name}: moments k=0..7 PASS, Delta={mp.nstr(Delta, 6)}, "
            f"log_cap={mp.nstr(lc_th, 40)}, h_BSD(P0)={mp.nstr(h_bsd, 40)}, "
            f"gap={mp.nstr(lc_th - 2 * h_bsd, 40)}, "
            f"|lc_th-li2|={mp.nstr(abs(lc_th - li2), 2)}, |lc_dir-lc_th|={mp.nstr(abs(lc_dir - lc_th), 2)}"
        )

    # Non-minimal torsion witness (-3, 8)
    verify_moments(-3, 8)
    c38 = [mp.mpf(1), mp.mpf(-4), mp.mpf(-12), mp.mpf(32), mp.mpf(0)]
    lc_dir_38 = log_cap_direct(c38)
    lc_th_38, om1, om2, T, q, u0, y0, Y_inf, Delta_38 = theta_capacity_from_root(c38, 1)
    li2_38 = lam_inf(2 * u0, mp.mpf(0), om1, om2, T, q, Delta_38)
    assert abs(lc_dir_38 - mp.log(2)) < mp.mpf("1e-22")
    assert abs(lc_th_38 - mp.log(2)) < mp.mpf("1e-50")
    assert abs(li2_38 - mp.log(2)) < mp.mpf("1e-50")
    assert abs(Delta_38 - 69632) < mp.mpf("1e-45")
    out(
        f"4. (-3,8): moments k=0..7 PASS, Delta={mp.nstr(Delta_38, 6)}, "
        f"log_cap={mp.nstr(lc_th_38, 40)}, h_BSD(P0)=0, "
        f"|log_cap-log(2)|={mp.nstr(abs(lc_th_38 - mp.log(2)), 2)}"
    )

    # Non-minimal infinite-order witness (-11, 8)
    verify_moments(-11, 8)
    quartic_118 = [mp.mpf(1), mp.mpf(-4), mp.mpf(-44), mp.mpf(32), mp.mpf(0)]
    lc_dir_118 = log_cap_direct(quartic_118)
    lc_th_118, om1, om2, T, q, u0, y0, Y_inf, Delta_118 = theta_capacity_from_root(quartic_118, 1)
    li2_118 = lam_inf(2 * u0, mp.mpf(0), om1, om2, T, q, Delta_118)
    assert abs(lc_dir_118 - lc_th_118) < mp.mpf("1e-22")
    assert abs(lc_th_118 - li2_118) < mp.mpf("1e-50")
    assert abs(Delta_118 - 1814528) < mp.mpf("1e-43")
    pts_118m = [None]
    for _ in range(6):
        pts_118m.append(ec_add_general(pts_118m[-1], (F(0), F(0)), F(1), F(-3), F(1), F(-1), F(0)))
    h_sil_118 = []
    for k in range(1, 7):
        yk = (mp.mpf(k) / 2) % 1
        dk = isqrt_int(pts_118m[k][0].denominator)
        li_min = lam_inf(k * u0, yk, om1, om2, T, q, Delta_118 / (2 ** 12))
        h_sil_118.append((li_min + mp.log(dk)) / (k * k))
    assert all(abs(v - h_sil_118[0]) < mp.mpf("1e-48") for v in h_sil_118)
    h_bsd_118 = 2 * h_sil_118[0]
    assert abs((lc_th_118 - 2 * h_bsd_118) - mp.log(2)) < mp.mpf("1e-48")
    out(
        f"4. (-11,8): moments k=0..7 PASS, Delta={mp.nstr(Delta_118, 7)}, "
        f"log_cap={mp.nstr(lc_th_118, 40)}, h_BSD(P0)={mp.nstr(h_bsd_118, 40)}, "
        f"|gap-log(2)|={mp.nstr(abs((lc_th_118 - 2 * h_bsd_118) - mp.log(2)), 2)}"
    )

    # Generic non-rational real quartic: all 4 choices of base root t_0
    gen = [mp.mpf(1), mp.mpf(-7) / 2, mp.mpf(-6) / 5, mp.mpf(39) / 5, mp.mpf(21) / 10]
    lc_dir_g = log_cap_direct(gen)
    vals_g = []
    for idx in range(4):
        lc_th_i, om1, om2, T, q, u0, y0, Y_inf, Delta_g = theta_capacity_from_root(gen, idx)
        li2_i = lam_inf(2 * u0, mp.mpf(0), om1, om2, T, q, Delta_g)
        li1_i = lam_inf(u0, y0, om1, om2, T, q, Delta_g)
        assert abs(lc_th_i - li2_i) < mp.mpf("1e-50")
        assert abs((li2_i - 4 * li1_i) + mp.log(abs(Y_inf))) < mp.mpf("1e-48")
        vals_g.append(lc_th_i)
    assert abs(lc_dir_g - vals_g[1]) < mp.mpf("1e-22")
    assert all(abs(v - vals_g[1]) < mp.mpf("1e-48") for v in vals_g)
    out(
        f"5. Generic quartic (4 base roots): Delta={mp.nstr(Delta_g, 20)}, "
        f"log_cap={mp.nstr(vals_g[1], 40)}, |lc_dir-lc_th|={mp.nstr(abs(lc_dir_g - vals_g[1]), 2)}"
    )

    # Independent Tate doubling limit on 37a1: h(X'(2^m P_0)) / 4^m (m = 1..5)
    Q = (F(0), F(0))
    tate_vals = []
    for m in range(1, 6):
        Q = ec_add(Q, Q, F(0), F(1))
        hQ = mp.log(max(abs(Q[0].numerator), Q[0].denominator))
        tate_vals.append(hQ / (4 ** m))
    h_bsd_37 = mp.mpf("0.0511114082399688402358860997569420216095382022808")
    assert abs(tate_vals[-1] - h_bsd_37) < mp.mpf("1e-3")
    out(f"6. 37a1 Tate limit m=1..5: {[mp.nstr(v, 10) for v in tate_vals]}")

    # 7. Exhaustive 35-pair Somos-4 grid c in [-2, 2], d in [-3, 3], n = 1..5
    grid_pairs = 0
    for c_par in range(-2, 3):
        for d_par in range(-3, 4):
            s_seq = quad_hankel_series([1 - c_par, -d_par], 12)
            # Confirm match with series_moments
            s_ref = [int(v) for v in series_moments(F(c_par), F(d_par), 11)]
            assert s_seq[:11] == s_ref[:11]
            g = math.gcd(abs(1 - c_par), abs(d_par))
            for n in range(1, 6):
                M_rect = [[s_seq[i + j] for j in range(n + 1)] for i in range(n)]
                M_sq = [[s_seq[i + j] for j in range(n)] for i in range(n)]
                snf_r = snf_int(M_rect)
                snf_s = snf_int(M_sq)
                Hn = abs(int(det_frac(M_sq)))
                if g == 1:
                    assert snf_r == [1] * n
                    assert snf_s == [1] * (n - 1) + [Hn]
                elif g == 0:
                    assert all(v == 0 for row in M_rect for v in row)
                    assert snf_r == [0] * n
                else:
                    assert snf_r != [1] * n
            grid_pairs += 1
    # Concrete n=2 witness on 37a1: M(2,3) = [[1,1,3],[1,3,8]]
    s_37 = quad_hankel_series([1, -1], 6)
    M23_37 = [[s_37[i + j] for j in range(3)] for i in range(2)]
    assert M23_37 == [[1, 1, 3], [1, 3, 8]]
    assert int(det_frac([[1, 1], [1, 3]])) == 2
    assert int(det_frac([[1, 3], [3, 8]])) == -1
    out(f"7. Somos-4 Hankel SNF grid c in [-2,2], d in [-3,3] ({grid_pairs} pairs, n=1..5) + 37a1 M(2,3): PASS")

    # 8. Higher-b sharp floor((b+1)/2) bound (b = 2, 3, 4; n = 1..6) and necessity witness B = 1 + T^{-2}
    s_bad = quad_hankel_series([1, 0, 1], 8)
    assert s_bad[:5] == [1, 2, 6, 16, 48]
    M_bad = [[s_bad[i + j] for j in range(4)] for i in range(2)]
    assert snf_int(M_bad) == [1, 2]
    higher_b_cases = [
        (2, [0, 0, 1]),
        (2, [1, 1, 1]),
        (2, [3, 1, 2]),
        (3, [0, 0, 0, 1]),
        (3, [1, 0, 0, 1]),
        (4, [0, 0, 0, 0, 1]),
    ]
    for b_deg, B_c in higher_b_cases:
        s_seq = quad_hankel_series(B_c, 20)
        bound = (b_deg + 1) // 2
        for n in range(1, 7):
            M_rect = [[s_seq[i + j] for j in range(n + b_deg)] for i in range(n)]
            M_sq = [[s_seq[i + j] for j in range(n)] for i in range(n)]
            assert snf_int(M_rect) == [1] * n
            snf_s = snf_int(M_sq)
            nonunits = sum(1 for x in snf_s if x != 1)
            assert nonunits <= bound
            if b_deg == 2:
                assert snf_s == [1] * (n - 1) + [abs(int(det_frac(M_sq)))]
        if B_c[:-1] == [0] * b_deg and B_c[-1] == 1:
            assert all(s_seq[j] == 0 for j in range(b_deg))
            assert s_seq[b_deg] == 1
            assert all(s_seq[i + j] == 0 for i in range(bound) for j in range(bound))
    out("8. Higher-b sharp floor((b+1)/2) bound (b=2,3,4; 6 polynomials, n=1..6) + necessity witness B=1+T^{-2} (SNF=(1,2)): PASS")

    # 9. Stationary Gaussian Toeplitz PSD check for (0, 1): R_E = t_4 < 4 < L = 5, gamma(0) = 11 > 10
    rts01 = sorted(mp.re(z) for z in mp.polyroots([1, -4, 0, 4, 0]))
    R_E_01 = max(abs(rts01[0]), abs(rts01[3]))
    assert R_E_01 < mp.mpf(4)
    L_val = 5
    gamma0 = 11
    assert gamma0 > 2 * mp.mpf(1) / (1 - R_E_01 / L_val)
    s01_g = quad_hankel_series([1, -1], 20)
    gam_exact = [F(gamma0)] + [F(s01_g[k - 1], L_val ** (k - 1)) for k in range(1, 16)]
    T8_exact = [[gam_exact[abs(i - j)] for j in range(8)] for i in range(8)]
    # Exact rational Sylvester criterion on all 8 leading principal minors
    for k_sz in range(1, 9):
        sub_k = [[T8_exact[i][j] for j in range(k_sz)] for i in range(k_sz)]
        assert det_frac(sub_k) > 0
    T8_mp = mp.matrix([[mp.mpf(T8_exact[i][j].numerator) / mp.mpf(T8_exact[i][j].denominator) for j in range(8)] for i in range(8)])
    eigs_T8, _ = mp.eigsy(T8_mp)
    min_eig_T8 = min(eigs_T8)
    assert min_eig_T8 > 0
    # Verify Gamma(n, n) = D_n M(n, n) D_n and sum log sigma_j = log H_n - n(n-1) log L for n = 1..6
    for n in range(1, 7):
        G_nn = mp.matrix(
            [[mp.mpf(s01_g[i + j]) / (mp.mpf(L_val) ** (i + j)) for j in range(n)] for i in range(n)]
        )
        eigs_G, _ = mp.eigsy(G_nn)
        sv_sum = sum(mp.log(abs(ev)) for ev in eigs_G)
        Hn_val = int(det_frac([[s01_g[i + j] for j in range(n)] for i in range(n)]))
        rhs = mp.log(mp.mpf(Hn_val)) - n * (n - 1) * mp.log(mp.mpf(L_val))
        assert abs(sv_sum - rhs) < mp.mpf("1e-45")
    out(f"9. Stationary Gaussian (0,1) L={L_val}, gamma(0)={gamma0}: 8x8 Toeplitz Sylvester>0, min_eig={mp.nstr(min_eig_T8, 10)}, sv_sum n=1..6 PASS")


def main():
    lines = []

    def out(msg):
        lines.append(msg)

    run_checks(out)
    lines.append("ALL PASS")
    text = "\n".join(lines) + "\n"
    if "--check" in sys.argv[1:]:
        ref = pathlib.Path(__file__).with_name("verify_capacity.txt").read_text()
        if text != ref:
            print("MISMATCH vs verify_capacity.txt")
            sys.exit(1)
        print("CHECK OK (matches verify_capacity.txt byte-for-byte)")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
