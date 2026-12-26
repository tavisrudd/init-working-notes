#!/usr/bin/env python3
"""Exact arithmetic checks for the no-ghosts-for-spheres chapter.

Pure Python standard library (fractions.Fraction); single-threaded and
deterministic, with zero external dependencies.

Replay from this directory:
    python3 verify_spheres.py          # run all checks and print output
    python3 verify_spheres.py --check  # verify stdout matches verify_spheres.txt

Checks performed:
  1. Gegenbauer and Chebyshev reproducing-kernel sum identities (including the
     n = 2 limit) and C_s^{(n/2)}(1) = C(n+s-1, s), exact over Q for
     2 <= n <= 9 and 1 <= s <= 7 (56 pairs).
  2. Exact middle-catalecticant inverse kernel K(a, b) = B^{-1}(ev_a, ev_b)
     matching the homogenized Gegenbauer kernel, plus Bombieri norm, for
     12 pairs (n, s) with 2 <= n <= 5 and 1 <= s <= 4.
  3. Laplacian contraction identity prod_{k=2}^s 2k(2k+n-2) = ((2s)!/2) B_{n,s} (N/n)
     (including empty product for s = 1), exact over Q for 2 <= n <= 11 and
     1 <= s <= 7 (70 pairs).
  4. Binary radius identity r^{2s} = B_{2,s} for r = 2 (s+1)^{-1/(2s)} C(2s,s)^{-1/(2s)},
     exact over Q for 1 <= s <= 12.
  5. Explicit non-real SO(n, C)-boosted tight decompositions (cos a = 5/4, sin a = 3i/4)
     with non-real 2s-th roots of unity: rotated hexagon (2, 2) over Q(i, sqrt(3)),
     rotated octagon (2, 3) over Q(i, sqrt(2), sqrt(3)) with a primitive 6th root of
     unity, and rotated icosahedron (3, 2) over Q(i, sqrt(5)); verifies exact polynomial
     identity, det(Q) = 1, K(b_i, b_j) = B_{n,s}^{-1} delta_{ij}, real symmetric Gram
     matrix M, M^2 = (N/n) M, and recovery Q_rec = (n/N) A R^T = Q.
  6. Classical tight spherical (2s+1)-designs:
     - E_7 (n = 7, s = 2, N = 28): 28 vectors in Q^8 perp (1^8) (all 330 quartic tensor
       entries), plus q_7^2 = (1/12) sum_{j=1}^7 (x_j +- x_{j+1} +- x_{j+3})^4 on all
       210 quartic monomials in 7 variables (indices mod 7, B_{7,2} = 3/4, weight 1/12).
     - E_8 (n = 8, s = 3, N = 120): 120 antipodal pairs of integer vectors of norm^2 = 8
       (all 1716 sextic tensor entries, B_{8,3} = 8/15, weight 1/960).
  7. Obstructions and edge cases:
     - Fake PSD matrix M_+ = (1/2)(I_3 + J_3) for (2, 2): C_2^{(1)}(M_ij) = 3 delta_{ij}
       and PSD, yet rank 3 > 2 and M_+^2 != (3/2) M_+.
     - Gegenbauer polynomials for (3, 3), (5, 3), (4, 2) and tight candidate parameters
       (n, s) for 3 <= n <= 30, 2 <= s <= 6.
     - Scale-invariant rationality obstructions: 3/4 (and 3) and 1/125 are not rational
       squares.
     - Exact complex rank-3 decomposition of q_{1,1}^2 = (x_1^2 - x_2^2)^2 over
       Q(i, sqrt(3)) and rank-4 decomposition of q_{1,1}^3 = (x_1^2 - x_2^2)^3 over
       Q(i, sqrt(2)).
  8. The s = 2 real PSD-rank bridge constants for d = 2, 3, 7, 23 and explicit
     rank-1 PSD factorizations of J_3 + 3 I_3 (rank 2) and J_6 + 4 I_6 (rank 3).
"""
from __future__ import annotations

import argparse
import io
import itertools
import math
import pathlib
import sys
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Exact arithmetic in Q(i, sqrt(m)) with squarefree integer m >= 1
# ---------------------------------------------------------------------------

class QuadI:
    """Exact element (a + b*i) + (c + d*i)*sqrt(m) of Q(i, sqrt(m))."""

    __slots__ = ("a", "b", "c", "d", "m")

    def __init__(self, a=0, b=0, c=0, d=0, m: int = 1):
        self.m = m
        if m == 1:
            self.a = Fraction(a) + Fraction(c)
            self.b = Fraction(b) + Fraction(d)
            self.c = Fraction(0)
            self.d = Fraction(0)
        else:
            self.a = Fraction(a)
            self.b = Fraction(b)
            self.c = Fraction(c)
            self.d = Fraction(d)

    def _coerce(self, other) -> "QuadI":
        if isinstance(other, QuadI):
            if other.m == self.m:
                return other
            if other.c == 0 and other.d == 0:
                return QuadI(other.a, other.b, 0, 0, self.m)
            raise ValueError(f"Incompatible fields: m={self.m} vs m={other.m}")
        return QuadI(other, 0, 0, 0, self.m)

    def __add__(self, other):
        o = self._coerce(other)
        return QuadI(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d, self.m)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        o = self._coerce(other)
        return QuadI(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d, self.m)

    def __neg__(self):
        return QuadI(-self.a, -self.b, -self.c, -self.d, self.m)

    def __mul__(self, other):
        o = self._coerce(other)
        x0r, x0i, x1r, x1i = self.a, self.b, self.c, self.d
        y0r, y0i, y1r, y1i = o.a, o.b, o.c, o.d
        m = self.m
        z0r = x0r * y0r - x0i * y0i + m * (x1r * y1r - x1i * y1i)
        z0i = x0r * y0i + x0i * y0r + m * (x1r * y1i + x1i * y1r)
        z1r = x0r * y1r - x0i * y1i + x1r * y0r - x1i * y0i
        z1i = x0r * y1i + x0i * y1r + x1r * y0i + x1i * y0r
        return QuadI(z0r, z0i, z1r, z1i, m)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __pow__(self, e: int):
        assert e >= 0
        res = QuadI(1, 0, 0, 0, self.m)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, other):
        if isinstance(other, QuadI):
            if self.m == other.m:
                return (self.a, self.b, self.c, self.d) == (other.a, other.b, other.c, other.d)
            return (
                self.c == 0 and self.d == 0 and other.c == 0 and other.d == 0
                and self.a == other.a and self.b == other.b
            )
        f = Fraction(other)
        return self.a == f and self.b == 0 and self.c == 0 and self.d == 0

    def is_real(self) -> bool:
        return self.b == 0 and self.d == 0

    def inv(self) -> "QuadI":
        x0r, x0i, x1r, x1i = self.a, self.b, self.c, self.d
        m = self.m
        nr = (x0r * x0r - x0i * x0i) - m * (x1r * x1r - x1i * x1i)
        ni = 2 * x0r * x0i - 2 * m * x1r * x1i
        denom = nr * nr + ni * ni
        assert denom != 0
        ir = nr / denom
        ii = -ni / denom
        return QuadI(
            x0r * ir - x0i * ii,
            x0r * ii + x0i * ir,
            -(x1r * ir - x1i * ii),
            -(x1r * ii + x1i * ir),
            m,
        )

    def __truediv__(self, other):
        return self * self._coerce(other).inv()


class BiQuadI:
    """Exact element x + y*sqrt(2) of Q(i, sqrt(3))(sqrt(2)) = Q(i, sqrt(2), sqrt(3))."""

    __slots__ = ("x", "y")

    def __init__(self, x: QuadI, y: QuadI | None = None):
        assert x.m == 3
        self.x = x
        self.y = QuadI(0, 0, 0, 0, 3) if y is None else y
        assert self.y.m == 3

    def _coerce(self, other) -> "BiQuadI":
        if isinstance(other, BiQuadI):
            return other
        if isinstance(other, QuadI):
            return BiQuadI(other)
        return BiQuadI(QuadI(other, 0, 0, 0, 3))

    def __add__(self, other):
        o = self._coerce(other)
        return BiQuadI(self.x + o.x, self.y + o.y)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        o = self._coerce(other)
        return BiQuadI(self.x - o.x, self.y - o.y)

    def __neg__(self):
        return BiQuadI(-self.x, -self.y)

    def __mul__(self, other):
        o = self._coerce(other)
        return BiQuadI(self.x * o.x + (self.y * o.y) * 2, self.x * o.y + self.y * o.x)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __pow__(self, e: int):
        assert e >= 0
        res = BiQuadI(QuadI(1, 0, 0, 0, 3))
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def __eq__(self, other):
        if isinstance(other, BiQuadI):
            return self.x == other.x and self.y == other.y
        return self.x == other and self.y == 0

    def is_real(self) -> bool:
        return self.x.is_real() and self.y.is_real()


def dot_vec(u: Sequence, v: Sequence, zero):
    acc = zero
    for x, y in zip(u, v):
        acc = acc + x * y
    return acc


def matmul_gen(A: List[List], B: List[List], zero) -> List[List]:
    r, k, c = len(A), len(B), len(B[0])
    out = [[zero for _ in range(c)] for _ in range(r)]
    for i in range(r):
        for t in range(k):
            ait = A[i][t]
            if ait == 0:
                continue
            for j in range(c):
                out[i][j] = out[i][j] + ait * B[t][j]
    return out


def transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def rank_fraction(M: List[List[Fraction]]) -> int:
    A = [[Fraction(x) for x in row] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv_p = Fraction(1, 1) / A[r][c]
        A[r] = [x * inv_p for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(cols)]
        r += 1
    return r


def inv_fraction(M: List[List[Fraction]]) -> List[List[Fraction]]:
    n = len(M)
    A = [
        [Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        piv = next((i for i in range(c, n) if A[i][c] != 0), None)
        assert piv is not None, "Singular matrix"
        A[c], A[piv] = A[piv], A[c]
        inv_p = Fraction(1, 1) / A[c][c]
        A[c] = [x * inv_p for x in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[c][j] for j in range(2 * n)]
    return [row[n:] for row in A]


def psd_exact(M: List[List[Fraction]]) -> bool:
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            if A[i][j] != A[j][i]:
                return False
    left = list(range(n))
    while left:
        p = next((i for i in left if A[i][i] != 0), None)
        if p is None:
            return all(A[i][j] == 0 for i in left for j in left)
        if A[p][p] < 0:
            return False
        left.remove(p)
        row = A[p]
        d = row[p]
        for i in left:
            if A[i][p] != 0:
                c = A[i][p] / d
                for j in left:
                    A[i][j] -= c * row[j]
    return True


def is_rational_square(q: Fraction) -> bool:
    if q < 0:
        return False
    nr = math.isqrt(q.numerator)
    dr = math.isqrt(q.denominator)
    return nr * nr == q.numerator and dr * dr == q.denominator


# ---------------------------------------------------------------------------
# Combinatorics and orthogonal polynomial helpers
# ---------------------------------------------------------------------------

def compositions(n: int, d: int) -> List[Tuple[int, ...]]:
    if n == 1:
        return [(d,)]
    out = []
    for k in range(d, -1, -1):
        for rest in compositions(n - 1, d - k):
            out.append((k,) + rest)
    return out


def multi_fact(alpha: Tuple[int, ...]) -> int:
    res = 1
    for k in alpha:
        res *= math.factorial(k)
    return res


def gegenbauer_coeffs(s: int, lam: Fraction) -> List[Fraction]:
    """Coefficients [c_0, ..., c_s] of C_s^{(lam)}(t) for lam > 0."""
    if s == 0:
        return [Fraction(1)]
    if s == 1:
        return [Fraction(0), 2 * lam]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), 2 * lam]
    for k in range(2, s + 1):
        pk = [Fraction(0)] * (k + 1)
        c1 = Fraction(2) * (k + lam - 1) / k
        c2 = Fraction(k + 2 * lam - 2) / k
        for i, v in enumerate(p1):
            pk[i + 1] += c1 * v
        for i, v in enumerate(p0):
            pk[i] -= c2 * v
        p0, p1 = p1, pk
    return p1


def chebyshev_t_coeffs(s: int) -> List[Fraction]:
    """Coefficients [c_0, ..., c_s] of T_s(t)."""
    if s == 0:
        return [Fraction(1)]
    if s == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for _ in range(2, s + 1):
        pk = [Fraction(0)] * (len(p1) + 1)
        for i, v in enumerate(p1):
            pk[i + 1] += 2 * v
        for i, v in enumerate(p0):
            pk[i] -= v
        p0, p1 = p1, pk
    return p1


def eval_poly(coeffs: Sequence[Fraction], x, zero=None):
    acc = zero if zero is not None else Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def c_ns(n: int, s: int) -> Fraction:
    res = Fraction(1)
    for j in range(s):
        res *= Fraction(2 * j + 1, 2 * j + n)
    return res


def B_ns(n: int, s: int) -> Fraction:
    T = math.comb(n + s - 1, s)
    return Fraction(1, T) / c_ns(n, s)


def qn_pow_coeffs(n: int, s: int) -> Dict[Tuple[int, ...], Fraction]:
    s_fact = math.factorial(s)
    out: Dict[Tuple[int, ...], Fraction] = {}
    for alpha in compositions(n, s):
        out[tuple(2 * k for k in alpha)] = Fraction(s_fact, multi_fact(alpha))
    return out


def linear_power_coeff(vec: Sequence, d: int, alpha: Tuple[int, ...], one):
    prod = one
    for v, k in zip(vec, alpha):
        if k:
            prod = prod * (v ** k)
    return prod * Fraction(math.factorial(d), multi_fact(alpha))


# ---------------------------------------------------------------------------
# Check sections
# ---------------------------------------------------------------------------

def check_1_gegenbauer_sums() -> List[str]:
    lines = ["=== 1. Gegenbauer and Chebyshev reproducing-kernel sum identities ==="]
    pairs = 0
    for n in range(2, 10):
        for s in range(1, 8):
            pairs += 1
            N = math.comb(n + s - 1, s)
            target = gegenbauer_coeffs(s, Fraction(n, 2))
            assert eval_poly(target, Fraction(1)) == N
            acc = [Fraction(0)] * (s + 1)
            if n == 2:
                for d in range(s, -1, -2):
                    eps = Fraction(1) if d == 0 else Fraction(2)
                    t_poly = chebyshev_t_coeffs(d)
                    for i, v in enumerate(t_poly):
                        acc[i] += eps * v
            else:
                lam = Fraction(n - 2, 2)
                for d in range(s, -1, -2):
                    wt = (d + lam) / lam
                    g_poly = gegenbauer_coeffs(d, lam)
                    for i, v in enumerate(g_poly):
                        acc[i] += wt * v
            assert acc == target, f"Sum mismatch for (n={n}, s={s})"
    lines.append(f"  OK {pairs} pairs (2<=n<=9, 1<=s<=7): exact sum identity and C_s^(n/2)(1)=C(n+s-1,s)")
    return lines


def check_2_reproducing_kernel() -> List[str]:
    lines = ["=== 2. Middle-catalecticant inverse kernel K(a,b) and Bombieri norm ==="]
    cases = [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2), (4, 3), (5, 1), (5, 2)]
    for n, s in cases:
        basis = compositions(n, s)
        N = len(basis)
        assert N == math.comb(n + s - 1, s)
        qcoeffs = qn_pow_coeffs(n, s)
        fact_2s = math.factorial(2 * s)
        B = [[Fraction(0)] * N for _ in range(N)]
        for i, alpha in enumerate(basis):
            for j, beta in enumerate(basis):
                gamma = tuple(a + b for a, b in zip(alpha, beta))
                if gamma in qcoeffs:
                    B[i][j] = qcoeffs[gamma] * Fraction(multi_fact(gamma), fact_2s)
        assert psd_exact(B), f"B not PD for {(n, s)}"
        Binv = inv_fraction(B)
        K_cat = {
            (basis[i], basis[j]): Binv[i][j]
            for i in range(N) for j in range(N) if Binv[i][j] != 0
        }
        cval = c_ns(n, s)
        g = gegenbauer_coeffs(s, Fraction(n, 2))
        K_geg: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], Fraction] = {}
        for d in range(s, -1, -2):
            k = (s - d) // 2
            coeff = cval * g[d]
            if coeff == 0:
                continue
            for p_ab in compositions(n, d):
                mult_ab = Fraction(math.factorial(d), multi_fact(p_ab))
                for p_aa in compositions(n, k):
                    mult_aa = Fraction(math.factorial(k), multi_fact(p_aa))
                    for p_bb in compositions(n, k):
                        mult_bb = Fraction(math.factorial(k), multi_fact(p_bb))
                        ea = tuple(p_ab[t] + 2 * p_aa[t] for t in range(n))
                        eb = tuple(p_ab[t] + 2 * p_bb[t] for t in range(n))
                        K_geg[(ea, eb)] = K_geg.get((ea, eb), Fraction(0)) + coeff * mult_ab * mult_aa * mult_bb
        K_geg = {k: v for k, v in K_geg.items() if v != 0}
        assert K_cat == K_geg, f"Kernel mismatch for {(n, s)}"
        bom = sum(qcoeffs[gam] ** 2 * Fraction(multi_fact(gam), fact_2s) for gam in qcoeffs)
        assert bom == Fraction(1) / cval, f"Bombieri norm mismatch for {(n, s)}"
        lines.append(f"  OK (n={n}, s={s}): N={N}, c_ns={cval}, B_ns={B_ns(n, s)}, terms(K)={len(K_cat)}")
    return lines


def check_3_laplacian_and_4_binary_radius() -> List[str]:
    lines = ["=== 3. Laplacian contraction constant and 4. binary radius formula ==="]
    pairs = 0
    for n in range(2, 12):
        for s in range(1, 8):
            pairs += 1
            N = math.comb(n + s - 1, s)
            lhs = Fraction(1)
            for k in range(2, s + 1):
                lhs *= 2 * k * (2 * k + n - 2)
            rhs = Fraction(math.factorial(2 * s), 2) * B_ns(n, s) * Fraction(N, n)
            assert lhs == rhs, f"Contraction mismatch for (n={n}, s={s})"
    # Direct coefficient check of Delta^{s-1}(q_n^s) at x_1^2 for (n, s) in small range
    for n, s in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 2)]:
        N = math.comb(n + s - 1, s)
        qcoeffs = qn_pow_coeffs(n, s)
        lhs_x1 = Fraction(0)
        for beta in compositions(n, s - 1):
            gam = tuple(2 * beta[t] + (2 if t == 0 else 0) for t in range(n))
            lhs_x1 += Fraction(math.factorial(s - 1), multi_fact(beta)) * qcoeffs[gam] * Fraction(multi_fact(gam), 2)
        rhs_x1 = Fraction(math.factorial(2 * s), 2) * B_ns(n, s) * Fraction(N, n)
        assert lhs_x1 == rhs_x1
    lines.append(f"  OK Laplacian contraction: {pairs} pairs (2<=n<=11, 1<=s<=7), plus 7 direct operator checks")

    for s in range(1, 13):
        r_pow_2s = Fraction(2 ** (2 * s), (s + 1) * math.comb(2 * s, s))
        assert r_pow_2s == B_ns(2, s), f"Binary radius mismatch at s={s}"
    lines.append("  OK binary radius r^{2s} = 2^{2s} / ((s+1) C(2s,s)) = B_{2,s} for 1<=s<=12")
    return lines


def _verify_complex_decomp(
    label: str,
    n: int,
    s: int,
    real_pts: List[List],
    Q: List[List],
    zetas: List,
    zero,
    one,
) -> str:
    N = math.comb(n + s - 1, s)
    assert len(real_pts) == N and len(zetas) == N
    Bval = B_ns(n, s)
    cval = c_ns(n, s)
    g = gegenbauer_coeffs(s, Fraction(n, 2))

    QtQ = matmul_gen(transpose(Q), Q, zero)
    for i in range(n):
        for j in range(n):
            assert QtQ[i][j] == (one if i == j else zero), f"{label}: Q not orthogonal"
    if n == 2:
        assert Q[0][0] * Q[1][1] - Q[0][1] * Q[1][0] == one, f"{label}: det(Q) != 1"
    for r in real_pts:
        assert all(x.is_real() for x in r), f"{label}: r not real"
        assert dot_vec(r, r, zero) == one, f"{label}: r not unit"

    for z in zetas:
        assert z ** (2 * s) == one, f"{label}: zeta^(2s) != 1"
    assert any(not z.is_real() for z in zetas), f"{label}: expected non-real root of unity"

    A_cols = []
    B_cols = []
    for r, z in zip(real_pts, zetas):
        a = [sum((Q[i][t] * r[t] for t in range(n)), zero) for i in range(n)]
        A_cols.append(a)
        B_cols.append([z * ai for ai in a])
    assert any(not x.is_real() for b in B_cols for x in b)

    qcoeffs = qn_pow_coeffs(n, s)
    for alpha in compositions(n, 2 * s):
        tot = zero
        for b in B_cols:
            tot = tot + linear_power_coeff(b, 2 * s, alpha, one)
        expected = one * qcoeffs.get(alpha, Fraction(0))
        assert tot * Bval == expected, f"{label}: poly mismatch at {alpha}"

    def eval_K(u, v):
        uu = dot_vec(u, u, zero)
        vv = dot_vec(v, v, zero)
        uv = dot_vec(u, v, zero)
        acc = zero
        for d in range(s, -1, -2):
            k = (s - d) // 2
            if g[d] != 0:
                acc = acc + (one * g[d]) * (uv ** d) * (uu ** k) * (vv ** k)
        return acc * cval

    Binv_scalar = one * (Fraction(1) / Bval)
    for i in range(N):
        for j in range(N):
            assert eval_K(B_cols[i], B_cols[j]) == (Binv_scalar if i == j else zero)

    M = [[dot_vec(A_cols[i], A_cols[j], zero) for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(N):
            assert M[i][j].is_real() and M[i][j] == M[j][i]
            if i != j:
                assert eval_poly(g, M[i][j], zero) == zero
    M2 = matmul_gen(M, M, zero)
    scale = one * Fraction(N, n)
    for i in range(N):
        for j in range(N):
            assert M2[i][j] == scale * M[i][j]

    A_mat = transpose(A_cols)
    R_mat = transpose(real_pts)
    Q_rec = [[x * Fraction(n, N) for x in row] for row in matmul_gen(A_mat, transpose(R_mat), zero)]
    assert Q_rec == Q
    assert matmul_gen(Q_rec, R_mat, zero) == A_mat
    return (
        f"  OK {label}: (n={n}, s={s}, N={N}), nonreal zeta & Q, poly exact, "
        f"K=B^-1*I, M real, M^2=({N}/{n})M, Q_rec=Q in SO({n},C)"
    )


def check_5_complex_boosts() -> List[str]:
    lines = ["=== 5. Explicit non-real SO(n,C)-boosted tight decompositions ==="]
    h = Fraction(1, 2)

    # (n=2, s=2) rotated hexagon over Q(i, sqrt(3))
    z0_3 = QuadI(0, 0, 0, 0, 3)
    z1_3 = QuadI(1, 0, 0, 0, 3)
    s3 = QuadI(0, 0, 1, 0, 3)
    hex_pts = [[z1_3, z0_3], [QuadI(h, 0, 0, 0, 3), s3 * h], [QuadI(-h, 0, 0, 0, 3), s3 * h]]
    Q2_3 = [
        [QuadI(Fraction(5, 4), 0, 0, 0, 3), QuadI(0, Fraction(-3, 4), 0, 0, 3)],
        [QuadI(0, Fraction(3, 4), 0, 0, 3), QuadI(Fraction(5, 4), 0, 0, 0, 3)],
    ]
    lines.append(_verify_complex_decomp(
        "rotated hexagon (z=1,i,-1)", 2, 2, hex_pts, Q2_3,
        [z1_3, QuadI(0, 1, 0, 0, 3), -z1_3], z0_3, z1_3,
    ))
    lines.append(_verify_complex_decomp(
        "rotated hexagon (z=i,-i,1)", 2, 2, hex_pts, Q2_3,
        [QuadI(0, 1, 0, 0, 3), QuadI(0, -1, 0, 0, 3), z1_3], z0_3, z1_3,
    ))

    # (n=2, s=3) rotated octagon over Q(i, sqrt(2), sqrt(3)) with primitive 6th root z6
    bz0 = BiQuadI(z0_3)
    bz1 = BiQuadI(z1_3)
    bs2h = BiQuadI(z0_3, QuadI(h, 0, 0, 0, 3))
    oct_pts = [[bz1, bz0], [bs2h, bs2h], [bz0, bz1], [-bs2h, bs2h]]
    bQ2 = [
        [BiQuadI(QuadI(Fraction(5, 4), 0, 0, 0, 3)), BiQuadI(QuadI(0, Fraction(-3, 4), 0, 0, 3))],
        [BiQuadI(QuadI(0, Fraction(3, 4), 0, 0, 3)), BiQuadI(QuadI(Fraction(5, 4), 0, 0, 0, 3))],
    ]
    z6 = BiQuadI(QuadI(h, 0, 0, h, 3))  # 1/2 + i*sqrt(3)/2
    lines.append(_verify_complex_decomp(
        "rotated octagon (z=1,z6,z6^2,-1)", 2, 3, oct_pts, bQ2,
        [bz1, z6, z6 ** 2, -bz1], bz0, bz1,
    ))

    # (n=3, s=2) rotated icosahedron over Q(i, sqrt(5))
    z0_5 = QuadI(0, 0, 0, 0, 5)
    z1_5 = QuadI(1, 0, 0, 0, 5)
    phi = (z1_5 + QuadI(0, 0, 1, 0, 5)) * h
    ico_v = [
        [z0_5, z1_5, phi], [z0_5, z1_5, -phi],
        [z1_5, phi, z0_5], [z1_5, -phi, z0_5],
        [phi, z0_5, z1_5], [-phi, z0_5, z1_5],
    ]
    norm2 = dot_vec(ico_v[0], ico_v[0], z0_5)
    assert norm2 == QuadI(Fraction(5, 2), 0, Fraction(1, 2), 0, 5)
    for i in range(6):
        assert dot_vec(ico_v[i], ico_v[i], z0_5) == norm2
        for j in range(6):
            if i != j:
                ip = dot_vec(ico_v[i], ico_v[j], z0_5)
                assert ip * ip * 5 == norm2 * norm2
    Q3 = [
        [QuadI(Fraction(5, 4), 0, 0, 0, 5), QuadI(0, Fraction(-3, 4), 0, 0, 5), z0_5],
        [QuadI(0, Fraction(3, 4), 0, 0, 5), QuadI(Fraction(5, 4), 0, 0, 0, 5), z0_5],
        [z0_5, z0_5, z1_5],
    ]
    QtQ3 = matmul_gen(transpose(Q3), Q3, z0_5)
    for i in range(3):
        for j in range(3):
            assert QtQ3[i][j] == (z1_5 if i == j else z0_5)
    det_Q3 = (
        Q3[0][0] * (Q3[1][1] * Q3[2][2] - Q3[1][2] * Q3[2][1])
        - Q3[0][1] * (Q3[1][0] * Q3[2][2] - Q3[1][2] * Q3[2][0])
        + Q3[0][2] * (Q3[1][0] * Q3[2][1] - Q3[1][1] * Q3[2][0])
    )
    assert det_Q3 == z1_5
    zetas_ico = [z1_5, QuadI(0, 1, 0, 0, 5), -z1_5, QuadI(0, -1, 0, 0, 5), QuadI(0, 1, 0, 0, 5), z1_5]
    A_ico, B_ico = [], []
    for v, z in zip(ico_v, zetas_ico):
        a = [sum((Q3[i][t] * v[t] for t in range(3)), z0_5) for i in range(3)]
        A_ico.append(a)
        B_ico.append([z * x for x in a])
    scale_ico = (z1_5 * B_ns(3, 2)) / (norm2 * norm2)
    q32 = qn_pow_coeffs(3, 2)
    for alpha in compositions(3, 4):
        tot = z0_5
        for b in B_ico:
            tot = tot + linear_power_coeff(b, 4, alpha, z1_5)
        assert tot * scale_ico == QuadI(q32.get(alpha, Fraction(0)), 0, 0, 0, 5)
    g32 = gegenbauer_coeffs(2, Fraction(3, 2))
    c32 = c_ns(3, 2)
    Binv_ico = (z1_5 * (Fraction(1) / B_ns(3, 2))) * (norm2 * norm2)
    for i in range(6):
        for j in range(6):
            uu = dot_vec(B_ico[i], B_ico[i], z0_5)
            vv = dot_vec(B_ico[j], B_ico[j], z0_5)
            uv = dot_vec(B_ico[i], B_ico[j], z0_5)
            kval = ((z1_5 * g32[2]) * (uv * uv) + (z1_5 * g32[0]) * uu * vv) * c32
            assert kval == (Binv_ico if i == j else z0_5)
    M_ico = [[dot_vec(A_ico[i], A_ico[j], z0_5) / norm2 for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            assert M_ico[i][j].is_real() and M_ico[i][j] == M_ico[j][i]
            if i != j:
                assert eval_poly(g32, M_ico[i][j], z0_5) == z0_5
    M2_ico = matmul_gen(M_ico, M_ico, z0_5)
    assert all(M2_ico[i][j] == M_ico[i][j] * 2 for i in range(6) for j in range(6))
    Q_rec = [[x * Fraction(3, 6) / norm2 for x in row] for row in matmul_gen(transpose(A_ico), ico_v, z0_5)]
    assert Q_rec == Q3
    lines.append(
        "  OK rotated icosahedron (z in {1,-1,i,-i}): (n=3, s=2, N=6), nonreal zeta & Q, "
        "poly exact (15 monomials), K=B^-1*norm^4*I, M in Q(sqrt(5)), M^2=2M, Q_rec=Q3 in SO(3,C)"
    )
    return lines


def check_6_real_designs() -> List[str]:
    lines = ["=== 6. Classical tight spherical (2s+1)-designs: E_7 and E_8 ==="]
    # E_7 in Q^8 perp (1^8)
    e7 = [tuple(3 if i in c else -1 for i in range(8)) for c in itertools.combinations(range(8), 2)]
    assert len(e7) == 28
    assert all(sum(v) == 0 and sum(x * x for x in v) == 24 for v in e7)
    g72 = gegenbauer_coeffs(2, Fraction(7, 2))
    M7 = [[Fraction(sum(a * b for a, b in zip(x, y)), 24) for y in e7] for x in e7]
    for i in range(28):
        assert M7[i][i] == 1
        for j in range(28):
            if i != j:
                assert M7[i][j] in (Fraction(1, 3), Fraction(-1, 3))
                assert eval_poly(g72, M7[i][j]) == 0
    M7_sq = [[sum(M7[i][k] * M7[k][j] for k in range(28)) for j in range(28)] for i in range(28)]
    assert all(M7_sq[i][j] == 4 * M7[i][j] for i in range(28) for j in range(28))
    assert rank_fraction(M7) == 7
    P = [[Fraction(1 if i == j else 0) - Fraction(1, 8) for j in range(8)] for i in range(8)]
    scale7 = Fraction(24 * 24, 1) / B_ns(7, 2)
    count7 = 0
    for i, j, k, l in itertools.combinations_with_replacement(range(8), 4):
        count7 += 1
        lhs = Fraction(sum(v[i] * v[j] * v[k] * v[l] for v in e7))
        rhs = (scale7 / 3) * (P[i][j] * P[k][l] + P[i][k] * P[j][l] + P[i][l] * P[j][k])
        assert lhs == rhs
    assert count7 == 330

    # E_7 in Q^7: q_7^2 = (1/12) sum_{j=0}^6 (x_j +- x_{j+1} +- x_{j+3})^4 (indices mod 7)
    e7_q7 = []
    for j in range(7):
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                v = [0] * 7
                v[j] = 1
                v[(j + 1) % 7] = s1
                v[(j + 3) % 7] = s2
                e7_q7.append(tuple(v))
    assert len(e7_q7) == 28
    assert all(sum(x * x for x in v) == 3 for v in e7_q7)
    w7 = B_ns(7, 2) / 9
    assert w7 == Fraction(1, 12)
    q72 = qn_pow_coeffs(7, 2)
    comp74 = compositions(7, 4)
    assert len(comp74) == 210
    for alpha in comp74:
        tot = sum(linear_power_coeff(v, 4, alpha, Fraction(1)) for v in e7_q7)
        assert tot * w7 == q72.get(alpha, Fraction(0))
    lines.append(
        f"  OK E_7 (n=7, s=2, N=28): B_7,2={B_ns(7,2)}, weight={w7}; "
        f"Q^8 perp (1^8) exact on 330 quartic tensor entries; Q^7 exact on 210 quartic monomials"
    )

    # E_8: 120 antipodal pairs of integer vectors of norm^2 = 8
    e8_roots: List[Tuple[int, ...]] = []
    for i, j in itertools.combinations(range(8), 2):
        for si in (-2, 2):
            for sj in (-2, 2):
                v = [0] * 8
                v[i], v[j] = si, sj
                e8_roots.append(tuple(v))
    for signs in itertools.product((-1, 1), repeat=8):
        if signs.count(-1) % 2 == 0:
            e8_roots.append(signs)
    assert len(e8_roots) == 240
    e8 = [v for v in e8_roots if next(x for x in v if x != 0) > 0]
    assert len(e8) == 120 and all(sum(x * x for x in v) == 8 for v in e8)
    g83 = gegenbauer_coeffs(3, Fraction(8, 2))
    ips = set()
    for i in range(120):
        for j in range(i + 1, 120):
            ip = Fraction(sum(a * b for a, b in zip(e8[i], e8[j])), 8)
            ips.add(ip)
            assert eval_poly(g83, ip) == 0
    assert ips == {Fraction(-1, 2), Fraction(0), Fraction(1, 2)}
    for i in range(8):
        for j in range(8):
            assert sum(v[i] * v[j] for v in e8) == (120 if i == j else 0)
    w8 = B_ns(8, 3) / (8 ** 3)
    assert w8 == Fraction(1, 960)
    scale8 = Fraction(512, 15) / B_ns(8, 3)
    pairings = [
        ((0, 1), (2, 3), (4, 5)), ((0, 1), (2, 4), (3, 5)), ((0, 1), (2, 5), (3, 4)),
        ((0, 2), (1, 3), (4, 5)), ((0, 2), (1, 4), (3, 5)), ((0, 2), (1, 5), (3, 4)),
        ((0, 3), (1, 2), (4, 5)), ((0, 3), (1, 4), (2, 5)), ((0, 3), (1, 5), (2, 4)),
        ((0, 4), (1, 2), (3, 5)), ((0, 4), (1, 3), (2, 5)), ((0, 4), (1, 5), (2, 3)),
        ((0, 5), (1, 2), (3, 4)), ((0, 5), (1, 3), (2, 4)), ((0, 5), (1, 4), (2, 3)),
    ]
    count8 = 0
    for idx in itertools.combinations_with_replacement(range(8), 6):
        count8 += 1
        lhs = sum(v[idx[0]] * v[idx[1]] * v[idx[2]] * v[idx[3]] * v[idx[4]] * v[idx[5]] for v in e8)
        p_sum = sum(
            1 for (a, b), (c, d), (e, f) in pairings
            if idx[a] == idx[b] and idx[c] == idx[d] and idx[e] == idx[f]
        )
        assert Fraction(lhs) == scale8 * p_sum
    assert count8 == 1716
    lines.append(
        f"  OK E_8 (n=8, s=3, N=120): B_8,3={B_ns(8,3)}, weight={w8}; "
        f"inner prods in {{1,0,+-1/2}}, exact on 1716 sextic tensor entries"
    )
    return lines


def check_7_obstructions_and_indefinite() -> List[str]:
    lines = ["=== 7. Obstructions, rationality, candidates, and indefinite forms ==="]
    g22 = gegenbauer_coeffs(2, Fraction(1))
    M_fake = [
        [Fraction(1), Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(1), Fraction(1, 2)],
        [Fraction(1, 2), Fraction(1, 2), Fraction(1)],
    ]
    assert all(eval_poly(g22, M_fake[i][j]) == (3 if i == j else 0) for i in range(3) for j in range(3))
    assert psd_exact(M_fake) and rank_fraction(M_fake) == 3
    M_fake_sq01 = sum(M_fake[0][k] * M_fake[k][1] for k in range(3))
    assert M_fake_sq01 != Fraction(3, 2) * M_fake[0][1]
    lines.append("  OK fake M_+ for (2,2): C_2^(1)(M_ij)=3 delta_ij and PSD, yet rank=3>2 and M^2!=(3/2)M")

    assert gegenbauer_coeffs(3, Fraction(3, 2)) == [Fraction(0), Fraction(-15, 2), Fraction(0), Fraction(35, 2)]
    assert gegenbauer_coeffs(3, Fraction(5, 2)) == [Fraction(0), Fraction(-35, 2), Fraction(0), Fraction(105, 2)]
    assert gegenbauer_coeffs(2, Fraction(2)) == [Fraction(-2), Fraction(0), Fraction(12)]
    assert 5 % 3 == 2 and all(3 * m * m - 4 != 5 for m in range(1, 20))
    lines.append("  OK Gegenbauer polys for (3,3), (5,3) [5=2 mod 3, not 3m^2-4], and (4,2)")

    assert not is_rational_square(Fraction(3, 4))
    assert not is_rational_square(Fraction(3))
    assert not is_rational_square(Fraction(1, 125))
    lines.append("  OK rationality obstructions: 3/4, 3, and 1/125 are not squares in Q")

    # Tight spherical (2s+1)-design candidates in 3 <= n <= 30, 2 <= s <= 6
    cands = []
    for s in range(2, 7):
        for n in range(3, 31):
            ok = (
                (s == 2 and (n == 3 or any(n == m * m - 2 for m in range(3, 9, 2))))
                or (s == 3 and any(n == 3 * m * m - 4 for m in range(2, 6)))
                or (s == 5 and n == 24)
            )
            if ok:
                N = math.comb(n + s - 1, s)
                cands.append((n, s, N, 2 * N, B_ns(n, s)))
    assert [(n, s, N) for n, s, N, _, _ in cands] == [
        (3, 2, 6), (7, 2, 28), (23, 2, 276), (8, 3, 120), (23, 3, 2300), (24, 5, 98280),
    ]
    lines.append(
        "  OK candidate parameters (n<=30, 2<=s<=6): "
        + ", ".join(f"({n},{s}:N={N},|X|={sz})" for n, s, N, sz, _ in cands)
    )

    # Exact complex rank-3 decomposition of q_{1,1}^2 = (x_1^2 - x_2^2)^2 over Q(i, sqrt(3))
    h = Fraction(1, 2)
    z0_3, z1_3 = QuadI(0, 0, 0, 0, 3), QuadI(1, 0, 0, 0, 3)
    q11_2_vecs = [
        [z1_3, z0_3],
        [QuadI(h, 0, 0, 0, 3), QuadI(0, 0, 0, h, 3)],
        [QuadI(-h, 0, 0, 0, 3), QuadI(0, 0, 0, h, 3)],
    ]
    exp_q11_2 = {(4, 0): Fraction(1), (2, 2): Fraction(-2), (0, 4): Fraction(1)}
    for alpha in compositions(2, 4):
        tot = sum((linear_power_coeff(b, 4, alpha, z1_3) for b in q11_2_vecs), z0_3)
        assert tot * B_ns(2, 2) == QuadI(exp_q11_2.get(alpha, Fraction(0)), 0, 0, 0, 3)

    # Exact complex rank-4 decomposition of q_{1,1}^3 = (x_1^2 - x_2^2)^3 over Q(i, sqrt(2))
    z0_2, z1_2 = QuadI(0, 0, 0, 0, 2), QuadI(1, 0, 0, 0, 2)
    s2h = QuadI(0, 0, h, 0, 2)
    minus_i = QuadI(0, -1, 0, 0, 2)
    q11_3_vecs = [
        [z1_2, z0_2],
        [s2h, minus_i * s2h],
        [z0_2, minus_i],
        [-s2h, minus_i * s2h],
    ]
    exp_q11_3 = {(6, 0): Fraction(1), (4, 2): Fraction(-3), (2, 4): Fraction(3), (0, 6): Fraction(-1)}
    assert B_ns(2, 3) == Fraction(4, 5)
    for alpha in compositions(2, 6):
        tot = sum((linear_power_coeff(b, 6, alpha, z1_2) for b in q11_3_vecs), z0_2)
        assert tot * B_ns(2, 3) == QuadI(exp_q11_3.get(alpha, Fraction(0)), 0, 0, 0, 2)
    lines.append("  OK q_{1,1}^2 (rank 3 over Q(i,sqrt(3))) and q_{1,1}^3 (rank 4 over Q(i,sqrt(2))) exact")
    return lines


def check_8_psd_rank_bridge() -> List[str]:
    lines = ["=== 8. The s=2 real PSD-rank bridge constants and small factorizations ==="]
    for d in (2, 3, 7, 23):
        N = math.comb(d + 1, 2)
        alpha2 = Fraction(1, d + 2)
        assert N * (d + 2) == d * (N + d + 1)
        assert 1 + (N - 1) * alpha2 == Fraction(N, d)
        assert (1 - alpha2) + alpha2 * Fraction(N, d) == Fraction(3 * (d + 1), 2 * (d + 2))
        assert Fraction(1) / B_ns(d, 2) == Fraction(3 * (d + 1), 2 * (d + 2))
        assert (N + d + 1) * Fraction(d, N) == d + 2
        assert (N + d + 1) * Fraction(d, N) * alpha2 == 1
        assert Fraction(N * (d - 1), N - d) == d + 1
    # Explicit rank-1 PSD factorization of J_3 + 3 I_3 (d=2, hexagon) over Q(sqrt(3))
    h = Fraction(1, 2)
    z0_3, z1_3 = QuadI(0, 0, 0, 0, 3), QuadI(1, 0, 0, 0, 3)
    s3 = QuadI(0, 0, 1, 0, 3)
    hex_r = [[z1_3, z0_3], [QuadI(h, 0, 0, 0, 3), s3 * h], [QuadI(-h, 0, 0, 0, 3), s3 * h]]
    for i in range(3):
        for j in range(3):
            ip = dot_vec(hex_r[i], hex_r[j], z0_3)
            val = ip * ip * 4
            assert val == QuadI(4 if i == j else 1, 0, 0, 0, 3)
    # Explicit rank-1 PSD factorization of J_6 + 4 I_6 (d=3, icosahedron) over Q(sqrt(5))
    z0_5, z1_5 = QuadI(0, 0, 0, 0, 5), QuadI(1, 0, 0, 0, 5)
    phi = (z1_5 + QuadI(0, 0, 1, 0, 5)) * h
    ico_v = [
        [z0_5, z1_5, phi], [z0_5, z1_5, -phi],
        [z1_5, phi, z0_5], [z1_5, -phi, z0_5],
        [phi, z0_5, z1_5], [-phi, z0_5, z1_5],
    ]
    n2 = dot_vec(ico_v[0], ico_v[0], z0_5)
    for i in range(6):
        for j in range(6):
            ip = dot_vec(ico_v[i], ico_v[j], z0_5)
            val = (ip * ip * 5) / (n2 * n2)
            assert val == QuadI(5 if i == j else 1, 0, 0, 0, 5)
    lines.append("  OK constants for d in {2,3,7,23}, plus rank-2 J_3+3I_3 and rank-3 J_6+4I_6 factorizations")
    return lines


def run_all() -> str:
    buf = io.StringIO()
    sections = [
        check_1_gegenbauer_sums(),
        check_2_reproducing_kernel(),
        check_3_laplacian_and_4_binary_radius(),
        check_5_complex_boosts(),
        check_6_real_designs(),
        check_7_obstructions_and_indefinite(),
        check_8_psd_rank_bridge(),
    ]
    for sec in sections:
        for line in sec:
            buf.write(line + "\n")
    buf.write("ALL SPHERE CHECKS PASSED\n")
    return buf.getvalue()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare output with verify_spheres.txt")
    args = parser.parse_args()
    out = run_all()
    if args.check:
        expected_path = pathlib.Path(__file__).resolve().parent / "verify_spheres.txt"
        expected = expected_path.read_text(encoding="utf-8")
        if out != expected:
            print("CHECK FAILED: output differs from verify_spheres.txt", file=sys.stderr)
            return 1
        print("CHECK PASSED: output matches verify_spheres.txt byte-for-byte")
        return 0
    sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
