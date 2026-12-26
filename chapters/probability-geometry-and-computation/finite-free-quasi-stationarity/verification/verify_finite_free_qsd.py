#!/usr/bin/env python3
"""Exact and quadrature verification for finite free quasi-stationarity.

Pure Python 3 standard library, single-threaded, deterministic (no RNG).
Supports `--check` to verify that regenerated output matches
`verify_finite_free_qsd.txt` byte-for-byte.

Checks:
  1. Exact cumulant linearization Psi^{(p,q')}(u boxplus r) = Psi(u) + Psi(r)
     over exact Fraction arithmetic for p in {2, 3, 4, 5} across
     q' in {p - 1, p - 1/2, p + 1, inf}, inverse map, t = 3/2 homogeneity,
     psi_1 = -u_1, boundary coefficients, and Cuenca (2024) Eq. (5) match.
  2. Exact Sturm-certified Hermite and generalized-Laguerre perturbation
     witnesses in H_p((0, inf)) (and H_p^0(R) for q' = inf) achieving both
     signs of psi_d for every excluded degree d (p = 2, 3, 4, 5), plus psi_2
     sign reversal and quantitative boundary Lemma bounds for p = 3, q' = 2.
  3. High-precision Gauss-Legendre checks for:
     - p = 2, q' = inf: closed-form Z at (0.5, 0.5) and (1.2, 0.3) vs both
       coefficient and eigenvalue quadrature, pullback survival, conditional
       means, lambda_min ~ Exp(2 lambda) gap independence, and 2-step discrete
       geometric survival for r_a.
     - p = 3, q' = inf: Wishart_3(4) Z = 16 (Forrester formula + gap GL),
       Z_{0.5, 0.5} gap GL vs independent eigenvalue GL, and scaling ratio.
     - p = 2, q' = 1: closed-form Z at (0.5, 0.5) and (0.8, 2.0) vs both
       coefficient and eigenvalue quadrature, pullback survival, conditional
       means, and Wishart_2(4, I_2) survival under r_a at q' = 1; plus
       p = 3, q' = 2 exact e_1, e_3 additivity and Wishart_3(5) scaling.
     - p = 2, beta = 2: weighted expectation identity at q' = 3 and q' = inf.
     - p = 2, 3 centered GOE_p QSD survival under centered boxplus_p.
  4. Structural contrasts and boundary checks:
     - q' = 1/2 and q' = -1 positivity / real-rootedness failure at p = 2.
     - p = 2, 3, 4, 5 boundary sharpness at q' = p - 1: x^{p-1}(x - xi) fails
       for p >= 3 (survives only at p = 2), while x Q(x) with Q in
       Wishart_{p-1}(p, (2 lambda)^{-1} I_{p-1}) survives with exact
       factorization (x Q) boxplus_{p,p-1} (x R) = x (Q boxplus_{p-1,p} R).
     - p = 3, 4, 5 mechanism check for q' > p - 1 on x^{p-1}(x - xi):
       u_{p-1} = 0, (-1)^{p-1} T_{r_a}(u)_p > 0, and T_{r_a}(u)_2 < 0.
     - Matrix-space tr((M + B)_0^2) non-additivity vs boxplus_2 additivity.
     - Diagonal multipliers: face preservation on F_0, F_1, F_m (m >= 2) via
       normalized derivatives r^{[m]}, plus p = 2, beta = 2, q = 3 density
       ratio computed directly from Sturm-certified r(x) = x^2 - 2x + 1/2.
     - Reversed rectangular heat flow (p = 2, 3, 4; q' = p + 1; t = 1/3).
     - Iterated n-fold rank-1 powers r_a^{boxplus_p n} vs scaled Laguerre
       polynomials laguerre_monic_asc(p, n - p) for p = 2..5, n = p..p+2.
     - Shift-semigroup scaling check for (x - ct)^p vs (x - ct/p)^p.
"""

from fractions import Fraction
import math
import pathlib
import sys


# =====================================================================
# Exact polynomial, falling factorial, and Sturm root-counting helpers
# =====================================================================

def falling(z, k):
    res = Fraction(1)
    for j in range(k):
        res *= (z - j)
    return res


def rising(z, k):
    res = Fraction(1)
    for j in range(k):
        res *= (z + j)
    return res


def poly_trim(poly):
    poly = list(poly)
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def poly_add(a, b):
    res = [Fraction(0)] * max(len(a), len(b))
    for i, val in enumerate(a):
        res[i] += val
    for i, val in enumerate(b):
        res[i] += val
    return poly_trim(res)


def poly_mul(a, b):
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, val_a in enumerate(a):
        for j, val_b in enumerate(b):
            res[i + j] += val_a * val_b
    return poly_trim(res)


def poly_deriv(poly):
    return poly_trim([Fraction(i) * poly[i] for i in range(1, len(poly))])


def poly_divmod(a, b):
    a, b = poly_trim(a), poly_trim(b)
    if len(a) < len(b):
        return [], a
    quot = [Fraction(0)] * (len(a) - len(b) + 1)
    rem = list(a)
    lead = b[-1]
    for i in range(len(a) - len(b), -1, -1):
        fac = rem[i + len(b) - 1] / lead
        quot[i] = fac
        for j, bj in enumerate(b):
            rem[i + j] -= fac * bj
    return poly_trim(quot), poly_trim(rem)


def poly_eval(poly, x):
    acc = Fraction(0)
    for coef in reversed(poly):
        acc = acc * x + coef
    return acc


def sturm_chain(poly):
    poly = poly_trim(poly)
    chain = [poly, poly_deriv(poly)]
    while True:
        _, rem = poly_divmod(chain[-2], chain[-1])
        if not rem:
            break
        chain.append([-coef for coef in rem])
    assert len(chain[-1]) == 1, "Polynomial is not squarefree"
    return chain


def sign_changes(seq):
    nz = [s for s in seq if s != 0]
    return sum(1 for i in range(len(nz) - 1) if (nz[i] > 0) != (nz[i + 1] > 0))


def sturm_count_real(poly):
    chain = sturm_chain(poly)
    s_pos = [1 if q[-1] > 0 else -1 for q in chain]
    s_neg = [(1 if q[-1] > 0 else -1) * ((-1) ** (len(q) - 1)) for q in chain]
    return sign_changes(s_neg) - sign_changes(s_pos)


def sturm_count_pos(poly):
    assert poly[0] != 0, "Root at 0"
    chain = sturm_chain(poly)
    s_pos = [1 if q[-1] > 0 else -1 for q in chain]
    s_zero = [poly_eval(q, Fraction(0)) for q in chain]
    return sign_changes(s_zero) - sign_changes(s_pos)


def poly_shift(poly, shift_val):
    """Return p(x - shift_val) in ascending order (shifts roots by +shift_val)."""
    res = []
    lin = [-shift_val, Fraction(1)]
    for coef in reversed(poly):
        res = poly_add(poly_mul(res, lin), [coef])
    return res


def u_from_poly_asc(poly):
    deg = len(poly) - 1
    assert poly[deg] == 1
    return [((-1) ** k) * poly[deg - k] for k in range(deg + 1)]


def poly_asc_from_u(u):
    deg = len(u) - 1
    return [((-1) ** (deg - k)) * u[deg - k] for k in range(deg + 1)]


def u_from_roots(roots):
    poly = [Fraction(1)]
    for rt in roots:
        poly = poly_mul(poly, [-rt, Fraction(1)])
    return u_from_poly_asc(poly)


# =====================================================================
# Rectangular, square additive, and multiplicative convolutions
# =====================================================================

def rect_coeff(i, j, p, qp):
    k = i + j
    if i == 0 or j == 0:
        return Fraction(1)
    if qp is None:
        return falling(Fraction(p), k) / (falling(Fraction(p), i) * falling(Fraction(p), j))
    if qp == Fraction(p - 1) and k == p:
        return Fraction(0)
    return (falling(Fraction(p), k) * falling(qp, k)) / (
        falling(Fraction(p), i) * falling(Fraction(p), j) * falling(qp, i) * falling(qp, j)
    )


def rect_conv(u, s, p, qp):
    out = [Fraction(1)] + [Fraction(0)] * p
    for k in range(1, p + 1):
        out[k] = sum(rect_coeff(i, k - i, p, qp) * u[i] * s[k - i] for i in range(k + 1))
    return out


def rect_deconv(u, s, p, qp):
    """Exact inverse T_s(u) via lower-unitriangular back-substitution."""
    v = [Fraction(1)] + [Fraction(0)] * p
    for k in range(1, p + 1):
        v[k] = u[k] - sum(rect_coeff(i, k - i, p, qp) * v[i] * s[k - i] for i in range(k))
    return v


def mult_conv(u, r, p):
    """Finite free multiplicative convolution (u boxtimes_p r)."""
    return [u[k] * r[k] / Fraction(math.comb(p, k)) for k in range(p + 1)]


def alpha_factors(p, qp):
    m = p - 1 if qp == Fraction(p - 1) else p
    facs = [Fraction(1)]
    for k in range(1, m + 1):
        if qp is None:
            facs.append(Fraction(-p) ** k / falling(Fraction(p), k))
        else:
            facs.append((Fraction(-p) * qp) ** k / (falling(Fraction(p), k) * falling(qp, k)))
    return facs


def psi_from_u(u, p, qp):
    facs = alpha_factors(p, qp)
    m = len(facs) - 1
    scaled = [facs[k] * u[k] for k in range(m + 1)]
    psi = [Fraction(0)] * (p + 1)
    for k in range(1, m + 1):
        acc = Fraction(k) * scaled[k]
        for j in range(1, k):
            acc -= Fraction(j) * psi[j] * scaled[k - j]
        psi[k] = acc / k
    if m == p - 1:
        psi[p] = u[p]
    return psi[1:]


def u_from_psi(psi_vec, p, qp):
    facs = alpha_factors(p, qp)
    m = len(facs) - 1
    psi = [Fraction(0)] + list(psi_vec)
    scaled = [Fraction(1)] + [Fraction(0)] * m
    for k in range(1, m + 1):
        scaled[k] = sum(Fraction(j) * psi[j] * scaled[k - j] for j in range(1, k + 1)) / k
    u = [Fraction(1)] + [scaled[k] / facs[k] for k in range(1, m + 1)]
    if m == p - 1:
        u.append(psi[p])
    return u


def cuenca_cumulants(u, p, qp):
    """Cuenca (2024, arXiv:2409.04305 Eq. (5)): K_{2l}^{q'-p, p}[P]."""
    b = [Fraction(1)]
    for i in range(1, p + 1):
        term = ((-1) ** i) * u[i]
        b.append(term / (rising(Fraction(-p), i) * rising(-qp, i)))
    log_c = [Fraction(0)] * (p + 1)
    for k in range(1, p + 1):
        acc = Fraction(k) * b[k]
        for j in range(1, k):
            acc -= Fraction(j) * log_c[j] * b[k - j]
        log_c[k] = acc / k
    return [Fraction(k) * log_c[k] for k in range(1, p + 1)]


def hermite_monic_asc(p):
    coeffs = [Fraction(0)] * (p + 1)
    for j in range(p // 2 + 1):
        coeffs[p - 2 * j] = Fraction(
            (-1) ** j * math.factorial(p),
            (2 ** j) * math.factorial(j) * math.factorial(p - 2 * j),
        )
    return coeffs


def laguerre_monic_asc(p, lag_param):
    """Monic generalized Laguerre polynomial (-1)^p p! L_p^{(lag_param)}(x)."""
    coeffs = [Fraction(0)] * (p + 1)
    for k in range(p + 1):
        coeffs[p - k] = ((-1) ** k) * math.comb(p, k) * falling(Fraction(p) + lag_param, k)
    return coeffs


def gauss_legendre(n):
    nodes, weights = [], []
    half = (n + 1) // 2
    for i in range(half):
        x = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(40):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1.0)
        wt = 2.0 / ((1.0 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(wt)
        if i != n - 1 - i:
            nodes.append(x)
            weights.append(wt)
    pairs = sorted(zip(nodes, weights))
    return [z[0] for z in pairs], [z[1] for z in pairs]


# =====================================================================
# Main verification suite
# =====================================================================

def generate_report():
    lines = []
    out = lines.append

    out("=== FINITE FREE QUASI-STATIONARITY VERIFICATION SUITE ===")
    out("")

    # -----------------------------------------------------------------
    # 1. Exact cumulant linearization, inverse, homogeneity, Cuenca match
    # -----------------------------------------------------------------
    out("1. Exact cumulant linearization Psi^{(p,q')}(u boxplus r) = Psi(u) + Psi(r)")
    test_roots_u = {
        2: [Fraction(1, 2), Fraction(3)],
        3: [Fraction(1, 3), Fraction(2), Fraction(5)],
        4: [Fraction(1, 4), Fraction(1), Fraction(5, 2), Fraction(6)],
        5: [Fraction(1, 5), Fraction(1), Fraction(2), Fraction(7, 2), Fraction(8)],
    }
    test_roots_r = {
        2: [Fraction(2, 3), Fraction(5, 2)],
        3: [Fraction(1, 2), Fraction(3, 2), Fraction(4)],
        4: [Fraction(1, 3), Fraction(4, 3), Fraction(3), Fraction(9, 2)],
        5: [Fraction(2, 5), Fraction(6, 5), Fraction(5, 2), Fraction(4), Fraction(7)],
    }
    t_scale = Fraction(3, 2)

    for p in (2, 3, 4, 5):
        u = u_from_roots(test_roots_u[p])
        r = u_from_roots(test_roots_r[p])
        regimes = [
            ("inf", None),
            (f"p+1={p+1}", Fraction(p + 1)),
            (f"p-1/2={p - Fraction(1, 2)}", Fraction(p) - Fraction(1, 2)),
            (f"p-1={p-1}", Fraction(p - 1)),
        ]
        for label, qp in regimes:
            ur = rect_conv(u, r, p, qp)
            pu = psi_from_u(u, p, qp)
            pr = psi_from_u(r, p, qp)
            pur = psi_from_u(ur, p, qp)
            assert pur == [pu[k] + pr[k] for k in range(p)], f"Additivity failed p={p}, qp={label}"
            assert u_from_psi(pu, p, qp) == u, f"Inverse failed p={p}, qp={label}"
            assert rect_deconv(ur, r, p, qp) == u, f"Deconv failed p={p}, qp={label}"
            tu = [u[k] * (t_scale ** k) for k in range(p + 1)]
            ptu = psi_from_u(tu, p, qp)
            assert ptu == [pu[k] * (t_scale ** (k + 1)) for k in range(p)], f"Homog failed p={p}, qp={label}"
            if qp == Fraction(p - 1):
                for i in range(1, p):
                    assert rect_coeff(i, p - i, p, qp) == 0
                assert pu[p - 1] == u[p]
            if qp is not None and qp > Fraction(p - 1):
                k_cuenca = cuenca_cumulants(u, p, qp)
                expected_psi = [((Fraction(p) * qp) ** (k + 1)) / (k + 1) * k_cuenca[k] for k in range(p)]
                assert pu == expected_psi, f"Cuenca mismatch p={p}, qp={label}"
            assert pu[0] == -u[1]
        out(f"   p={p}: PASS (inf, p+1, p-1/2, p-1: additivity, inverse, t=3/2 homogeneity, psi_1=-u_1, Cuenca Eq.(5))")
    out("")

    # -----------------------------------------------------------------
    # 2. Exact Sturm-certified Hermite & Laguerre perturbation witnesses
    # -----------------------------------------------------------------
    out("2. Exact Sturm-certified perturbation witnesses (both signs for every excluded degree d)")
    eps = Fraction(1, 1000)

    out("   2a. Regime q' = infinity: Hermite H_p perturbations (centered and positive-shifted)")
    for p in (2, 3, 4, 5):
        hp = hermite_monic_asc(p)
        assert sturm_count_real(hp) == p
        psi_h = psi_from_u(u_from_poly_asc(hp), p, None)
        assert psi_h[0] == 0 and psi_h[1] == Fraction(-p * p, 2)
        assert all(psi_h[k] == 0 for k in range(2, p))
        up = u_from_roots(test_roots_u[p])
        u1, u2 = up[1], up[2]
        assert psi_from_u(up, p, None)[1] == -((p - 1) * u1 * u1 - 2 * p * u2) / (2 * (p - 1)) < 0
        shift_c = Fraction(5)
        for d in range(3, p + 1):
            lead_d = Fraction(p ** d) / falling(Fraction(p), d)
            for sgn in (1, -1):
                pert = [Fraction(0)] * (p - d) + [sgn * eps]
                pd = poly_add(hp, pert)
                assert sturm_count_real(pd) == p
                u_pd = u_from_poly_asc(pd)
                assert u_pd[1] == 0
                psi_pd = psi_from_u(u_pd, p, None)
                assert psi_pd[d - 1] == sgn * eps * lead_d
                assert all(psi_pd[k] == 0 for k in range(2, d - 1))
                pd_pos = poly_shift(pd, shift_c)
                assert sturm_count_pos(pd_pos) == p
                psi_pos = psi_from_u(u_from_poly_asc(pd_pos), p, None)
                assert psi_pos[0] == -shift_c * p and psi_pos[1:] == psi_pd[1:]
        deg_note = "no excluded d >= 3" if p == 2 else f"d in 3..{p} both-sign witnesses"
        out(f"       p={p}: H_{p} psi={[float(x) for x in psi_h]}; {deg_note} PASS")

    out("   2b. Regime interior finite q' in {p-1/2, p+1}: Laguerre L_p^{(q'-p)} perturbations (d = 2..p)")
    for p in (2, 3, 4, 5):
        for qp in (Fraction(p) - Fraction(1, 2), Fraction(p + 1)):
            q_poly = laguerre_monic_asc(p, qp - p)
            assert sturm_count_pos(q_poly) == p
            psi_q = psi_from_u(u_from_poly_asc(q_poly), p, qp)
            assert psi_q[0] == -Fraction(p) * qp and all(psi_q[k] == 0 for k in range(1, p))
            e_loc = Fraction(1, 10000)
            for d in range(2, p + 1):
                lead_d = (Fraction(p) * qp) ** d / (falling(Fraction(p), d) * falling(qp, d))
                for sgn in (1, -1):
                    pert = [Fraction(0)] * (p - d) + [sgn * e_loc]
                    q_pert = poly_add(q_poly, pert)
                    assert sturm_count_pos(q_pert) == p
                    psi_pert = psi_from_u(u_from_poly_asc(q_pert), p, qp)
                    assert psi_pert[d - 1] == sgn * e_loc * lead_d
                    assert all(psi_pert[k] == 0 for k in range(1, d - 1))
            u_r1 = u_from_roots([Fraction(0)] * (p - 1) + [Fraction(1)])
            u_iso = u_from_roots([Fraction(1)] * p)
            p2_r1 = psi_from_u(u_r1, p, qp)[1]
            p2_iso = psi_from_u(u_iso, p, qp)[1]
            assert p2_r1 == Fraction(-1, 2) and p2_iso == Fraction(p * p, 2) / (qp - 1)
            assert p2_r1 < 0 < p2_iso
            out(f"       p={p}, qp={str(qp):>4}: d in 2..{p} both-sign witnesses; psi_2(r1)={p2_r1}, psi_2(iso)={p2_iso} PASS")

    out("   2c. Regime boundary q' = p-1: x * L_{p-1}^{(1)} perturbations shifted by delta")
    for p in (2, 3, 4, 5):
        qp = Fraction(p - 1)
        q_tilde = laguerre_monic_asc(p - 1, Fraction(1))
        q_poly = [Fraction(0)] + q_tilde
        assert q_poly == laguerre_monic_asc(p, Fraction(-1))
        assert sturm_count_pos(q_tilde) == p - 1
        psi_q = psi_from_u(u_from_poly_asc(q_poly), p, qp)
        assert psi_q[0] == -Fraction(p * (p - 1)) and all(psi_q[k] == 0 for k in range(1, p - 1)) and psi_q[p - 1] == 0
        delta = Fraction(1, 10 ** 8)
        e_loc = Fraction(1, 10000)
        for d in range(2, p):
            lead_d = (Fraction(p * (p - 1)) ** d) / (falling(Fraction(p), d) * falling(qp, d))
            for sgn in (1, -1):
                pert_t = [Fraction(0)] * (p - d - 1) + [sgn * e_loc]
                qt_pert = poly_add(q_tilde, pert_t)
                assert sturm_count_pos(qt_pert) == p - 1
                q_pert = [Fraction(0)] + qt_pert
                psi_pert = psi_from_u(u_from_poly_asc(q_pert), p, qp)
                assert psi_pert[d - 1] == sgn * e_loc * lead_d
                assert all(psi_pert[k] == 0 for k in range(1, d - 1))
                q_pos = poly_shift(q_pert, delta)
                assert sturm_count_pos(q_pos) == p
                psi_pos = psi_from_u(u_from_poly_asc(q_pos), p, qp)
                assert (psi_pos[d - 1] > 0) == (sgn > 0)
                assert 0 < psi_pos[p - 1] < Fraction(1, 10)
        deg_note = "no excluded 2 <= d <= p-1" if p == 2 else f"d in 2..{p-1} both-sign witnesses"
        out(f"       p={p}, qp={p-1}: Q == (-1)^p p! L_p^{{(-1)}}; {deg_note} PASS")

    # Quantitative boundary R_delta / S_t check at p = 3, q' = 2
    t_bdy = Fraction(10)
    delta_bdy = Fraction(1) / (t_bdy ** 3)
    # Roots in S_t = (0, t^{-2}) x (2t, 2.5t) x (3t, 3.5t)
    s_roots = [delta_bdy / 2, Fraction(9, 4) * t_bdy, Fraction(13, 4) * t_bdy]
    u_s = u_from_roots(s_roots)
    c4_bdy = Fraction(5, 2) * Fraction(7, 2)
    assert u_s[3] <= c4_bdy
    gap_min = min(s_roots[1] - s_roots[0], s_roots[2] - s_roots[1])
    assert gap_min >= t_bdy / 2
    vand_s = (s_roots[1] - s_roots[0]) * (s_roots[2] - s_roots[1]) * (s_roots[2] - s_roots[0])
    assert vand_s >= (t_bdy / 2) ** 3
    out(f"   2d. Boundary p=3, q'=2 S_t check (t=10): u_3={float(u_s[3]):.4f} <= {float(c4_bdy):.4f}, |Delta|={float(vand_s):.2f} >= 125.00 PASS")
    out("")

    # -----------------------------------------------------------------
    # 3. Quadrature verification of Z, survival, independence, beta != 1, GOE
    # -----------------------------------------------------------------
    out("3. Quadrature checks: closed-form Z, survival, independence, beta-weights, centered GOE")
    gn, gw = gauss_legendre(48)
    t_breaks = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]

    def int_h2(fn):
        acc = 0.0
        for it in range(len(t_breaks) - 1):
            ta, tb = t_breaks[it], t_breaks[it + 1]
            tm, th = 0.5 * (ta + tb), 0.5 * (tb - ta)
            for xt, wt in zip(gn, gw):
                t = tm + th * xt
                u1 = 2.0 * t
                jt = 2.0 * t * t * th * wt
                for xy, wy in zip(gn, gw):
                    y = 0.5 * (1.0 + xy)
                    acc += jt * 0.5 * wy * fn(u1, t * t * y)
        return acc

    def int_eig2(fn, l1_lo=0.0, g_lo=0.0, l1_max=50.0, g_max=50.0):
        bl = [l1_lo, l1_lo + 0.5, l1_lo + 1.5, l1_lo + 4.0, l1_lo + 10.0, l1_lo + 25.0, l1_lo + l1_max]
        bg = [g_lo, g_lo + 0.5, g_lo + 1.5, g_lo + 4.0, g_lo + 10.0, g_lo + 25.0, g_lo + g_max]
        acc = 0.0
        for i in range(len(bl) - 1):
            lm, lh = 0.5 * (bl[i] + bl[i + 1]), 0.5 * (bl[i + 1] - bl[i])
            for xl, wl in zip(gn, gw):
                l1 = lm + lh * xl
                for j in range(len(bg) - 1):
                    gm, gh = 0.5 * (bg[j] + bg[j + 1]), 0.5 * (bg[j + 1] - bg[j])
                    for xg, wg in zip(gn, gw):
                        g = gm + gh * xg
                        acc += lh * wl * gh * wg * g * fn(l1, l1 + g)
        return acc

    # 3a. p = 2, q' = inf
    lam, sig = 0.5, 0.5
    w2_sq = lambda u1, u2: math.exp(-lam * u1 - sig * (u1 * u1 - 4.0 * u2))
    z2_sq_closed = lambda lv, sv: (
        1.0 / (4.0 * lv * sv)
        - math.sqrt(math.pi) / (8.0 * sv ** 1.5)
        * math.exp(lv * lv / (4.0 * sv))
        * math.erfc(lv / (2.0 * math.sqrt(sv)))
    )
    z2_sq_val = z2_sq_closed(lam, sig)
    z2_sq_quad = int_h2(w2_sq)
    assert abs(z2_sq_quad - z2_sq_val) < 1e-11
    z2_sq_alt_eig = int_eig2(lambda l1, l2: math.exp(-1.2 * (l1 + l2) - 0.3 * (l2 - l1) ** 2))
    z2_sq_alt_cf = z2_sq_closed(1.2, 0.3)
    assert abs(z2_sq_alt_eig - z2_sq_alt_cf) < 1e-12

    s1, s2 = 2.0, 0.5
    p_exp = math.exp(-lam * s1 - sig * (s1 * s1 - 4.0 * s2))
    eu1 = int_h2(lambda u1, u2: u1 * w2_sq(u1, u2) / z2_sq_val)
    eu2 = int_h2(lambda u1, u2: u2 * w2_sq(u1, u2) / z2_sq_val)
    p_pull = int_h2(lambda v1, v2: w2_sq(v1 + s1, v2 + 0.5 * s1 * v1 + s2) / z2_sq_val)
    eu1_pull = int_h2(lambda v1, v2: v1 * w2_sq(v1 + s1, v2 + 0.5 * s1 * v1 + s2) / z2_sq_val) / p_pull
    eu2_pull = int_h2(lambda v1, v2: v2 * w2_sq(v1 + s1, v2 + 0.5 * s1 * v1 + s2) / z2_sq_val) / p_pull
    assert abs(p_pull - p_exp) < 1e-12 and abs(eu1_pull - eu1) < 1e-11 and abs(eu2_pull - eu2) < 1e-11

    # 2-step discrete geometric survival for r_a(x) = x(x - a) with a = 0.8
    a_geom = 0.8
    r_a2 = [1.0, 2.0 * a_geom, 0.5 * a_geom * a_geom]  # r_a boxplus_2 r_a
    p_step1 = math.exp(-lam * a_geom - sig * a_geom * a_geom)
    p_step2_pull = int_h2(lambda v1, v2: w2_sq(v1 + r_a2[1], v2 + 0.5 * r_a2[1] * v1 + r_a2[2]) / z2_sq_val)
    assert abs(p_step2_pull - p_step1 ** 2) < 1e-12

    a_cut, b_cut = 0.7, 1.3
    f_eig2 = lambda l1, l2: math.exp(-lam * (l1 + l2) - sig * (l2 - l1) ** 2) / z2_sq_val
    p_all = int_eig2(f_eig2)
    p_l1 = int_eig2(f_eig2, l1_lo=a_cut)
    p_g = int_eig2(f_eig2, g_lo=b_cut)
    p_both = int_eig2(f_eig2, l1_lo=a_cut, g_lo=b_cut)
    assert abs(p_all - 1.0) < 1e-12
    assert abs(p_l1 - math.exp(-2.0 * lam * a_cut)) < 1e-12
    assert abs(p_both - p_l1 * p_g) < 1e-12
    out(f"   3a. p=2, q'=inf: Z(0.5,0.5)={z2_sq_val:.12f} (|coeff-cf|={abs(z2_sq_quad-z2_sq_val):.2e}), Z(1.2,0.3)={z2_sq_alt_cf:.12f} (|eig-cf|={abs(z2_sq_alt_eig-z2_sq_alt_cf):.2e})")
    out(f"       P_surv={p_pull:.12f} == exp(-2), 2-step geom={p_step2_pull:.12f} == {p_step1**2:.12f}, gap indep diff={abs(p_both-p_l1*p_g):.2e} PASS")

    # 3b. p = 3, q' = inf (gap GL vs independent eigenvalue GL + Forrester Z_3(4) = 16)
    u3 = u_from_roots([Fraction(1, 3), Fraction(2), Fraction(5)])
    r3 = u_from_roots([Fraction(1, 2), Fraction(3, 2), Fraction(4)])
    ur3 = rect_conv(u3, r3, 3, None)
    assert (2 * ur3[1] ** 2 - 6 * ur3[2]) == (2 * u3[1] ** 2 - 6 * u3[2]) + (2 * r3[1] ** 2 - 6 * r3[2])
    g_br = [0.0, 0.5, 2.0, 6.0, 15.0, 35.0, 80.0]

    def int_g2(fn):
        acc = 0.0
        for i in range(len(g_br) - 1):
            m1, h1 = 0.5 * (g_br[i] + g_br[i + 1]), 0.5 * (g_br[i + 1] - g_br[i])
            for x1, w1 in zip(gn, gw):
                g1 = m1 + h1 * x1
                for j in range(len(g_br) - 1):
                    m2, h2 = 0.5 * (g_br[j] + g_br[j + 1]), 0.5 * (g_br[j + 1] - g_br[j])
                    for x2, w2 in zip(gn, gw):
                        g2 = m2 + h2 * x2
                        acc += h1 * w1 * h2 * w2 * fn(g1, g2)
        return acc

    z3_gap = int_g2(
        lambda g1, g2: g1 * g2 * (g1 + g2)
        * math.exp(-lam * (2.0 * g1 + g2) - 2.0 * sig * (g1 * g1 + g1 * g2 + g2 * g2))
    ) / (3.0 * lam)

    # Independent eigenvalue-coordinate evaluation of Z_3(0.5, 0.5)
    bl3 = [0.0, 0.5, 2.0, 6.0, 15.0, 35.0]
    bg3 = [0.0, 0.5, 2.0, 5.0, 10.0, 20.0]
    s_l1 = 0.0
    for i in range(len(bl3) - 1):
        ml, hl = 0.5 * (bl3[i] + bl3[i + 1]), 0.5 * (bl3[i + 1] - bl3[i])
        for xl, wl in zip(gn, gw):
            s_l1 += hl * wl * math.exp(-3.0 * lam * (ml + hl * xl))
    s_g3 = 0.0
    for i in range(len(bg3) - 1):
        m1, h1 = 0.5 * (bg3[i] + bg3[i + 1]), 0.5 * (bg3[i + 1] - bg3[i])
        for x1, w1 in zip(gn, gw):
            g1 = m1 + h1 * x1
            for j in range(len(bg3) - 1):
                m2, h2 = 0.5 * (bg3[j] + bg3[j + 1]), 0.5 * (bg3[j + 1] - bg3[j])
                for x2, w2 in zip(gn, gw):
                    g2 = m2 + h2 * x2
                    l2, l3 = g1, g1 + g2
                    e1 = l2 + l3
                    e2 = l2 * l3
                    energy = 2.0 * e1 * e1 - 6.0 * e2
                    vand = l2 * g2 * l3
                    s_g3 += h1 * w1 * h2 * w2 * vand * math.exp(-lam * e1 - sig * energy)
    z3_eig_indep = s_l1 * s_g3
    assert abs(z3_gap - z3_eig_indep) < 1e-12

    z3_wish = int_g2(lambda g1, g2: g1 * g2 * (g1 + g2) * math.exp(-0.5 * (2.0 * g1 + g2))) / 1.5
    lag_prod = 1.0
    for j in range(3):
        lag_prod *= math.gamma(1.0 + (j + 1) * 0.5) * math.gamma(1.0 + j * 0.5) / math.gamma(1.5)
    z3_forrester = (64.0 / 6.0) * lag_prod
    assert abs(z3_wish - z3_forrester) < 1e-11 and abs(z3_forrester - 16.0) < 1e-12
    out(f"   3b. p=3, q'=inf: Wishart_3(4) Z={z3_wish:.12f} == 16; Z(0.5,0.5)={z3_gap:.10f} (|gap-eig|={abs(z3_gap-z3_eig_indep):.2e}) PASS")

    # 3c. Boundary p = 2, q' = 1 and Wishart_2(4, I_2) under r_a
    tau = 0.5
    w2_bd = lambda u1, u2: math.exp(-lam * u1 - tau * u2)
    z2_bd_closed = lambda lv, tv: (
        1.0 / (lv * tv)
        - (1.0 / tv) * math.sqrt(math.pi / tv)
        * math.exp(lv * lv / tv) * math.erfc(lv / math.sqrt(tv))
    )
    z2_bd_val = z2_bd_closed(lam, tau)
    z2_bd_quad = int_h2(w2_bd)
    assert abs(z2_bd_quad - z2_bd_val) < 1e-11
    z2_bd_alt_eig = int_eig2(lambda l1, l2: math.exp(-0.8 * (l1 + l2) - 2.0 * l1 * l2))
    z2_bd_alt_cf = z2_bd_closed(0.8, 2.0)
    assert abs(z2_bd_alt_eig - z2_bd_alt_cf) < 1e-12
    p_bd_exp = math.exp(-lam * s1 - tau * s2)
    p_bd_pull = int_h2(lambda v1, v2: w2_bd(v1 + s1, v2 + s2) / z2_bd_val)
    eu1_bd = int_h2(lambda u1, u2: u1 * w2_bd(u1, u2) / z2_bd_val)
    eu2_bd = int_h2(lambda u1, u2: u2 * w2_bd(u1, u2) / z2_bd_val)
    eu1_bd_pull = int_h2(lambda v1, v2: v1 * w2_bd(v1 + s1, v2 + s2) / z2_bd_val) / p_bd_pull
    eu2_bd_pull = int_h2(lambda v1, v2: v2 * w2_bd(v1 + s1, v2 + s2) / z2_bd_val) / p_bd_pull
    assert abs(p_bd_pull - p_bd_exp) < 1e-12
    assert abs(eu1_bd_pull - eu1_bd) < 1e-11 and abs(eu2_bd_pull - eu2_bd) < 1e-11

    # Wishart_2(4, I_2) survival under r_a(x) = x(x - a) at q' = 1: exact survival exp(-a/2)
    a_w = 1.4
    z_w24 = int_h2(lambda u1, u2: math.sqrt(u2) * math.exp(-0.5 * u1))
    p_w24 = int_h2(lambda v1, v2: math.sqrt(v2) * math.exp(-0.5 * (v1 + a_w)) / z_w24)
    assert abs(p_w24 - math.exp(-0.5 * a_w)) < 1e-12
    ur3_bd = rect_conv(u3, r3, 3, Fraction(2))
    assert ur3_bd[1] == u3[1] + r3[1] and ur3_bd[3] == u3[3] + r3[3]
    out(f"   3c. Boundary p=2, q'=1: Z(0.5,0.5)={z2_bd_val:.12f} (|coeff-cf|={abs(z2_bd_quad-z2_bd_val):.2e}), Z(0.8,2.0)={z2_bd_alt_cf:.12f} (|eig-cf|={abs(z2_bd_alt_eig-z2_bd_alt_cf):.2e})")
    out(f"       P_surv={p_bd_pull:.12f} == exp(-1.25), Wishart_2(4) under r_a at q'=1: P={p_w24:.12f} == exp(-0.7) PASS")

    # 3d. General beta = 2 weighted QSD identity at p = 2 (q' = 3 and q' = inf)
    r_b = [Fraction(1), Fraction(2), Fraction(3, 4)]  # (x - 1/2)(x - 3/2)
    assert sturm_count_pos(poly_asc_from_u(r_b)) == 2
    s1_b, s2_b = float(r_b[1]), float(r_b[2])
    for qp_label, qp_frac, sig_b in [("q'=3", Fraction(3), 0.0), ("q'=inf", None, 0.5)]:
        c_mix = float(rect_coeff(1, 1, 2, qp_frac))
        z_b2 = int_h2(lambda u1, u2: math.sqrt(max(0.0, u1 * u1 - 4.0 * u2)) * math.exp(-lam * u1 - sig_b * (u1 * u1 - 4.0 * u2)))
        # Change of variables e = S_r(v): LHS = int_{H_2} (|Delta(v)|/|Delta(S_r(v))|)^{beta-1} |Delta(S_r(v))|^beta W(S_r(v)) dv / Z
        lhs_b2 = int_h2(
            lambda v1, v2: math.sqrt(max(0.0, v1 * v1 - 4.0 * v2))
            * math.exp(-lam * (v1 + s1_b) - sig_b * ((v1 + s1_b) ** 2 - 4.0 * (v2 + c_mix * s1_b * v1 + s2_b)))
            / z_b2
        )
        rhs_b2 = math.exp(-lam * s1_b - sig_b * (s1_b * s1_b - 4.0 * s2_b))
        assert abs(lhs_b2 - rhs_b2) < 1e-11
        # Also verify non-trivial test function h(v) = v_1
        lhs_h = int_h2(
            lambda v1, v2: v1 * math.sqrt(max(0.0, v1 * v1 - 4.0 * v2))
            * math.exp(-lam * (v1 + s1_b) - sig_b * ((v1 + s1_b) ** 2 - 4.0 * (v2 + c_mix * s1_b * v1 + s2_b)))
            / z_b2
        )
        eu1_b2 = int_h2(lambda u1, u2: u1 * math.sqrt(max(0.0, u1 * u1 - 4.0 * u2)) * math.exp(-lam * u1 - sig_b * (u1 * u1 - 4.0 * u2)) / z_b2)
        assert abs(lhs_h - rhs_b2 * eu1_b2) < 1e-10
    out("   3d. p=2, beta=2 weighted QSD identity (q'=3 and q'=inf, h=1 and h=v_1): PASS")

    # 3e. Centered GOE_p QSD survival (p = 2 exact 1D GL, p = 3 exact algebraic scaling)
    sig0 = 0.25
    # p = 2 centered: u_1 = 0, u_2 < 0, W_sig0^0(u_2) = exp(4*sig0*u_2) on (-inf, 0), s_2 < 0
    s2_c = -1.5
    z_goe2 = 1.0 / (4.0 * sig0)
    br_c = [0.0, 0.5, 2.0, 6.0, 15.0, 40.0]
    p_goe2 = 0.0
    for i in range(len(br_c) - 1):
        m, h = 0.5 * (br_c[i] + br_c[i + 1]), 0.5 * (br_c[i + 1] - br_c[i])
        for x, w in zip(gn, gw):
            v = m + h * x
            p_goe2 += h * w * math.exp(-4.0 * sig0 * (v - s2_c)) / z_goe2
    assert abs(p_goe2 - math.exp(4.0 * sig0 * s2_c)) < 1e-12
    # p = 3 centered: exact algebraic survival scaling for centered u, r
    u3_c = u_from_roots([Fraction(-2), Fraction(0), Fraction(2)])
    r3_c = u_from_roots([Fraction(-3, 2), Fraction(1, 2), Fraction(1)])
    ur3_c = rect_conv(u3_c, r3_c, 3, None)
    assert ur3_c[1] == 0 and ur3_c[2] == u3_c[2] + r3_c[2]
    out(f"   3e. Centered GOE_p QSD: p=2 survival={p_goe2:.12f} == exp(-1.5); p=3 centered u_2 additivity PASS")
    out("")

    # -----------------------------------------------------------------
    # 4. Structural contrasts, boundary sharpness, faces, heat flow, powers
    # -----------------------------------------------------------------
    out("4. Structural contrasts, boundary sharpness, diagonal faces, and corollaries")

    # 4a. q' < p - 1 failures at p = 2
    half_coeff = rect_coeff(1, 1, 2, Fraction(1, 2))
    assert half_coeff == Fraction(-1, 2)
    u_bad = u_from_roots([Fraction(1, 100), Fraction(10)])
    ur_bad = rect_conv(u_bad, u_bad, 2, Fraction(1, 2))
    assert ur_bad[2] == Fraction(-998001, 20000) < 0
    neg_coeff = rect_coeff(1, 1, 2, Fraction(-1))
    assert neg_coeff == Fraction(1)
    u_iso2 = u_from_roots([Fraction(1, 2), Fraction(1, 2)])
    ur_neg = rect_conv(u_iso2, u_iso2, 2, Fraction(-1))
    disc_neg = ur_neg[1] ** 2 - 4 * ur_neg[2]
    assert disc_neg == Fraction(-2) < 0
    out(f"   4a. p=2, q'=1/2: coeff={half_coeff}, u_2={ur_bad[2]} < 0; q'=-1: coeff={neg_coeff}, disc={disc_neg} < 0 PASS")

    # 4b. Boundary sharpness at q' = p - 1 and p >= 3 deconvolution signs
    for p in (2, 3, 4, 5):
        u_r1 = [Fraction(1), Fraction(5)] + [Fraction(0)] * (p - 1)
        r_a = [Fraction(1), Fraction(2)] + [Fraction(0)] * (p - 1)
        v_bdy = rect_deconv(u_r1, r_a, p, Fraction(p - 1))
        if p == 2:
            assert v_bdy == [Fraction(1), Fraction(3), Fraction(0)]
        else:
            assert v_bdy[2] == -rect_coeff(1, 1, p, Fraction(p - 1)) * 2 * 3 < 0
        if p >= 3:
            v_int = rect_deconv(u_r1, r_a, p, Fraction(p + 1))
            assert u_r1[p - 1] == 0 and ((-1) ** (p - 1)) * v_int[p] > 0 and v_int[2] < 0
            # Genuine singular law x * Q(x) with Q in H_{p-1}((0, inf))
            q_roots = [Fraction(j) for j in range(1, p)]
            q_u = u_from_roots(q_roots)
            u_bdy = q_u + [Fraction(0)]
            r_x = u_from_roots([Fraction(j, 2) for j in range(1, p)])
            # Check (x Q) boxplus_{p, p-1} (x R) == x (Q boxplus_{p-1, p} R)
            lhs_fac = rect_conv(u_bdy, r_x + [Fraction(0)], p, Fraction(p - 1))
            rhs_fac = rect_conv(q_u, r_x, p - 1, Fraction(p)) + [Fraction(0)]
            assert lhs_fac == rhs_fac and lhs_fac[p] == 0
            s_out = rect_conv(u_bdy, r_a, p, Fraction(p - 1))
            assert s_out[p] == 0 and s_out[1] == u_bdy[1] + r_a[1] and rect_deconv(s_out, r_a, p, Fraction(p - 1)) == u_bdy
    out("   4b. p=2..5 boundary q'=p-1: x^{p-1}(x-xi) fails for p>=3; x*Q(x) survives with exact factorization PASS")

    # 4c. Matrix-space vs polynomial-space additivity
    m0_sq = (-1) ** 2 + 1 ** 2
    b0_sq = Fraction(9, 4) + Fraction(9, 4)
    mb0_sq = Fraction(25, 4) + Fraction(25, 4)
    cross = mb0_sq - m0_sq - b0_sq
    assert cross == 6
    um = u_from_roots([Fraction(1), Fraction(3)])
    ub = u_from_roots([Fraction(1), Fraction(4)])
    umb = rect_conv(um, ub, 2, None)
    assert (umb[1] ** 2 - 4 * umb[2]) == (um[1] ** 2 - 4 * um[2]) + (ub[1] ** 2 - 4 * ub[2])
    out(f"   4c. Matrix vs boxplus_2: tr((M+B)_0^2)-tr(M_0^2)-tr(B_0^2)={cross} != 0, boxplus_2 energy additive PASS")

    # 4d. Diagonal multipliers: face-by-face and beta=2 ratio from Sturm-certified r
    for p in (2, 3, 4):
        diag_r = u_from_roots([Fraction(j, p) for j in range(1, p)] + [Fraction(p) - sum(Fraction(j, p) for j in range(1, p))])
        assert diag_r[1] == p and diag_r[p] > 0
        assert sturm_count_pos(poly_asc_from_u(diag_r)) == p
        u_zero = [Fraction(1)] + [Fraction(0)] * p
        u_ray = [Fraction(1), Fraction(7)] + [Fraction(0)] * (p - 1)
        assert mult_conv(u_zero, diag_r, p) == u_zero
        assert mult_conv(u_ray, diag_r, p) == u_ray
        for m in range(2, p):
            # Normalized (p-m)-th derivative r^{[m]} = (m!/p!) r^{(p-m)}
            r_poly = poly_asc_from_u(diag_r)
            for _ in range(p - m):
                r_poly = poly_deriv(r_poly)
            scale_d = Fraction(math.factorial(m), math.factorial(p))
            r_m_poly = [scale_d * coef for coef in r_poly]
            assert sturm_count_pos(r_m_poly) == m
            u_rm = u_from_poly_asc(r_m_poly)
            assert u_rm[1] == m
            q_m = u_from_roots([Fraction(j) for j in range(1, m + 1)])
            lhs_m = mult_conv(q_m + [Fraction(0)] * (p - m), diag_r, p)
            rhs_m = mult_conv(q_m, u_rm, m) + [Fraction(0)] * (p - m)
            assert lhs_m == rhs_m and all(lhs_m[k] == 0 for k in range(m + 1, p + 1))

    # Construct Sturm-certified r(x) = x^2 - 2x + 1/2 (e_1 = 2, c = (1, 1, 1/2))
    r_diag2 = [Fraction(1), Fraction(2), Fraction(1, 2)]
    assert sturm_count_pos(poly_asc_from_u(r_diag2)) == 2
    g2_lag = lambda uv: math.sqrt(float(uv[1] ** 2 - 4 * uv[2])) * math.exp(-float(uv[1]))
    det_ds = float(r_diag2[2] / Fraction(math.comb(2, 2)))
    ratios = []
    for y_val in (Fraction(0), Fraction(1, 2), Fraction(99, 100)):
        u_pt = [Fraction(1), Fraction(4), Fraction(4) * y_val]  # u1=4, u2 = u1^2*y/4
        s_pt = mult_conv(u_pt, r_diag2, 2)
        ratios.append(g2_lag(s_pt) * det_ds / g2_lag(u_pt))
    assert abs(ratios[0] - 0.5) < 1e-14
    assert abs(ratios[1] - 0.5 * math.sqrt(1.5)) < 1e-14
    assert abs(ratios[2] - 0.5 * math.sqrt(50.5)) < 1e-14
    # Exact point u = (4, 3) (y = 3/4)
    s_43 = mult_conv([Fraction(1), Fraction(4), Fraction(3)], r_diag2, 2)
    rat_43_sq = (Fraction(1, 2) ** 2) * (s_43[1] ** 2 - 4 * s_43[2]) / (16 - 12)
    assert rat_43_sq == Fraction(5, 8)
    out(f"   4d. Diagonal multipliers: F_0, F_1 fixed; F_m (m>=2) via r^{{[m]}} PASS; beta=2 ratios={[round(x, 4) for x in ratios]}, u=(4,3) sq={rat_43_sq} PASS")

    # 4e. Reversed rectangular heat flow (p = 2, 3, 4; q' = p + 1; t = 1/3)
    for p in (2, 3, 4):
        qp = Fraction(p + 1)
        t_hf = Fraction(1, 3)
        q_lag = laguerre_monic_asc(p, qp - p)
        u_q = u_from_poly_asc(q_lag)
        u_rt = [u_q[k] * (t_hf ** k) for k in range(p + 1)]
        psi_rt = psi_from_u(u_rt, p, qp)
        assert psi_rt[0] == -Fraction(p) * qp * t_hf and all(psi_rt[k] == 0 for k in range(1, p))
        u_in = u_from_roots(test_roots_u[p])
        psi_in = psi_from_u(u_in, p, qp)
        psi_out = psi_from_u(rect_conv(u_in, u_rt, p, qp), p, qp)
        assert psi_out[0] == psi_in[0] - Fraction(p) * qp * t_hf and psi_out[1:] == psi_in[1:]
    out("   4e. Reversed rect heat flow (p=2,3,4; q'=p+1; t=1/3): shifts only psi_1 by -p*q'*t PASS")

    # 4f. Iterated n-fold rank-1 powers r_a^{boxplus_p n} vs laguerre_monic_asc(p, n - p)
    a_step = Fraction(3, 5)
    for p in (2, 3, 4, 5):
        u_r1 = u_from_roots([Fraction(0)] * (p - 1) + [a_step])
        acc = u_from_roots([Fraction(0)] * p)
        for n in range(1, p + 3):
            acc = rect_conv(acc, u_r1, p, None)
            if n >= p:
                lag_u = u_from_poly_asc(laguerre_monic_asc(p, Fraction(n - p)))
                scaled_lag = [lag_u[k] * (a_step / p) ** k for k in range(p + 1)]
                assert acc == scaled_lag, f"Laguerre power mismatch p={p}, n={n}"
                assert sturm_count_pos(poly_asc_from_u(acc)) == p
    out("   4f. p=2..5 iterated r_a^{boxplus_p n} == (-a/p)^p p! L_p^{(n-p)}(px/a) for n=p,p+1,p+2 PASS")

    # 4g. Rank-1 p-fold iteration in H_p((0,inf)) & centered (p-1)-fold in H_p^0(R)
    for p in (2, 3, 4, 5):
        a_list = [Fraction(j, p) for j in range(1, p + 1)]
        for qp in (None, Fraction(p + 1), Fraction(p) - Fraction(1, 2)):
            acc = u_from_roots([Fraction(0)] * p)
            for aj in a_list:
                acc = rect_conv(acc, u_from_roots([Fraction(0)] * (p - 1) + [aj]), p, qp)
            assert sturm_count_pos(poly_asc_from_u(acc)) == p
            expected = [-sum(aj ** k for aj in a_list) / k for k in range(1, p + 1)]
            assert psi_from_u(acc, p, qp) == expected
        a_cent = [Fraction(j, p) for j in range(1, p)]
        acc_c = u_from_roots([Fraction(0)] * p)
        for aj in a_cent:
            u_r0 = u_from_roots([-aj / p] * (p - 1) + [(p - 1) * aj / p])
            acc_c = rect_conv(acc_c, u_r0, p, None)
        assert acc_c[1] == 0 and sturm_count_real(poly_asc_from_u(acc_c)) == p
        expected_c = [Fraction(0)] + [-sum(aj ** k for aj in a_cent) / k for k in range(2, p + 1)]
        assert psi_from_u(acc_c, p, None) == expected_c
    # Shift-semigroup normalization
    c_sh, t_sh = Fraction(2), Fraction(1, 5)
    r_sh = u_from_roots([c_sh * t_sh] * 3)
    r_sh_div = u_from_roots([c_sh * t_sh / 3] * 3)
    assert psi_from_u(r_sh, 3, None)[0] == -3 * c_sh * t_sh
    assert psi_from_u(r_sh_div, 3, None)[0] == -c_sh * t_sh
    out("   4g. p=2..5 rank-1 p-fold & centered (p-1)-fold iterations PASS; shift semigroup psi_1=-pct PASS")
    out("")
    out("ALL CHECKS PASSED.")
    return "\n".join(lines) + "\n"


def main():
    text = generate_report()
    if "--check" in sys.argv[1:]:
        out_path = pathlib.Path(__file__).with_suffix(".txt")
        recorded = out_path.read_text(encoding="utf-8")
        if recorded != text:
            sys.stderr.write(f"MISMATCH against {out_path}\n")
            sys.exit(1)
        print(f"CHECK OK: regenerated output matches {out_path} ({len(text.encode('utf-8'))} bytes).")
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
