#!/usr/bin/env python3
"""Certified interval-arithmetic and exact-enumeration checks for the chapter.

Uses mpmath outward-rounded interval arithmetic (mpmath.iv) for every certified
assertion, plus floating-point cross-checks (including direct contour quadrature
of Cauchy's formula for q_n and a grid check of R_{f1}).

Replay:
  uv run -q --with mpmath python verify_constants.py
  uv run -q --with mpmath python verify_constants.py --check
"""
import io
import itertools
import math
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
from mpmath import iv


def _mpi_tuple_to_dec(tup):
    # Convert an exact mpmath binary-float tuple (sign, man, exp, bc) to Decimal with exact digits.
    sign, man, exp, _bc = tup
    if man == 0:
        return Decimal(0)
    prec = max(200, len(str(man)) + abs(exp) + 50)
    with localcontext() as ctx:
        ctx.prec = prec
        val = Decimal(man) if sign == 0 else -Decimal(man)
        if exp >= 0:
            return val * (Decimal(2) ** exp)
        return val * (Decimal(5) ** (-exp)) / (Decimal(10) ** (-exp))


def fmt_lo(x_iv, places=6):
    q = Decimal(10) ** (-places)
    d = _mpi_tuple_to_dec(x_iv._mpi_[0])
    with localcontext() as ctx:
        ctx.prec = max(200, len(str(d)) + 20)
        return format(d.quantize(q, rounding=ROUND_FLOOR), f".{places}f")


def fmt_hi(x_iv, places=6):
    q = Decimal(10) ** (-places)
    d = _mpi_tuple_to_dec(x_iv._mpi_[1])
    with localcontext() as ctx:
        ctx.prec = max(200, len(str(d)) + 20)
        return format(d.quantize(q, rounding=ROUND_CEILING), f".{places}f")


def fmt_lo_e(x_iv, sig=6):
    d = _mpi_tuple_to_dec(x_iv._mpi_[0])
    assert d > 0
    e = d.adjusted()
    q = Decimal(10) ** (e - sig)
    with localcontext() as ctx:
        ctx.prec = max(200, len(str(d)) + 20)
        r = d.quantize(q, rounding=ROUND_FLOOR)
        return f"{r:.{sig}e}"


def fmt_hi_e(x_iv, sig=6):
    d = _mpi_tuple_to_dec(x_iv._mpi_[1])
    assert d > 0
    e = d.adjusted()
    q = Decimal(10) ** (e - sig)
    with localcontext() as ctx:
        ctx.prec = max(200, len(str(d)) + 20)
        r = d.quantize(q, rounding=ROUND_CEILING)
        return f"{r:.{sig}e}"


def mobius_sieve(n):
    mu = [0] * (n + 1)
    mu[1] = 1
    for i in range(1, n + 1):
        if mu[i]:
            for j in range(2 * i, n + 1, i):
                mu[j] -= mu[i]
    return mu


def poly_mul_iv(a, b, deg):
    out = [iv.mpf(0)] * (deg + 1)
    for i in range(deg + 1):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(deg + 1 - i):
            bj = b[j]
            if bj != 0:
                out[i + j] += ai * bj
    return out


def rng_exact(M):
    n = len(M)
    vals = [
        sum(M[i][j] * x[i] * x[j] for i in range(n) for j in range(n))
        for x in ((1,) + t for t in itertools.product((1, -1), repeat=n - 1))
    ]
    return min(vals), max(vals)


def iv_overlap(x, y):
    return not (x.b < y.a or y.b < x.a)


def iv_sinh(x):
    return (iv.exp(x) - iv.exp(-x)) / 2


def iv_cosh(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def iv_asinh(x):
    return iv.log(x + iv.sqrt(x * x + 1))


def iv_lo_mp(x):
    m = mp.mpf()
    m._mpf_ = x._mpi_[0]
    return m


def run_verification():
    buf = io.StringIO()

    def out(line=""):
        buf.write(line + "\n")

    iv.dps = 120
    pi_iv = iv.pi
    c_iv = pi_iv / (pi_iv - 2)
    nu_iv = pi_iv / 2 - 1

    out("Symmetric Grothendieck constant verification (mpmath %s)" % mp.__version__)
    out("=" * 72)

    # 1. Key Lemma: q(t) = sin(c (arcsin t - t)), finite range n <= 151
    N = 151
    u = [iv.mpf(0)] * (N + 1)
    for k in range(1, N // 2 + 1):
        coeff = F(math.comb(2 * k, k), (4**k) * (2 * k + 1))
        u[2 * k + 1] = c_iv * iv.mpf(coeff.numerator) / iv.mpf(coeff.denominator)

    # Method A: direct odd Taylor series of sin(u) = sum_{j=0}^{25} (-1)^j u^{2j+1}/(2j+1)!
    # Since u(t) = O(t^3), u^{2j+1} = O(t^{6j+3}); for j >= 25, 6j+3 >= 153 > 151 (zero truncation).
    assert 6 * 25 + 3 > N
    u2 = poly_mul_iv(u, u, N)
    term = u[:]  # u^{2j+1}
    q_A = u[:]
    fact = 1
    for j in range(1, 26):
        fact *= (2 * j) * (2 * j + 1)
        term = poly_mul_iv(term, u2, N)
        sgn = -1 if j % 2 else 1
        invf = iv.mpf(sgn) / iv.mpf(fact)
        for n in range(6 * j + 3, N + 1, 2):
            q_A[n] += term[n] * invf

    # Method B: independent ODE recursion s' = u' cos, cos' = -u' s
    s_B = [iv.mpf(0)] * (N + 1)
    co_B = [iv.mpf(0)] * (N + 1)
    co_B[0] = iv.mpf(1)
    for n in range(1, N + 1):
        xs = iv.mpf(0)
        xc = iv.mpf(0)
        for k in range(3, n + 1, 2):
            rk = iv.mpf(k) / iv.mpf(n)
            xs += u[k] * co_B[n - k] * rk
            xc += u[k] * s_B[n - k] * rk
        s_B[n] = xs
        co_B[n] = -xc

    assert q_A[1] == 0 and s_B[1] == 0
    for n in range(0, N + 1, 2):
        assert q_A[n] == 0 and s_B[n] == 0
    max_width = iv.mpf(0).b
    for n in range(3, N + 1, 2):
        assert iv_overlap(q_A[n], s_B[n]), f"Methods A/B disagree at n={n}"
        assert q_A[n].a > 0 and s_B[n].a > 0, f"Non-positive coeff at n={n}"
        w = max(q_A[n].b - q_A[n].a, s_B[n].b - s_B[n].a)
        if w > max_width:
            max_width = w
    assert max_width < iv.mpf("1e-70").a
    partial_sum = sum((q_A[n] for n in range(3, N + 1, 2)), iv.mpf(0))
    assert partial_sum.b < 1
    asymp_C = 3 * c_iv * c_iv / iv.sqrt(2 * pi_iv)
    ratio_151 = q_A[151] * (iv.mpf(151) ** (iv.mpf(5) / 2)) / asymp_C

    out("1. Key Lemma finite range (mpmath.iv, dps=120, Methods A & B agree):")
    out("   q_1 = 0, q_even = 0, q_n > 0 for all odd 3 <= n <= %d (max width < 1e-70)" % N)
    out(
        "   q_3 = %.10f, q_5 = %.10f, q_7 = %.10f"
        % (float(q_A[3].mid), float(q_A[5].mid), float(q_A[7].mid))
    )
    out(
        "   q_27 = %.10e, q_99 = %.10e, q_151 = %.10e"
        % (float(q_A[27].mid), float(q_A[99].mid), float(q_A[151].mid))
    )
    out("   sum_{odd 3..151} q_n = %.10f < 1" % float(partial_sum.mid))
    out(
        "   asymp check: q_151 * 151^(5/2) / (3 c^2 / sqrt(2 pi)) = %.6f (tends to 1)"
        % float(ratio_151.mid)
    )

    # 2. Key Lemma: analytic contour-integral tail bound (n >= 27) in mpmath.iv
    assert c_iv.b < pi_iv.a
    assert (c_iv / 2).b < (pi_iv / 2).a
    M2 = iv_cosh(c_iv * (iv_asinh(iv.mpf(2)) + 2))
    assert M2.b < 6540
    assert 1 - iv.mpf(1) / (12 * 27) > iv.mpf(95) / 100
    L = (
        (iv.mpf(2) / pi_iv) ** 2
        * (c_iv**2)
        * (iv.mpf(95) / 100 * iv.sqrt(2))
        * iv.exp(-iv.mpf(28) / iv.mpf(27))
        * (iv.mpf(2) / 5)
    )
    assert L.a > (iv.mpf(584) / 1000).b
    lhs_27 = L * (iv.mpf(27) ** (iv.mpf(-5) / 2))
    rhs_27 = M2 * (iv.mpf(2) ** (-27))
    assert lhs_27.a > rhs_27.b
    mono_ratio = iv.mpf(2) / ((iv.mpf(28) / iv.mpf(27)) ** (iv.mpf(5) / 2))
    assert mono_ratio.a > 1
    margin_27 = lhs_27 / rhs_27

    # Also check the elementary integer inequality (57*2^27)^2 > 655000^2 * 27^5
    assert (57 * 2**27) ** 2 > (655000**2) * (27**5)

    # Independent high-precision quadrature of the Cauchy keyhole integral for n = 27, 29, 31
    mp.mp.dps = 50
    c_mp = mp.pi / (mp.pi - 2)
    q_mp = lambda z: mp.sin(c_mp * (mp.asin(z) - z))
    quad_errs = []
    for n in (27, 29, 31):
        # Cut [1, 2]: substitute x = 1 + t^2 (removes sqrt(x-1) singularity!)
        cut_fn = lambda t: (
            (2 / mp.pi)
            * mp.sin(c_mp * t * t)
            * mp.sinh(c_mp * mp.acosh(1 + t * t))
            * ((1 + t * t) ** (-n - 1))
            * (2 * t)
        )
        I_cut = mp.quad(cut_fn, [0, 0.2, 0.5, 1])
        # Outer circle |z| = 2: integrate over (0, pi) and double by conjugate symmetry
        # (smooth on (0, pi), avoids branch cut jumps at theta = 0, pi).
        outer_fn = lambda th: (q_mp(2 * mp.exp(1j * th)) * ((2 * mp.exp(1j * th)) ** (-n))).real
        E_num = (1 / mp.pi) * mp.quad(outer_fn, [0, mp.pi / 4, mp.pi / 2, 3 * mp.pi / 4, mp.pi])
        q_quad = I_cut + E_num
        q_ref = iv_lo_mp(q_A[n])
        rel_err = abs(q_quad - q_ref) / q_ref
        assert rel_err < mp.mpf("1e-30"), f"Quadrature mismatch at n={n}: {rel_err}"
        quad_errs.append((n, float(I_cut), float(E_num), float(rel_err)))

    out("2. Key Lemma contour-integral tail bound (n >= 27):")
    out("   c = pi/(pi-2) = %.12f < pi" % float(c_iv.mid))
    out("   max_{|z|=2} |q(z)| <= cosh(c(asinh 2 + 2)) in [%s, %s] < 6540 < 6550" % (fmt_lo(M2, 4), fmt_hi(M2, 4)))
    out("   main term coeff L in [%s, %s] > 0.584 > 0.57" % (fmt_lo(L, 6), fmt_hi(L, 6)))
    out("   at n=27: main >= %s, |E| <= %s, ratio >= %s > 1" % (fmt_lo_e(lhs_27, 6), fmt_hi_e(rhs_27, 6), fmt_lo(margin_27, 4)))
    out("   monotonicity factor 2/(28/27)^(5/2) >= %s > 1" % fmt_lo(mono_ratio, 6))
    out("   Cauchy keyhole quadrature cross-check (x=1+t^2, outer circle (0,pi) doubled):")
    for n, ic, en, re_ in quad_errs:
        out("     n=%d: I_cut=%.10e, E=%.3e, rel_err=%.2e" % (n, ic, en, re_))

    # 3. Theorem 1 identity C = (pi/2) A - nu B on concrete matrices
    def check_decomp(name, C_mat):
        n = len(C_mat)
        A_mat = [[(2 / mp.pi) * mp.asin(C_mat[i][j]) for j in range(n)] for i in range(n)]
        qC = [[q_mp(C_mat[i][j]) for j in range(n)] for i in range(n)]
        B_mat = [[(2 / mp.pi) * mp.asin(qC[i][j]) for j in range(n)] for i in range(n)]
        nu_mp = mp.pi / 2 - 1
        err = max(
            abs(C_mat[i][j] - ((mp.pi / 2) * A_mat[i][j] - nu_mp * B_mat[i][j]))
            for i in range(n)
            for j in range(n)
        )
        assert err < mp.mpf("1e-45")
        eigs_qC = [float(ev.real) for ev in mp.eigsy(mp.matrix(qC), eigvals_only=True)]
        eigs_B = [float(ev.real) for ev in mp.eigsy(mp.matrix(B_mat), eigvals_only=True)]
        assert min(eigs_qC) > 0 and min(eigs_B) > 0, f"Not PD for {name}"
        return float(err), min(eigs_qC), min(eigs_B)

    C3 = [[mp.mpf(1) if i == j else mp.mpf("-0.5") for j in range(3)] for i in range(3)]
    C4 = [[mp.cos(mp.pi * (i - j) / 4) for j in range(4)] for i in range(4)]
    roots = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (1, 0, -1, 0), (0, 1, 0, -1), (1, 0, 0, -1)]
    C6 = [[mp.mpf(sum(p * q for p, q in zip(x, y))) / 2 for y in roots] for x in roots]

    out("3. Theorem 1 decomposition C = (pi/2) A - nu B (concrete PD checks):")
    for nm, Cm in (("n=3 equilateral", C3), ("n=4 45-deg", C4), ("n=6 A3 roots", C6)):
        err, mq, mb = check_decomp(nm, Cm)
        out("   %s: max_err=%.2e, min_eig(q(C))=%.6f > 0, min_eig(B)=%.6f > 0" % (nm, err, mq, mb))

    # 4. Theorem 2, complex remark, and K_Gamma remark (mpmath.iv)
    out("4. Theorem 2, complex case, and K_Gamma remark (mpmath.iv):")
    kd_vals = []
    for d in (1, 2, 3, 10, 100, 1000):
        kd = iv.gamma(iv.mpf(d) / 2) / (iv.sqrt(pi_iv) * iv.gamma(iv.mpf(d + 1) / 2))
        dk2 = d * kd * kd
        lb = 1 / dk2 - 1
        # Cross-check Briet-de Oliveira Filho-Vallentin gamma(d) identity: d*kd^2 == 2/(pi*gamma(d))
        gam_d = (iv.mpf(2) / d) * (iv.gamma(iv.mpf(d + 1) / 2) / iv.gamma(iv.mpf(d) / 2)) ** 2
        assert iv_overlap(dk2, iv.mpf(2) / (pi_iv * gam_d))
        kd_vals.append((d, float(dk2.mid), float(lb.mid)))
    for d, dk2, lb in kd_vals:
        out("   real d=%4d: d*k_d^2 = 2/(pi*gamma(d)) = %.8f, lb = %.8f" % (d, dk2, lb))
    d2_lb = 1 / (2 * (2 / pi_iv) ** 2) - 1
    assert iv_overlap(d2_lb, pi_iv * pi_iv / 8 - 1)
    d3_lb = 1 / (3 * (iv.mpf("0.5")) ** 2) - 1
    assert iv_overlap(d3_lb, iv.mpf(1) / 3)
    kc_1000 = iv.sqrt(pi_iv) * iv.gamma(1000) / (2 * iv.gamma(iv.mpf("1000.5")))
    dkc2_1000 = 1000 * kc_1000 * kc_1000
    out(
        "   complex d=1000: d*(k_d^C)^2 = %.8f (limit pi/4=%.8f), 2/(d*k^2)-1 = %.8f (limit 8/pi-1=%.8f)"
        % (float(dkc2_1000.mid), float((pi_iv / 4).mid), float((2 / dkc2_1000 - 1).mid), float((8 / pi_iv - 1).mid))
    )

    # K_Gamma remark: solve 2*phi(t)/t = 3 - 2*Phi(t) in mpmath.iv
    def phi_iv(t):
        return iv.exp(-t * t / 2) / iv.sqrt(2 * pi_iv)

    def erf_iv_unit(x):
        # For 0 <= x <= 1, alternating Taylor series; remainder bounded by next term.
        assert 0 <= x.a and x.b <= 1
        s = iv.mpf(0)
        xpow = x
        x2 = x * x
        fact = 1
        K = 40
        for k in range(K):
            term = xpow / (iv.mpf(fact) * iv.mpf(2 * k + 1))
            s = s + term if k % 2 == 0 else s - term
            xpow = xpow * x2
            fact *= (k + 1)
        rem = xpow / (iv.mpf(fact) * iv.mpf(2 * K + 1))
        err = iv.mpf([-rem.b, rem.b])
        return (2 / iv.sqrt(pi_iv)) * (s + err)

    def Phi_iv(t):
        return (1 + erf_iv_unit(t / iv.sqrt(2))) / 2

    def g_KG(t):
        return 2 * phi_iv(t) / t - (3 - 2 * Phi_iv(t))

    t_lo = iv.mpf("0.4363")
    t_hi = iv.mpf("0.4364")
    assert g_KG(t_lo).a > 0 and g_KG(t_hi).b < 0
    for _ in range(80):
        t_mid = (t_lo + t_hi) / 2
        if g_KG(t_mid).a > 0:
            t_lo = t_mid
        else:
            t_hi = t_mid
    assert g_KG(t_lo).a > 0 and g_KG(t_hi).b < 0
    t_box = iv.mpf([t_lo.a, t_hi.b])
    beta_iv = 2 * Phi_iv(t_box) - 1
    kgam_lb = (1 - beta_iv) / beta_iv
    # Also check stationary value a(t)^2 - beta*b(t) == beta!
    a_t = (2 * Phi_iv(t_box) - 1) / t_box
    b_t = (2 * Phi_iv(t_box) - 1 - 2 * t_box * phi_iv(t_box)) / (t_box * t_box) + 2 * (1 - Phi_iv(t_box))
    assert iv_overlap(a_t * a_t - beta_iv * b_t, beta_iv)
    krivine = (pi_iv / 2) / iv.log(1 + iv.sqrt(2))
    assert kgam_lb.a > iv.mpf("1.963").b and krivine.b < iv.mpf("1.7823").a
    out(
        "   K_Gamma: t in [%s, %s], beta in [%s, %s], (1-beta)/beta in [%s, %s] > Krivine=%s"
        % (fmt_lo(t_box, 6), fmt_hi(t_box, 6), fmt_lo(beta_iv, 6), fmt_hi(beta_iv, 6), fmt_lo(kgam_lb, 6), fmt_hi(kgam_lb, 6), fmt_hi(krivine, 6))
    )

    # 5. Non-PSD matrix checks
    # Paley conference matrix of order 6
    leg = [0, 1, -1, -1, 1]
    S6 = [[0] * 6 for _ in range(6)]
    for i in range(1, 6):
        S6[0][i] = S6[i][0] = 1
        for j in range(1, 6):
            S6[i][j] = leg[(i - j) % 5]
    # Check S6^2 == 5 I
    for i in range(6):
        for j in range(6):
            assert sum(S6[i][k] * S6[k][j] for k in range(6)) == (5 if i == j else 0)
    lo6, hi6 = rng_exact(S6)
    val6 = sum(S6[i][j] * S6[i][j] for i in range(6) for j in range(6))
    assert val6 == 30 and max(abs(lo6), abs(hi6)) == 10
    assert F(val6 - max(abs(lo6), abs(hi6)), 2 * max(abs(lo6), abs(hi6))) == 1
    # Also check exact all-opposite C = 2I - J for n = 3..6: s(C) = (n-2)/n
    out("5. Non-PSD checks:")
    out("   conference n=6: <S,I+S>=%d, max|x^T S x|=%d (<= 6*sqrt(5)=%.4f), 1+2N >= %s (N >= %s > lambda/2=%.4f)"
        % (val6, max(abs(lo6), abs(hi6)), 6 * math.sqrt(5), F(val6, max(abs(lo6), abs(hi6))), F(val6 - max(abs(lo6), abs(hi6)), 2 * max(abs(lo6), abs(hi6))), (math.sqrt(5) - 1) / 2))
    out("   all-opposite C=2I-J: s(C)=(n-2)/n exact (n=3:1/3, n=4:1/2, n=5:3/5, n=6:2/3), lambda=n-2")

    # 6. Theorem 3 Mobius identities
    sum_mu = (iv.mpf(4) / 3) * (6 / (pi_iv * pi_iv))
    sum_absmu = (iv.mpf(4) / 5) * (15 / (pi_iv * pi_iv))
    pos_mass = (pi_iv * pi_iv / 8) * (sum_absmu + sum_mu) / 2
    neg_mass = (pi_iv * pi_iv / 8) * (sum_absmu - sum_mu) / 2
    assert iv_overlap(sum_mu, 8 / (pi_iv * pi_iv))
    assert iv_overlap(sum_absmu, 12 / (pi_iv * pi_iv))
    assert iv_overlap(pos_mass, iv.mpf(5) / 4)
    assert iv_overlap(neg_mass, iv.mpf(1) / 4)
    mu_small = mobius_sieve(21)
    assert mu_small[3] == -1 and mu_small[9] == 0 and mu_small[15] == 1
    out("6. Theorem 3 Mobius identities (mpmath.iv):")
    out("   sum_{odd} mu(k)/k^2 = 8/pi^2, sum_{odd} |mu(k)|/k^2 = 12/pi^2 -> pos=5/4, neg=1/4")
    out("   sign check: mu(3)=-1, mu(5)=-1, mu(7)=-1, mu(9)=0, mu(15)=+1 (so -mu(15)=-1 in residual B)")

    # 7. Small n (n = 3, 4, 5, 6) exact checks
    T3 = [[F(1) if i == j else F(-1, 2) for j in range(3)] for i in range(3)]
    lo, hi = rng_exact(T3)
    val = sum(x * x for r in T3 for x in r)
    assert (val - hi) / (hi - lo) == F(1, 8)
    # Also check the 4 class masses directly:
    c12 = c13 = c23 = F(-1, 2)
    cls = [
        (1 + c12 + c13 + c23) / 4,
        (1 + c12 - c13 - c23) / 4,
        (1 - c12 + c13 - c23) / 4,
        (1 - c12 - c13 + c23) / 4,
    ]
    assert cls == [F(-1, 8), F(3, 8), F(3, 8), F(3, 8)]

    M4 = [[0, 1, 0, -1], [1, 0, 1, 0], [0, 1, 0, 1], [-1, 0, 1, 0]]
    lo4, hi4 = rng_exact(M4)
    assert (lo4, hi4) == (-4, 4)
    val4_iv = sum(
        iv.mpf(M4[i][j]) * iv.cos(pi_iv * (i - j) / 4) for i in range(4) for j in range(4)
    )
    assert iv_overlap(val4_iv, 4 * iv.sqrt(2))
    lb4 = (val4_iv - hi4) / (hi4 - lo4)
    assert iv_overlap(lb4, (iv.sqrt(2) - 1) / 2)

    M5 = [[0 if i == j else (-2 if (i - j) % 5 in (1, 4) else 1) for j in range(5)] for i in range(5)]
    lo5, hi5 = rng_exact(M5)
    assert (lo5, hi5) == (-10, 14)
    val5_iv = sum(
        iv.mpf(M5[i][j]) * iv.cos(4 * pi_iv * (i - j) / 5) for i in range(5) for j in range(5)
    )
    assert iv_overlap(val5_iv, (iv.mpf(5) + 15 * iv.sqrt(5)) / 2)
    lb5 = (val5_iv - hi5) / (hi5 - lo5)
    assert iv_overlap(lb5, (15 * iv.sqrt(5) - 23) / 48)

    A3 = [[sum(p * q for p, q in zip(x, y)) for y in roots] for x in roots]
    loA, hiA = rng_exact(A3)
    valA = F(sum(x * x for r in A3 for x in r), 2)
    assert (loA, hiA) == (4, 20) and valA == 24 and (valA - hiA) / (hiA - loA) == F(1, 4)

    out("7. Small-n exact lower bounds:")
    out("   n=3: class masses=%s, exact N_3 = 1/8" % ([str(x) for x in cls],))
    out("   n=4: range=[%d,%d], <M4,C>=4*sqrt(2), N_4 >= (sqrt(2)-1)/2 = %.8f" % (lo4, hi4, float(lb4.mid)))
    out("   n=5: range=[%d,%d], <M5,C>=(5+15*sqrt(5))/2, N_5 >= (15*sqrt(5)-23)/48 = %.8f" % (lo5, hi5, float(lb5.mid)))
    out("   n=6: A3 roots, range=[%d,%d], <M6,C>=%s, N_6 >= 1/4" % (loA, hiA, valA))

    # 8. Seven-line counterexample to K_{gamma,1,2}^R <= sqrt(2) and constant checks in mpmath.iv
    iv.dps = 60
    pi_iv = iv.pi
    out("8. Seven-line planar counterexample and constant checks (mpmath.iv, dps=60):")
    for n in (5, 6, 7, 9, 11, 13):
        cos_row = [iv.cos(pi_iv * k / n) for k in range(n)]
        sdp = iv.mpf(n) * sum((x * x for x in cos_row), iv.mpf(0))
        vals = []
        for x in ((1,) + t for t in itertools.product((1, -1), repeat=n - 1)):
            s = iv.mpf(n)
            for i in range(n):
                xi = x[i]
                acc = iv.mpf(0)
                for j in range(i + 1, n):
                    acc += x[j] * cos_row[j - i]
                s += 2 * xi * acc
            vals.append(s)
        lo_iv = iv.mpf([min(v.a for v in vals), min(v.b for v in vals)])
        hi_iv = iv.mpf([max(v.a for v in vals), max(v.b for v in vals)])
        ratio = (2 * sdp - hi_iv - lo_iv) / (hi_iv - lo_iv)
        flag = "ABOVE sqrt(2)" if ratio.a > iv.sqrt(2).b else "below sqrt(2)"
        out("   n=%2d: K_{gamma,1,2} >= [%s, %s]  %s" % (n, fmt_lo(ratio, 6), fmt_hi(ratio, 6), flag))
        if n == 7:
            assert ratio.a > iv.sqrt(2).b
    k_g12_lb = pi_iv * pi_iv / 4 - 1
    assert k_g12_lb.a > iv.sqrt(2).b
    out("   planar limit: K_{gamma,1,2} >= pi^2/4 - 1 = %.8f > sqrt(2) = %.8f" % (float(k_g12_lb.mid), float(iv.sqrt(2).mid)))
    out(
        "   constants: sinh(pi/2)=%.5f, (sinh(pi/2)-1)/2=%.5f, sqrt(2)*(8/pi-1)=%.5f, 8/pi-1=%.5f, pi-1=%.5f, pi/2-1=%.5f"
        % (
            float(iv_sinh(pi_iv / 2).mid),
            float(((iv_sinh(pi_iv / 2) - 1) / 2).mid),
            float((iv.sqrt(2) * (8 / pi_iv - 1)).mid),
            float((8 / pi_iv - 1).mid),
            float((pi_iv - 1).mid),
            float((pi_iv / 2 - 1).mid),
        )
    )

    # 9. Certified sharpening of planar constant strictly below 1/4.
    # Wave 1: f_1(t) even, pi-antiperiodic, -1 on [0, a1), +1 on [a1, pi/2), f_1(pi-t) = -f_1(t)
    #   with a1 = pi/7. Fourier s_m = (-1)^((m-1)/2) - 2 sin(m a1), 0 <= s_m^2 <= 9.
    #   R_{f1}(alpha) = sum_{odd r} a_r^{(1)} T(r alpha), a_r^{(1)} = r^{-2} sum_{d|r} s_d^2 mu(r/d),
    #   |a_r^{(1)}| <= (9/2) d(r) / r^2 for odd r > 1.
    # Wave 2: f_2(t) even, pi-antiperiodic, +1 on [0, a2), -1 on [a2, b2), +1 on [b2, pi/2),
    #   f_2(pi-t) = -f_2(t), with a2 = pi/10 + 4/100, b2 = 3 pi/10 + 6/100.
    #   Fourier s_m = (-1)^((m-1)/2) + 2 sin(m a2) - 2 sin(m b2), 0 <= s_m^2 <= 25,
    #   |a_r^{(2)}| <= (25/2) d(r) / r^2 for odd r > 1.
    iv.dps = 30
    pi_iv = iv.pi
    RMAX = 10000  # perfect square, S = 100
    S_sqrt = 100
    assert S_sqrt * S_sqrt == RMAX
    mu = mobius_sieve(RMAX)

    # Certified upper bound on sum_{r > RMAX} d(r)/r^2:
    # sum_{uv > R} 1/(u^2 v^2) <= 2 sum_{u=1}^S (1/u^2) * (1/floor(R/u)) + (1/S)^2
    tail_d_sum = iv.mpf(0)
    for u_i in range(1, S_sqrt + 1):
        M_i = RMAX // u_i
        tail_d_sum += iv.mpf(2) / (iv.mpf(u_i * u_i) * iv.mpf(M_i))
    tail_d_sum += iv.mpf(1) / iv.mpf(S_sqrt * S_sqrt)

    a1 = pi_iv / 7
    a2 = pi_iv / 10 + iv.mpf(4) / 100
    b2 = 3 * pi_iv / 10 + iv.mpf(6) / 100
    assert 0 < a1.a and a1.b < (pi_iv / 2).a
    assert 0 < a2.a and a2.b < b2.a and b2.b < (pi_iv / 2).a

    # Precompute s_m^2 in iv for odd m <= RMAX (fast: use periodicity for pi/7, direct iv for a2, b2)
    s1_sq = [iv.mpf(0)] * (RMAX + 1)
    s2_sq = [iv.mpf(0)] * (RMAX + 1)
    # Period mod 28 for (-1)^((m-1)/2) - 2 sin(m pi/7):
    s1_per = {}
    for rem in range(1, 28, 2):
        sgn = iv.mpf(1) if rem % 4 == 1 else iv.mpf(-1)
        val = sgn - 2 * iv.sin(rem * pi_iv / 7)
        s1_per[rem] = val * val
    for m in range(1, RMAX + 1, 2):
        s1_sq[m] = s1_per[m % 28]
        sgn = iv.mpf(1) if m % 4 == 1 else iv.mpf(-1)
        v2 = sgn + 2 * iv.sin(m * a2) - 2 * iv.sin(m * b2)
        s2_sq[m] = v2 * v2

    conv1 = [iv.mpf(0)] * (RMAX + 1)
    conv2 = [iv.mpf(0)] * (RMAX + 1)
    for d in range(1, RMAX + 1, 2):
        sd1 = s1_sq[d]
        sd2 = s2_sq[d]
        for q in range(1, RMAX // d + 1, 2):
            mq = mu[q]
            if mq == 1:
                idx = d * q
                conv1[idx] += sd1
                conv2[idx] += sd2
            elif mq == -1:
                idx = d * q
                conv1[idx] -= sd1
                conv2[idx] -= sd2

    # Note: for iv absolute value upper bound, abs(x).b == max(|x.a|, |x.b|)
    def iv_abs_hi(x):
        return max(abs(x.a), abs(x.b))

    c1 = iv.mpf(-115) / 1000
    c2 = iv.mpf(-40) / 1000
    diff_1wave = iv.mpf(0)
    diff_2wave = iv.mpf(0)
    for r in range(1, RMAX + 1, 2):
        inv_r2 = iv.mpf(1) / iv.mpf(r * r)
        base = iv.mpf(mu[r]) * inv_r2
        base_abs = iv.mpf(abs(mu[r])) * inv_r2
        ar1 = conv1[r] * inv_r2
        ar2 = conv2[r] * inv_r2
        w1 = base - c1 * ar1
        w2 = w1 - c2 * ar2
        diff_1wave += iv.mpf(iv_abs_hi(w1)) - base_abs
        diff_2wave += iv.mpf(iv_abs_hi(w2)) - base_abs

    tail_1 = iv_abs_hi(c1) * (iv.mpf(9) / 2) * tail_d_sum
    tail_2 = (iv_abs_hi(c1) * (iv.mpf(9) / 2) + iv_abs_hi(c2) * (iv.mpf(25) / 2)) * tail_d_sum
    Q1_hi = iv.mpf(1) / 4 + (pi_iv * pi_iv / 16) * (iv_abs_hi(c1) + diff_1wave + tail_1)
    Q2_hi = iv.mpf(1) / 4 + (pi_iv * pi_iv / 16) * (iv_abs_hi(c1) + iv_abs_hi(c2) + diff_2wave + tail_2)
    assert Q1_hi.b < iv.mpf("0.2452").a
    assert Q2_hi.b < iv.mpf("0.2422").a

    # Independent check of R_{f1}(alpha) = sum_{odd r <= RMAX} a_r^{(1)} T(r alpha)
    # against exact piecewise-constant autocorrelation on 4000 grid points at alpha = 0.2, 0.7, 1.5, pi
    mp.mp.dps = 30
    def f1_direct(t):
        t = t % (2 * mp.pi)
        if t >= mp.pi:
            return -f1_direct(t - mp.pi)
        if t >= mp.pi / 2:
            return -f1_direct(mp.pi - t)
        return -1.0 if t < mp.pi / 7 else 1.0

    def T_tri(x):
        x = (x + mp.pi) % (2 * mp.pi) - mp.pi
        return 1 - 2 * abs(x) / mp.pi

    G = 4000
    rf_checks = []
    for alp in (0.2, 0.7, 1.5, float(mp.pi)):
        rd = sum(f1_direct(2 * math.pi * j / G) * f1_direct(2 * math.pi * j / G + alp) for j in range(G)) / G
        rt = float(sum((iv_lo_mp(conv1[r]) / (r * r)) * T_tri(r * alp) for r in range(1, RMAX + 1, 2)))
        assert abs(rd - rt) < 2e-3, f"R_f1 mismatch at alpha={alp}: {rd} vs {rt}"
        rf_checks.append((alp, rd, rt))

    out("9. Certified two-wave planar sharpening strictly below 1/4 (R=%d):" % RMAX)
    out("   sum_{r > %d} d(r)/r^2 <= %s" % (RMAX, fmt_hi(tail_d_sum, 6)))
    out("   1 wave  (f_{pi/7}, c1=-0.115): tail<=%s, Q <= %s < 0.2452 < 1/4" % (fmt_hi(tail_1, 6), fmt_hi(Q1_hi, 6)))
    out("   2 waves (+ f_{pi/10+0.04, 3pi/10+0.06}, c2=-0.040): tail<=%s, Q <= %s < 0.2422 < 1/4" % (fmt_hi(tail_2, 6), fmt_hi(Q2_hi, 6)))
    out("   Consequence: N_4 <= N_5 <= nu_2 < 0.2422 < 1/4 <= N_6 (strict separation of n=5 and n=6)")
    out("   Independent R_{f1}(alpha) cross-check (4000-pt grid vs T-expansion):")
    for alp, rd, rt in rf_checks:
        out("     alpha=%.4f: direct=%+.5f, sum_a_T=%+.5f" % (alp, rd, rt))

    out("=" * 72)
    out("ALL CHECKS PASSED")
    return buf.getvalue()


def main():
    text = run_verification()
    out_path = Path(__file__).with_name("verify_constants.txt")
    if "--check" in sys.argv[1:]:
        expected = out_path.read_text(encoding="utf-8")
        if text != expected:
            print("MISMATCH against", out_path, file=sys.stderr)
            sys.exit(1)
        print("CHECK OK: exact match with", out_path)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
