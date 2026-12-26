#!/usr/bin/env python3
"""Exact rational and 80-digit Decimal verification for near-torsion
sensitivity, dual-slack laws, normal-fan selection, conditioning, and
D-optimal contrast around arithmetic torsion loci E_0 = E_N.

Pure Python 3 standard library, single-threaded, deterministic.
Supports --check to verify stdout byte-identically against
verify_near_torsion_sensitivity.txt.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import io
import math
import os
import sys

getcontext().prec = 80

Z0 = Decimal(0)
Z1 = Decimal(1)
Z2 = Decimal(2)
Z3 = Decimal(3)
Z4 = Decimal(4)


def compute_pi():
    """Machin's formula for pi at 80-digit Decimal precision."""
    def atan_recip(n):
        n2 = Decimal(n * n)
        term = Z1 / Decimal(n)
        total = term
        k = 1
        while True:
            term = -term / n2
            add = term / Decimal(2 * k + 1)
            if add == 0:
                break
            total += add
            k += 1
        return total

    return Z4 * (Z4 * atan_recip(5) - atan_recip(239))


PI80 = compute_pi()


def dec_sin(t):
    t2 = t * t
    term = t
    total = t
    k = 1
    while True:
        term = -term * t2 / Decimal((2 * k) * (2 * k + 1))
        if abs(term) < Decimal("1e-76"):
            break
        total += term
        k += 1
    return total


def dec_cos(t):
    t2 = t * t
    term = Z1
    total = Z1
    k = 1
    while True:
        term = -term * t2 / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < Decimal("1e-76"):
            break
        total += term
        k += 1
    return total


def dec_acos(x):
    t = Decimal(str(math.acos(float(x))))
    for _ in range(12):
        dt = (dec_cos(t) - x) / dec_sin(t)
        t += dt
        if abs(dt) < Decimal("1e-72"):
            break
    return t


def gl_nodes_weights(n):
    """Gauss-Legendre nodes and weights on [-1, 1] in 80-digit Decimal."""
    nodes = []
    weights = []
    half = (n + 1) // 2
    for i in range(half):
        x = Decimal(str(math.cos(math.pi * (i + 0.75) / (n + 0.5))))
        for _ in range(50):
            p0, p1 = Z1, x
            for k in range(2, n + 1):
                p0, p1 = p1, (Decimal(2 * k - 1) * x * p1 - Decimal(k - 1) * p0) / Decimal(k)
            dp = Decimal(n) * (x * p1 - p0) / (x * x - Z1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < Decimal("1e-72"):
                break
        p0, p1 = Z1, x
        for k in range(2, n + 1):
            p0, p1 = p1, (Decimal(2 * k - 1) * x * p1 - Decimal(k - 1) * p0) / Decimal(k)
        dp = Decimal(n) * (x * p1 - p0) / (x * x - Z1)
        wt = Z2 / ((Z1 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(wt)
        if i != n - 1 - i:
            nodes.append(x)
            weights.append(wt)
    pairs = sorted(zip(nodes, weights), key=lambda pair: pair[0])
    return [pair[0] for pair in pairs], [pair[1] for pair in pairs]


GL_X, GL_W = gl_nodes_weights(80)


# =====================================================================
# Exact Fraction polynomial and linear-algebra helpers
# =====================================================================

def fpoly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def fpoly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i, x in enumerate(a):
        res[i] += x
    for i, x in enumerate(b):
        res[i] += x
    return fpoly_trim(res)


def fpoly_sub(a, b):
    return fpoly_add(a, [-x for x in b])


def fpoly_mul(a, b):
    if not a or not b:
        return []
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return fpoly_trim(res)


def fpoly_deriv(a):
    return fpoly_trim([Fraction(i) * a[i] for i in range(1, len(a))])


def fpoly_eval(a, x):
    acc = Fraction(0)
    for coeff in reversed(a):
        acc = acc * x + coeff
    return acc


def fpoly_from_roots(roots):
    p = [Fraction(1)]
    for r in roots:
        p = fpoly_mul(p, [-r, Fraction(1)])
    return p


def f_solve(mat, rhs):
    n = len(mat)
    aug = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = col
        while aug[piv][col] == 0:
            piv += 1
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        aug[col] = [val / div for val in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(n + 1)]
    return [aug[i][n] for i in range(n)]


# Exact Q(sqrt(73)) arithmetic for the ell=2, N=2 D-optimal witness
class QSqrt73:
    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, other):
        if not isinstance(other, QSqrt73):
            other = QSqrt73(other)
        return QSqrt73(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        if not isinstance(other, QSqrt73):
            other = QSqrt73(other)
        return QSqrt73(self.a - other.a, self.b - other.b)

    def __neg__(self):
        return QSqrt73(-self.a, -self.b)

    def __mul__(self, other):
        if not isinstance(other, QSqrt73):
            other = QSqrt73(other)
        return QSqrt73(self.a * other.a + 73 * self.b * other.b,
                       self.a * other.b + self.b * other.a)

    def inv(self):
        norm = self.a * self.a - 73 * self.b * self.b
        return QSqrt73(self.a / norm, -self.b / norm)

    def __truediv__(self, other):
        if not isinstance(other, QSqrt73):
            other = QSqrt73(other)
        return self * other.inv()

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def to_decimal(self):
        return (Decimal(self.a.numerator) / Decimal(self.a.denominator)
                + (Decimal(self.b.numerator) / Decimal(self.b.denominator)) * Decimal(73).sqrt())


def q_inv(mat):
    n = len(mat)
    aug = [[mat[i][j] for j in range(n)]
           + [QSqrt73(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = col
        while aug[piv][col].is_zero():
            piv += 1
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = aug[col][col].inv()
        aug[col] = [val * inv_p for val in aug[col]]
        for r in range(n):
            if r != col and not aug[r][col].is_zero():
                fac = aug[r][col]
                aug[r] = [aug[r][j] - fac * aug[col][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


def q_solve(mat, rhs):
    inv_m = q_inv(mat)
    n = len(rhs)
    return [sum((inv_m[i][j] * rhs[j] for j in range(n)), QSqrt73(0)) for i in range(n)]


# =====================================================================
# Decimal polynomial and linear-algebra helpers
# =====================================================================

def dpoly_eval(a, x):
    acc = Z0
    for coeff in reversed(a):
        acc = acc * x + coeff
    return acc


def dpoly_deriv(a):
    return [Decimal(i) * a[i] for i in range(1, len(a))]


def dpoly_from_roots(roots):
    p = [Z1]
    for r in roots:
        nxt = [Z0] * (len(p) + 1)
        for i, coeff in enumerate(p):
            nxt[i] -= r * coeff
            nxt[i + 1] += coeff
        p = nxt
    return p


def d_solve(mat, rhs):
    n = len(mat)
    aug = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) == 0:
            raise ValueError("Singular matrix")
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] /= div
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(col, n + 1):
                    aug[r][j] -= fac * aug[col][j]
    return [aug[i][n] for i in range(n)]


def d_inv(mat):
    n = len(mat)
    aug = [list(mat[i]) + [Z1 if i == j else Z0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for j in range(2 * n):
            aug[col][j] /= div
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(2 * n):
                    aug[r][j] -= fac * aug[col][j]
    return [row[n:] for row in aug]


# =====================================================================
# Harmonic measure, Abel-Jacobi differentials, and Riemann-bilinear Jacobian
# =====================================================================

def interval_moments(endpoints, idx_lo, idx_hi, deg_max, n_panels=6):
    """Integrate x^d / sqrt(|D(x)|) on [endpoints[idx_lo], endpoints[idx_hi]]
    using the sine substitution x = mid + rad * sin(t) on 6 Gauss-Legendre panels."""
    a = endpoints[idx_lo]
    b = endpoints[idx_hi]
    mid = (a + b) / Z2
    rad = (b - a) / Z2
    others = [e for i, e in enumerate(endpoints) if i not in (idx_lo, idx_hi)]
    out = [Z0] * (deg_max + 1)
    half_pi = PI80 / Z2
    sub_h = half_pi / Decimal(n_panels)
    for panel in range(n_panels):
        t_mid = -half_pi + sub_h * Decimal(2 * panel + 1)
        for u, w in zip(GL_X, GL_W):
            x = mid + rad * dec_sin(t_mid + sub_h * u)
            prod = Z1
            for e in others:
                prod *= abs(x - e)
            wt = sub_h * w / prod.sqrt()
            xp = Z1
            for d in range(deg_max + 1):
                out[d] += wt * xp
                xp *= x
    return out


def compute_omega_and_q(endpoints):
    """Compute (omega, cum_omega, q_list, h) where int_{G_r} q_k/sqrt(D) = delta_{rk}
    for the holomorphic branch sqrt(D(z)) ~ z^ell at infinity."""
    ell = len(endpoints) // 2
    gap_moms = [interval_moments(endpoints, 2 * r - 1, 2 * r, ell - 1) for r in range(1, ell)]
    mat_a = [[gap_moms[r][d] for d in range(ell - 1)] for r in range(ell - 1)]
    rhs_a = [-gap_moms[r][ell - 1] for r in range(ell - 1)]
    h = d_solve(mat_a, rhs_a) + [Z1]
    omegas = []
    for m in range(1, ell + 1):
        bm = interval_moments(endpoints, 2 * m - 2, 2 * m - 1, ell - 1)
        val = sum(h[d] * bm[d] for d in range(ell))
        sgn = Z1 if (ell - m) % 2 == 0 else -Z1
        omegas.append(sgn * val / PI80)
    cum = []
    acc = Z0
    for r in range(ell - 1):
        acc += omegas[r]
        cum.append(acc)
    mat_b = [[(Z1 if (ell - (r + 1)) % 2 == 0 else -Z1) * gap_moms[r][d]
              for d in range(ell - 1)] for r in range(ell - 1)]
    mat_b_inv = d_inv(mat_b)
    q_list = [[mat_b_inv[d][k] for d in range(ell - 1)] for k in range(ell - 1)]
    return omegas, cum, q_list, h


def harmonic_jacobian_analytic(endpoints, N, M0, Q0_coeffs, q_list):
    """Analytic Jacobian:
       d(tomega_k)/d(e_j) = +(1 / (2 N M0)) * (-1)^{ell - m_j} * q_k(e_j) * sigma_end(e_j) * |Q0(e_j)|."""
    ell = len(endpoints) // 2
    jac = []
    for k in range(ell - 1):
        row = []
        for j, ej in enumerate(endpoints):
            m_j = j // 2 + 1
            sigma_end = -Z1 if j % 2 == 0 else Z1
            sgn_band = Z1 if (ell - m_j) % 2 == 0 else -Z1
            qv = dpoly_eval(q_list[k], ej)
            abs_q0 = abs(dpoly_eval(Q0_coeffs, ej))
            row.append(sgn_band * qv * sigma_end * abs_q0 / (Z2 * Decimal(N) * M0))
        jac.append(row)
    return jac


def verify_harmonic_jacobian(label, endpoints_d, T0_d, M0_d, Q0_d, tol=Decimal("1e-44")):
    ell = len(endpoints_d) // 2
    N = len(T0_d) - 1
    omegas, cum, q_list, h = compute_omega_and_q(endpoints_d)
    assert abs(sum(omegas) - Z1) < Decimal("1e-55")
    t0p = dpoly_deriv(T0_d)
    for xtest in [Decimal("0.31415"), Decimal("1.73205"), Decimal("5.12345")]:
        lhs = dpoly_eval(h, xtest) * Decimal(N) * dpoly_eval(Q0_d, xtest)
        rhs = dpoly_eval(t0p, xtest)
        assert abs(lhs - rhs) < Decimal("1e-55") * (Z1 + abs(rhs))
    jac_th = harmonic_jacobian_analytic(endpoints_d, N, M0_d, Q0_d, q_list)
    d0p = dpoly_deriv(dpoly_from_roots(endpoints_d))
    for k in range(ell - 1):
        for j, ej in enumerate(endpoints_d):
            alt = dpoly_eval(q_list[k], ej) * dpoly_eval(h, ej) / dpoly_eval(d0p, ej)
            assert abs(alt - jac_th[k][j]) < Decimal("1e-55") * (Z1 + abs(alt))
    step = Decimal("1e-24")
    max_err = Z0
    for j in range(2 * ell):
        ep_p = list(endpoints_d)
        ep_m = list(endpoints_d)
        ep_p[j] += step
        ep_m[j] -= step
        _, cum_p, _, _ = compute_omega_and_q(ep_p)
        _, cum_m, _, _ = compute_omega_and_q(ep_m)
        for k in range(ell - 1):
            fd = (cum_p[k] - cum_m[k]) / (Z2 * step)
            err = abs(fd - jac_th[k][j])
            if err > max_err:
                max_err = err
    assert max_err < tol, f"{label}: Jacobian err {max_err} >= {tol}"
    print(f"    Jacobian ({label}): sum(omega)-1={float(sum(omegas)-Z1):+.2e}, "
          f"max|FD - analytic|={float(max_err):.3e}  [EXACT]")
    return omegas, cum, q_list, jac_th


# =====================================================================
# Torsion-locus exact algebra and perturbed Chebyshev solver
# =====================================================================

def frac_to_dec(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)


def tv_dist_frac(w1, w2):
    return sum(abs(a - b) for a, b in zip(w1, w2)) / Fraction(2)


def find_real_roots(coeffs, lo, hi, n_scan=400):
    roots = []
    dp = dpoly_deriv(coeffs)
    xs = [lo + (hi - lo) * Decimal(i) / Decimal(n_scan) for i in range(n_scan + 1)]
    vals = [dpoly_eval(coeffs, x) for x in xs]
    for i in range(n_scan):
        if vals[i] * vals[i + 1] <= 0:
            a, b = xs[i], xs[i + 1]
            fa, fb = vals[i], vals[i + 1]
            if fa == 0:
                r = a
            elif fb == 0:
                r = b
            else:
                for _ in range(120):
                    mid = (a + b) / Z2
                    fm = dpoly_eval(coeffs, mid)
                    if fa * fm <= 0:
                        b, fb = mid, fm
                    else:
                        a, fa = mid, fm
                    if b - a < Decimal("1e-65"):
                        break
                r = (a + b) / Z2
            for _ in range(10):
                dr = dpoly_eval(coeffs, r) / dpoly_eval(dp, r)
                r -= dr
                if abs(dr) < Decimal("1e-68"):
                    break
            if not roots or abs(r - roots[-1]) > Decimal("1e-40"):
                roots.append(r)
    return roots


def build_torsion_data(endpoints_f, t0_f, m0_f, closed_gaps_f):
    ell = len(endpoints_f) // 2
    N = len(t0_f) - 1
    assert len(closed_gaps_f) == N - ell
    x0 = sorted(list(endpoints_f) + list(closed_gaps_f))
    assert len(x0) == N + ell
    d0_f = fpoly_from_roots(endpoints_f)
    q0_f = fpoly_from_roots(closed_gaps_f) if closed_gaps_f else [Fraction(1)]
    r0_f = fpoly_mul(d0_f, q0_f)
    r0p_f = fpoly_deriv(r0_f)
    t0p_f = fpoly_deriv(t0_f)
    assert fpoly_sub(fpoly_mul(t0_f, t0_f), [m0_f * m0_f]) == fpoly_mul(d0_f, fpoly_mul(q0_f, q0_f))
    signs = [1 if fpoly_eval(t0_f, x) == m0_f else -1 for x in x0]
    for x, s in zip(x0, signs):
        assert fpoly_eval(t0_f, x) == s * m0_f
    gaps = [(endpoints_f[2 * k - 1], endpoints_f[2 * k]) for k in range(1, ell)]

    def vertex_design(sigma):
        gammas = [gaps[k][sigma[k]] for k in range(ell - 1)]
        poly_p = fpoly_from_roots(gammas)
        w = [m0_f * abs(fpoly_eval(poly_p, x)) / abs(fpoly_eval(r0p_f, x)) for x in x0]
        assert sum(w) == Fraction(1)
        supp_idx = [i for i, x in enumerate(x0) if x not in gammas]
        assert len(supp_idx) == N + 1
        return gammas, poly_p, w, supp_idx

    def lambda_v(v_f, u_coeffs):
        acc = Fraction(0)
        for j, (ej, vj) in enumerate(zip(endpoints_f, v_f)):
            m_j = j // 2 + 1
            sgn_band = 1 if (ell - m_j) % 2 == 0 else -1
            sigma_end = -1 if j % 2 == 0 else 1
            acc += sgn_band * fpoly_eval(u_coeffs, ej) * sigma_end * abs(fpoly_eval(q0_f, ej)) * vj
        return acc

    def predict(v_f):
        u_vec = [lambda_v(v_f, [Fraction(0)] * d + [Fraction(1)]) for d in range(ell - 1)]
        f_vals = []
        for x in x0:
            if x in endpoints_f:
                j = endpoints_f.index(x)
                f_vals.append(signs[x0.index(x)] * fpoly_eval(t0p_f, x) * v_f[j])
            else:
                f_vals.append(Fraction(0))
        all_sigmas = [tuple((bits >> k) & 1 for k in range(ell - 1)) for bits in range(1 << (ell - 1))]
        mu_map = {}
        for sigma in all_sigmas:
            _, _, w, _ = vertex_design(sigma)
            mu_map[sigma] = sum(wi * fi for wi, fi in zip(w, f_vals))
        max_mu = max(mu_map.values())
        winners = [s for s in all_sigmas if mu_map[s] == max_mu]
        sigma = winners[0]
        gammas, poly_p, _, _ = vertex_design(sigma)
        slacks = {}
        for k in range(ell - 1):
            other_g = [gammas[r] for r in range(ell - 1) if r != k]
            p_minus_k = fpoly_from_roots(other_g) if other_g else [Fraction(1)]
            pp_abs = abs(fpoly_eval(fpoly_deriv(poly_p), gammas[k]))
            sgn_s = 1 if sigma[k] == 0 else -1
            dk = abs(fpoly_eval(r0p_f, gammas[k])) * sgn_s * lambda_v(v_f, p_minus_k) / (2 * m0_f * pp_abs)
            sig_flip = list(sigma)
            sig_flip[k] ^= 1
            sig_flip = tuple(sig_flip)
            _, _, w_flip, _ = vertex_design(sig_flip)
            dk_alt = (mu_map[sigma] - mu_map[sig_flip]) / w_flip[x0.index(gammas[k])]
            assert dk == dk_alt
            slacks[k] = (gammas[k], dk)
        return u_vec, winners, slacks, mu_map, len(winners) == 1

    return {
        "ell": ell, "N": N, "endpoints": endpoints_f, "T0": t0_f, "M0": m0_f,
        "closed_gaps": closed_gaps_f, "X0": x0, "D0": d0_f, "Q0": q0_f,
        "R0": r0_f, "R0p": r0p_f, "T0p": t0p_f, "signs": signs, "gaps": gaps,
        "vertex_design": vertex_design, "lambda_v": lambda_v, "predict": predict,
    }


def solve_perturbed_chebyshev(data, v_f, eps_d, sigma_guess=None):
    """80-digit Newton solve of T_{N,eps} on E(eps), checking feasibility on a
    40-subinterval grid per band plus closed-gap second derivatives."""
    N = data["N"]
    ell = data["ell"]
    x0 = data["X0"]
    ep_f = data["endpoints"]
    cg_f = data["closed_gaps"]
    t0_d = [frac_to_dec(c) for c in data["T0"]]
    m0_d = frac_to_dec(data["M0"])
    signs = data["signs"]
    ep_eps = [frac_to_dec(e) + eps_d * frac_to_dec(vj) for e, vj in zip(ep_f, v_f)]
    candidates = [sigma_guess] if sigma_guess is not None else [
        tuple((bits >> k) & 1 for k in range(ell - 1)) for bits in range(1 << (ell - 1))
    ]
    for sigma in candidates:
        gammas = [data["gaps"][k][sigma[k]] for k in range(ell - 1)]
        active_ep = [(ep_eps[j], Decimal(signs[x0.index(e)]))
                     for j, e in enumerate(ep_f) if e not in gammas]
        c_init = [(frac_to_dec(c), Decimal(signs[x0.index(c)])) for c in cg_f]
        n_c = len(c_init)
        vec = list(t0_d[:-1]) + [m0_d] + [ci[0] for ci in c_init]
        ok = True
        for _ in range(30):
            poly = vec[:N] + [Z1]
            dp = dpoly_deriv(poly)
            dpp = dpoly_deriv(dp)
            m_val = vec[N]
            cs = vec[N + 1:]
            res = []
            jac = []
            for e_val, s_val in active_ep:
                res.append(dpoly_eval(poly, e_val) - s_val * m_val)
                jac.append([Z1 if d == 0 else e_val ** d for d in range(N)] + [-s_val] + [Z0] * n_c)
            for r, (_, s_val) in enumerate(c_init):
                cr = cs[r]
                res.append(dpoly_eval(poly, cr) - s_val * m_val)
                row1 = [Z1 if d == 0 else cr ** d for d in range(N)] + [-s_val] + [Z0] * n_c
                row1[N + 1 + r] = dpoly_eval(dp, cr)
                jac.append(row1)
                res.append(dpoly_eval(dp, cr))
                row2 = [Z0 if d == 0 else (Z1 if d == 1 else Decimal(d) * (cr ** (d - 1)))
                        for d in range(N)] + [Z0] + [Z0] * n_c
                row2[N + 1 + r] = dpoly_eval(dpp, cr)
                jac.append(row2)
            if max(abs(rv) for rv in res) < Decimal("1e-65"):
                break
            try:
                step = d_solve(jac, [-rv for rv in res])
            except ValueError:
                ok = False
                break
            vec = [a + b for a, b in zip(vec, step)]
        if not ok or max(abs(rv) for rv in res) > Decimal("1e-55"):
            continue
        poly = vec[:N] + [Z1]
        dpp = dpoly_deriv(dpoly_deriv(poly))
        m_val = vec[N]
        cs = vec[N + 1:]
        feasible = True
        for r, (_, s_val) in enumerate(c_init):
            if s_val * dpoly_eval(dpp, cs[r]) >= 0:
                feasible = False
        dropped_slacks = {}
        for k in range(ell - 1):
            g = gammas[k]
            eg = ep_eps[ep_f.index(g)]
            sg = Decimal(signs[x0.index(g)])
            sl = m_val - sg * dpoly_eval(poly, eg)
            if sl <= 0:
                feasible = False
            dropped_slacks[k] = (g, sl)
        for m in range(ell):
            a, b = ep_eps[2 * m], ep_eps[2 * m + 1]
            if a >= b:
                feasible = False
                break
            for i in range(41):
                pt = a + (b - a) * Decimal(i) / Decimal(40)
                if abs(dpoly_eval(poly, pt)) > m_val + Decimal("1e-55"):
                    feasible = False
                    break
        if feasible:
            supp_pts = [e_val for e_val, _ in active_ep] + list(cs)
            supp_sgn = [s_val for _, s_val in active_ep] + [s_val for _, s_val in c_init]
            order = sorted(range(N + 1), key=lambda idx: supp_pts[idx])
            supp_pts = [supp_pts[i] for i in order]
            supp_sgn = [supp_sgn[i] for i in order]
            for i in range(N):
                assert supp_sgn[i] == -supp_sgn[i + 1]
            rp = dpoly_deriv(dpoly_from_roots(supp_pts))
            w_s = [m_val / abs(dpoly_eval(rp, pt)) for pt in supp_pts]
            assert abs(sum(w_s) - Z1) < Decimal("1e-55")
            return sigma, poly, m_val, dropped_slacks, supp_pts, w_s
    return None


def var_linf_dec(pts, weights, N):
    p = N + 1
    mat = [[Z0] * p for _ in range(p)]
    for x, wt in zip(pts, weights):
        pows = [Z1]
        for _ in range(2 * N):
            pows.append(pows[-1] * x)
        for i in range(p):
            for j in range(p):
                mat[i][j] += wt * pows[i + j]
    rhs = [Z0] * N + [Z1]
    return d_solve(mat, rhs)[N]


def lagrange_weights(supp):
    rp = dpoly_deriv(dpoly_from_roots(supp))
    inv_vals = [Z1 / abs(dpoly_eval(rp, x)) for x in supp]
    tot = sum(inv_vals)
    return [v / tot for v in inv_vals]


# =====================================================================
# Main verification suites
# =====================================================================

def run_all():
    print("=================================================================")
    print("NEAR-TORSION SENSITIVITY, DUAL-SLACK, AND CONDITIONING CHECKS")
    print("=================================================================")
    print()

    # -----------------------------------------------------------------
    # SUITE 1: E_0 = [-1, 0] U [1, 2], N = 2 (and large-N limit N=2..12)
    # -----------------------------------------------------------------
    print("=== SUITE 1: E_0 = [-1, 0] U [1, 2], N = 2 & large-N limit ===")
    ep1 = [Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
    t2 = [Fraction(-1), Fraction(-1), Fraction(1)]
    d1 = build_torsion_data(ep1, t2, Fraction(1), [])
    _, _, w0_1, _ = d1["vertex_design"]((0,))
    _, _, w1_1, _ = d1["vertex_design"]((1,))
    tv1 = tv_dist_frac(w0_1, w1_1)
    assert w0_1 == [Fraction(1, 6), Fraction(0), Fraction(1, 2), Fraction(1, 3)]
    assert w1_1 == [Fraction(1, 3), Fraction(1, 2), Fraction(0), Fraction(1, 6)]
    assert tv1 == Fraction(2, 3)
    print(f"1a. w^(0)={[str(x) for x in w0_1]}, w^(1)={[str(x) for x in w1_1]}, TV={tv1}")
    for lbl, v in [("v=(0,0,0,1)", [0, 0, 0, 1]),
                   ("v=(0,0,0,-1)", [0, 0, 0, -1]),
                   ("v=(1,-2,3,5)", [1, -2, 3, 5])]:
        vf = [Fraction(z) for z in v]
        _, winners, slacks, mu_map, uniq = d1["predict"](vf)
        assert uniq
        win = winners[0]
        g_pt, sl_pred = slacks[0]
        res = solve_perturbed_chebyshev(d1, vf, Decimal("1e-7"))
        assert res is not None and res[0] == win
        sl_obs = res[3][0][1] / Decimal("1e-7")
        mu_obs = (res[2] - Z1) / Decimal("1e-7")
        assert abs(sl_obs - frac_to_dec(sl_pred)) < Decimal("1e-5")
        assert abs(mu_obs - frac_to_dec(mu_map[win])) < Decimal("1e-5")
        print(f"    {lbl}: win={win} (drop {g_pt}), mu={mu_map[win]} (obs {float(mu_obs):.7f}), "
              f"slope={sl_pred} (obs {float(sl_obs):.7f})")
    verify_harmonic_jacobian("Suite 1 N=2", [frac_to_dec(e) for e in ep1],
                             [frac_to_dec(c) for c in t2], Z1, [Z1])

    # 1b. Large-N TV jump limit on [-1, 0] U [1, 2] for N = 2, 4, 6, 8, 10, 12
    ep1_d = [Decimal(-1), Z0, Z1, Z2]
    lim_tv = interval_moments(ep1_d, 0, 1, 0)[0] / PI80
    print(f"1b. Large-N TV limit (G/pi) int_B1 |D0|^(-1/2) = {float(lim_tv):.10f}")
    for k in range(1, 7):
        n_k = 2 * k
        c_gaps = []
        for j in range(1, k):
            cos_v = dec_cos(Decimal(j) * PI80 / Decimal(k))
            disc = (Decimal(5) / Z4 + cos_v).sqrt()
            c_gaps.append(Decimal("0.5") - disc)
            c_gaps.append(Decimal("0.5") + disc)
        xk = sorted(ep1_d + c_gaps)
        rpk = dpoly_deriv(dpoly_from_roots(xk))
        mk = Z1 / Decimal(1 << (k - 1))
        tv_k = mk * sum(Z1 / abs(dpoly_eval(rpk, x)) for x in xk if x <= Z0)
        print(f"    N={n_k:2d}: ||xi^(1)-xi^(0)||_TV = {float(tv_k):.10f}  (diff = {float(tv_k - lim_tv):+.3e})")
    print()

    # -----------------------------------------------------------------
    # SUITE 2: E_0 = [0, 1] U [4, 9], N = 3 (exact F_3 gradient & tangency)
    # -----------------------------------------------------------------
    print("=== SUITE 2: E_0 = [0, 1] U [4, 9], N = 3 ===")
    ep2 = [Fraction(0), Fraction(1), Fraction(4), Fraction(9)]
    t3 = [Fraction(-18), Fraction(49), Fraction(-14), Fraction(1)]
    d2 = build_torsion_data(ep2, t3, Fraction(18), [Fraction(7)])
    _, _, w0_2, _ = d2["vertex_design"]((0,))
    _, _, w1_2, _ = d2["vertex_design"]((1,))
    tv2 = tv_dist_frac(w0_2, w1_2)
    assert tv2 == Fraction(33, 56)
    print(f"2a. w^(0)={[str(x) for x in w0_2]}, w^(1)={[str(x) for x in w1_2]}, TV={tv2}")
    for lbl, v in [("v=(0,0,0,1)", [0, 0, 0, 1]),
                   ("v=(0,0,0,-1)", [0, 0, 0, -1]),
                   ("v=(0,1,-1,0)", [0, 1, -1, 0]),
                   ("v=(1,-1,2,3)", [1, -1, 2, 3])]:
        vf = [Fraction(z) for z in v]
        _, winners, slacks, mu_map, uniq = d2["predict"](vf)
        assert uniq
        win = winners[0]
        g_pt, sl_pred = slacks[0]
        res = solve_perturbed_chebyshev(d2, vf, Decimal("1e-7"))
        assert res is not None and res[0] == win
        sl_obs = res[3][0][1] / Decimal("1e-7")
        mu_obs = (res[2] - Decimal(18)) / Decimal("1e-7")
        assert abs(sl_obs - frac_to_dec(sl_pred)) < Decimal("1e-3")
        assert abs(mu_obs - frac_to_dec(mu_map[win])) < Decimal("1e-3")
        print(f"    {lbl}: win={win} (drop {g_pt}), mu={mu_map[win]}, slope={sl_pred} (obs {float(sl_obs):.7f})")
    assert d2["predict"]([Fraction(z) for z in [0, 0, 0, 1]])[2][0][1] == Fraction(8)
    assert d2["predict"]([Fraction(z) for z in [0, 0, 0, -1]])[2][0][1] == Fraction(10)

    # Exact F_3 = 1/(S+G) + 1/(S-G) - 1/(L2-L1); S+G = -e1-e2+e3+e4, S-G = -e1+e2-e3+e4, L2-L1 = e1-e2-e3+e4
    sg_p3, sg_m3, l21_3 = Fraction(12), Fraction(6), Fraction(4)
    grad_f3 = [
        Fraction(1, sg_p3**2) + Fraction(1, sg_m3**2) + Fraction(1, l21_3**2),
        Fraction(1, sg_p3**2) - Fraction(1, sg_m3**2) - Fraction(1, l21_3**2),
        -Fraction(1, sg_p3**2) + Fraction(1, sg_m3**2) - Fraction(1, l21_3**2),
        -Fraction(1, sg_p3**2) - Fraction(1, sg_m3**2) + Fraction(1, l21_3**2),
    ]
    lam3 = [Fraction(7), Fraction(-6), Fraction(-3), Fraction(2)]
    ratios3 = [g / lc for g, lc in zip(grad_f3, lam3)]
    assert len(set(ratios3)) == 1 and ratios3[0] == Fraction(1, 72)
    print(f"2b. Exact grad(F3)={[str(x) for x in grad_f3]}, grad(F3)/Lambda_v(1)={ratios3[0]}")

    # Poncelet rotation cross-check: L1=1, G=3, L2=5, S=9 -> R=9/4, d=3/4, r=1
    om2, _, _, _ = verify_harmonic_jacobian(
        "Suite 2 N=3", [frac_to_dec(e) for e in ep2],
        [frac_to_dec(c) for c in t3], Decimal(18), [Decimal(-7), Z1])
    rad_o, dist_c, rad_i = Decimal(9) / Z4, Decimal(3) / Z4, Z1
    phi = dec_acos((dist_c + rad_i) / rad_o)

    def poncelet_int(upper):
        hp = upper / Z2
        acc = Z0
        for u, w in zip(GL_X, GL_W):
            th = hp * (u + Z1)
            val = rad_o * rad_o + dist_c * dist_c - rad_i * rad_i - Z2 * rad_o * dist_c * dec_cos(th)
            acc += hp * w / val.sqrt()
        return acc

    rho2 = poncelet_int(phi) / poncelet_int(PI80)
    assert abs(om2[0] - rho2) < Decimal("1e-50") and abs(om2[0] - Z1 / Z3) < Decimal("1e-55")
    print(f"    Poncelet cross-check: |omega_1 - rho|={float(abs(om2[0]-rho2)):.2e}, |omega_1 - 1/3|={float(abs(om2[0]-Z1/Z3)):.2e}")

    # 2c. Exact 2nd-order IFT and 80-digit solve for quadratic tangency E(eps) = [0,1+eps] U [4,9+3eps]
    t0p = fpoly_deriv(t3)
    t0pp = fpoly_deriv(t0p)
    a0_mat = [[Fraction(1), Fraction(x), Fraction(x * x), Fraction(s)]
              for x, s in [(0, 1), (4, -1), (7, 1), (9, -1)]]
    sol1_0 = f_solve(a0_mat, [Fraction(0), Fraction(0), Fraction(0), -3 * fpoly_eval(t0p, Fraction(9))])
    p1_0, mu1_0 = sol1_0[:3], sol1_0[3]
    c1_0 = -fpoly_eval(fpoly_deriv(p1_0), Fraction(7)) / fpoly_eval(t0pp, Fraction(7))
    sol2_0 = f_solve(a0_mat, [
        Fraction(0),
        Fraction(0),
        -(c1_0 * fpoly_eval(fpoly_deriv(p1_0), Fraction(7)) + Fraction(1, 2) * c1_0**2 * fpoly_eval(t0pp, Fraction(7))),
        -(3 * fpoly_eval(fpoly_deriv(p1_0), Fraction(9)) + Fraction(9, 2) * fpoly_eval(t0pp, Fraction(9))),
    ])
    p2_0, mu2_0 = sol2_0[:3], sol2_0[3]
    sl2_0 = mu2_0 - (fpoly_eval(p2_0, Fraction(1)) + fpoly_eval(fpoly_deriv(p1_0), Fraction(1))
                     + Fraction(1, 2) * fpoly_eval(t0pp, Fraction(1)))
    assert mu1_0 == 24 and c1_0 == 2 and mu2_0 == 9 and sl2_0 == 4

    a1_mat = [[Fraction(1), Fraction(x), Fraction(x * x), Fraction(s)]
              for x, s in [(0, 1), (1, -1), (7, 1), (9, -1)]]
    sol1_1 = f_solve(a1_mat, [Fraction(0), -fpoly_eval(t0p, Fraction(1)), Fraction(0), -3 * fpoly_eval(t0p, Fraction(9))])
    p1_1, mu1_1 = sol1_1[:3], sol1_1[3]
    c1_1 = -fpoly_eval(fpoly_deriv(p1_1), Fraction(7)) / fpoly_eval(t0pp, Fraction(7))
    sol2_1 = f_solve(a1_mat, [
        Fraction(0),
        -(fpoly_eval(fpoly_deriv(p1_1), Fraction(1)) + Fraction(1, 2) * fpoly_eval(t0pp, Fraction(1))),
        -(c1_1 * fpoly_eval(fpoly_deriv(p1_1), Fraction(7)) + Fraction(1, 2) * c1_1**2 * fpoly_eval(t0pp, Fraction(7))),
        -(3 * fpoly_eval(fpoly_deriv(p1_1), Fraction(9)) + Fraction(9, 2) * fpoly_eval(t0pp, Fraction(9))),
    ])
    p2_1, mu2_1 = sol2_1[:3], sol2_1[3]
    sl2_1 = mu2_1 - fpoly_eval(p2_1, Fraction(4))
    assert mu1_1 == 24 and mu2_1 == Fraction(15, 2) and sl2_1 == -5
    print(f"2c. Tangency exact 2nd-order: S_(0) gives mu1={mu1_0}, c1={c1_0}, mu2={mu2_0}, slack2={sl2_0}; "
          f"S_(1) gives mu2={mu2_1}, slack2={sl2_1} < 0")
    v_tan = [Fraction(0), Fraction(1), Fraction(0), Fraction(3)]
    for es in ["1e-6", "-1e-6"]:
        ed = Decimal(es)
        res = solve_perturbed_chebyshev(d2, v_tan, ed)
        assert res is not None and res[0] == (0,)
        ratio = res[3][0][1] / (ed * ed)
        assert abs(ratio - Z4) < Decimal("1e-4")
        print(f"    eps={es:>5}: win={res[0]} (drop {res[3][0][0]}), slack/eps^2={float(ratio):.10f}")
    print()

    # -----------------------------------------------------------------
    # SUITE 3: E_0 = [1, 4] U [9, 36], N = 4 (exact F_4 gradient)
    # -----------------------------------------------------------------
    print("=== SUITE 3: E_0 = [1, 4] U [9, 36], N = 4 ===")
    ep3 = [Fraction(1), Fraction(4), Fraction(9), Fraction(36)]
    t4 = [Fraction(23796), Fraction(-14725), Fraction(1803), Fraction(-75), Fraction(1)]
    d3 = build_torsion_data(ep3, t4, Fraction(10800), [Fraction(19), Fraction(31)])
    _, _, w0_3, _ = d3["vertex_design"]((0,))
    _, _, w1_3, _ = d3["vertex_design"]((1,))
    tv3 = tv_dist_frac(w0_3, w1_3)
    assert tv3 == Fraction(25, 63)
    print(f"3a. TV jump = {tv3} (= {float(tv3):.8f})")
    for lbl, v, exp_sl in [("v=(0,0,0,1)", [0, 0, 0, 1], Fraction(765)),
                           ("v=(0,0,0,-1)", [0, 0, 0, -1], Fraction(935))]:
        vf = [Fraction(z) for z in v]
        _, winners, slacks, mu_map, uniq = d3["predict"](vf)
        assert uniq and slacks[0][1] == exp_sl
        res = solve_perturbed_chebyshev(d3, vf, Decimal("1e-7"))
        assert res is not None and res[0] == winners[0]
        sl_obs = res[3][0][1] / Decimal("1e-7")
        assert abs(sl_obs - frac_to_dec(exp_sl)) < Decimal("1e-1")
        print(f"    {lbl}: win={winners[0]} (drop {slacks[0][0]}), slope={exp_sl} (obs {float(sl_obs):.5f})")
    sg_p4, sg_m4, l21_4 = Fraction(40), Fraction(30), Fraction(24)
    grad_f4 = [
        Fraction(2, sg_p4**3) + Fraction(2, sg_m4**3) + Fraction(2, l21_4**3),
        Fraction(2, sg_p4**3) - Fraction(2, sg_m4**3) - Fraction(2, l21_4**3),
        Fraction(-2, sg_p4**3) + Fraction(2, sg_m4**3) - Fraction(2, l21_4**3),
        Fraction(-2, sg_p4**3) - Fraction(2, sg_m4**3) + Fraction(2, l21_4**3),
    ]
    lam4 = [Fraction(540), Fraction(-405), Fraction(-220), Fraction(85)]
    ratios4 = [g / lc for g, lc in zip(grad_f4, lam4)]
    assert len(set(ratios4)) == 1 and ratios4[0] == Fraction(1, 2160000)
    print(f"3b. Exact grad(F4)={[str(x) for x in grad_f4]}, grad(F4)/Lambda_v(1)={ratios4[0]}")
    verify_harmonic_jacobian("Suite 3 N=4", [frac_to_dec(e) for e in ep3],
                             [frac_to_dec(c) for c in t4], Decimal(10800),
                             [Decimal(19 * 31), Decimal(-50), Z1])
    print()

    # -----------------------------------------------------------------
    # SUITE 4: E_0 = [-3, -2] U [-1, 1] U [2, 3], N = 3 (kite, rays, 0-2-1, curved 1D edge)
    # -----------------------------------------------------------------
    print("=== SUITE 4: E_0 = [-3, -2] U [-1, 1] U [2, 3], N = 3 ===")
    ep4 = [Fraction(-3), Fraction(-2), Fraction(-1), Fraction(1), Fraction(2), Fraction(3)]
    t3_sym = [Fraction(0), Fraction(-7), Fraction(0), Fraction(1)]
    d4 = build_torsion_data(ep4, t3_sym, Fraction(6), [])
    print("4a. Design-square vertices and Vieta kite coordinates (a0, a1) = (g1*g2, -(g1+g2)):")
    vieta = []
    for sigma in [(0, 0), (1, 0), (1, 1), (0, 1)]:
        gammas, _, ws, _ = d4["vertex_design"](sigma)
        a_pt = (int(gammas[0] * gammas[1]), -int(gammas[0] + gammas[1]))
        vieta.append(a_pt)
        print(f"    sigma={sigma}, gamma={[int(g) for g in gammas]}, Vieta={a_pt}, w={[str(x) for x in ws]}")
    assert vieta == [(-2, 1), (-1, 0), (-2, -1), (-4, 0)]

    # Chambers, rays, and all 8 sectors of N(P) ^ (-N(P))
    rays = {"(1,0)": (-1, 2), "(1,1)": (1, -1), "(2,0)": (1, 1), "(2,1)": (-1, -2)}

    def classify_u(u0, u1):
        def det(a, b):
            return a[0] * b[1] - a[1] * b[0]
        u = (u0, u1)
        cones = {
            (0, 0): (rays["(2,0)"], rays["(1,0)"]),
            (1, 0): (rays["(1,1)"], rays["(2,0)"]),
            (1, 1): (rays["(2,1)"], rays["(1,1)"]),
            (0, 1): (rays["(1,0)"], rays["(2,1)"]),
        }
        hits = [s for s, (a, b) in cones.items() if det(a, u) > 0 and det(u, b) > 0]
        return hits[0] if len(hits) == 1 else hits

    sector_pairs = set()
    for deg in range(360):
        th = math.radians(deg)
        sp = classify_u(math.cos(th), math.sin(th))
        sn = classify_u(-math.cos(th), -math.sin(th))
        if isinstance(sp, tuple) and isinstance(sn, tuple):
            sector_pairs.add(tuple(sorted([sp, sn])))
    assert sector_pairs == {((0, 0), (0, 1)), ((0, 0), (1, 1)), ((0, 1), (1, 0)), ((0, 1), (1, 1))}
    print(f"4b. Unordered two-sided jump pairs: {sorted(sector_pairs)}")
    # Confirm -K_(1,0) strictly inside int K_(0,1)
    for r_key in ("(1,1)", "(2,0)"):
        neg_r = (-rays[r_key][0], -rays[r_key][1])
        assert classify_u(neg_r[0], neg_r[1]) == (0, 1)
    print("    Confirmed: both extreme rays of -K_(1,0) lie strictly inside int K_(0,1) (no (1,0)<->(1,1) jump)")

    for cname, v_int, exp_s in [
        ("K_(0,0)", [0, 0, 0, 0, 0, 1], (0, 0)),
        ("K_(1,0)", [0, 0, 1, -1, 0, 0], (1, 0)),
        ("K_(1,1)", [-1, 0, 0, 0, 0, 0], (1, 1)),
        ("K_(0,1)", [0, 0, -1, 1, 0, 0], (0, 1)),
    ]:
        vf = [Fraction(x) for x in v_int]
        u_vec, winners, slacks, _, uniq = d4["predict"](vf)
        assert uniq and winners[0] == exp_s
        res = solve_perturbed_chebyshev(d4, vf, Decimal("1e-6"))
        assert res is not None and res[0] == exp_s
        for k in range(2):
            assert abs(res[3][k][1] / Decimal("1e-6") - frac_to_dec(slacks[k][1])) < Decimal("1e-3")
        print(f"    {cname}: v={v_int}, u={[int(x) for x in u_vec]} -> {res[0]}, slacks={[str(slacks[k][1]) for k in range(2)]}")

    # Adjacent jump (0,0) <-> (0,1) and 0-2-1 transition
    v_adj = [Fraction(x) for x in [0, 0, 1, -1, -1, 1]]
    rp_a = solve_perturbed_chebyshev(d4, v_adj, Decimal("1e-6"))
    rn_a = solve_perturbed_chebyshev(d4, v_adj, Decimal("-1e-6"))
    assert rp_a[0] == (0, 0) and rn_a[0] == (0, 1)
    print(f"4c. Adjacent jump v=[0,0,1,-1,-1,1] (u=[4,5]): eps>0 -> {rp_a[0]}, eps<0 -> {rn_a[0]}")

    v_021 = [Fraction(x) for x in [0, 0, 0, 0, -1, 0]]
    u_021, w_021, sl_021, _, uniq_021 = d4["predict"](v_021)
    assert uniq_021 and w_021 == [(0, 0)]
    rp_021 = solve_perturbed_chebyshev(d4, v_021, Decimal("1e-5"))
    assert rp_021[0] == (0, 0)
    sl_tneg = fpoly_eval(t3_sym, Fraction(21, 10)) + Fraction(6)
    assert sl_tneg > 0
    print(f"    0-2-1 transition v=[0,0,0,0,-1,0] (u={[int(x) for x in u_021]}): "
          f"t>0 -> (0,0) slacks={[str(sl_021[k][1]) for k in range(2)]}*t; t=-0.1 -> slack(2.1)={sl_tneg}")

    # Linear codim-1 ray v=(0,0,1,0,0,1), u=(2,2)
    v_lin = [Fraction(x) for x in [0, 0, 1, 0, 0, 1]]
    rw = solve_perturbed_chebyshev(d4, v_lin, Decimal("1e-5"))
    assert rw[0] == (1, 0)
    s_m1 = rw[3][0][1] / Decimal("1e-10")
    s_p1 = rw[3][1][1] / Decimal("1e-5")
    assert abs(s_m1 - Z2) < Decimal("1e-3") and abs(s_p1 - Decimal(8)) < Decimal("1e-3")
    print(f"4d. Linear wall ray v=[0,0,1,0,0,1] (eps=1e-5): win={rw[0]}, sl(-1+eps)/eps^2={float(s_m1):.6f}, sl(1)/eps={float(s_p1):.6f}")

    # Exact rational curved 1D-edge family E(eps) = [-3,-2] U [-1+eps,1] U [2, 3 + 2e/(2-e)]
    # Pinning gamma_2 = t(eps) = 1 + (4e - e^2)/(2 - e) in (1, 2)
    e_crit = (Decimal(5) - Decimal(17).sqrt()) / Z2
    for ef in [Fraction(1, 100), Fraction(1, 10), Fraction(3, 10), Fraction(43, 100)]:
        ed = frac_to_dec(ef)
        assert ed < e_crit
        gf = 2 * ef / (2 - ef)
        tf = 1 + (4 * ef - ef * ef) / (2 - ef)
        assert 1 < tf < 2
        p_plus = fpoly_from_roots([Fraction(-2), -1 + ef, 3 + gf])
        p_minus = fpoly_from_roots([Fraction(-3), Fraction(2), tf])
        diff_p = fpoly_sub(p_minus, p_plus)
        assert len(diff_p) == 1
        mf = diff_p[0] / 2
        t_cur = [(a + b) / 2 for a, b in zip(p_plus, p_minus)]
        assert mf == (12 + 2 * ef - 2 * ef * ef) / (2 - ef)
        assert fpoly_eval(t_cur, Fraction(1)) + mf == (16 * ef - 4 * ef * ef) / (2 - ef) > 0
        assert mf - fpoly_eval(t_cur, Fraction(1)) == 12
        # Gap critical-point check for cubic t_cur
        a2, a1 = frac_to_dec(t_cur[2]), frac_to_dec(t_cur[1])
        disc = (a2 * a2 - Z3 * a1).sqrt()
        cp1 = (-a2 - disc) / Z3
        cp2 = (-a2 + disc) / Z3
        md = frac_to_dec(mf)
        t_cur_d = [frac_to_dec(c) for c in t_cur]
        assert Decimal(-2) < cp1 < Decimal(-1) + ed and frac_to_dec(tf) < cp2 < Z2
        assert dpoly_eval(t_cur_d, cp1) > md and dpoly_eval(t_cur_d, cp2) < -md
    print(f"    Curved 1D-edge family (edge [-2,-1+eps] x {{t(eps)}}): exact & gap-extrema verified "
          f"for eps in {{0.01, 0.1, 0.3, 0.43}} (< {float(e_crit):.6f})")

    # Harmonic-measure Jacobian, wall-ray angles, and Q1 non-orthant split
    _, _, _, j4 = verify_harmonic_jacobian(
        "Suite 4 N=3", [frac_to_dec(e) for e in ep4],
        [frac_to_dec(c) for c in t3_sym], Decimal(6), [Z1])
    print("4e. Wall rays in (d(tomega_1), d(tomega_2)):")
    for lbl, mv in [("r_{1,0} (b1=-2 inward)", [0, -1, 0, 0, 0, 0]),
                    ("r_{1,1} (a2=-1 inward)", [0, 0, 1, 0, 0, 0]),
                    ("r_{2,0} (b2=+1 inward)", [0, 0, 0, -1, 0, 0]),
                    ("r_{2,1} (a3=+2 inward)", [0, 0, 0, 0, 1, 0])]:
        dt = [sum(j4[k][j] * Decimal(mv[j]) for j in range(6)) for k in range(2)]
        ang = math.degrees(math.atan2(float(dt[1]), float(dt[0])))
        print(f"      {lbl}: ({float(dt[0]):+.6f}, {float(dt[1]):+.6f}) [{ang:+.2f} deg]")
    q1_hits = set()
    for lbl, mv in [("v=(0,0,0,0,0,-1)", [0, 0, 0, 0, 0, -1]),
                    ("v=(0,0,-1,1,10,0)", [0, 0, -1, 1, 10, 0])]:
        dt = [sum(j4[k][j] * Decimal(mv[j]) for j in range(6)) for k in range(2)]
        assert dt[0] > 0 and dt[1] > 0
        _, winners, _, _, uniq = d4["predict"]([Fraction(x) for x in mv])
        assert uniq
        q1_hits.add(winners[0])
        print(f"    Q1 split {lbl}: d(tomega)=({float(dt[0]):+.5f}, {float(dt[1]):+.5f}) -> {winners[0]}")
    assert q1_hits == {(1, 1), (0, 1)}
    print()

    # -----------------------------------------------------------------
    # SUITE 5: E_0 = [-5, -4] U [-3, 3] U [4, 5], N = 4 & asymmetric ell=3
    # -----------------------------------------------------------------
    print("=== SUITE 5: E_0 = [-5, -4] U [-3, 3] U [4, 5], N = 4 & asymmetric ell=3 ===")
    ep5 = [Fraction(-5), Fraction(-4), Fraction(-3), Fraction(3), Fraction(4), Fraction(5)]
    t4_sym = [Fraction(72), Fraction(0), Fraction(-25), Fraction(0), Fraction(1)]
    d5 = build_torsion_data(ep5, t4_sym, Fraction(72), [Fraction(0)])
    for cname, v_int, exp_s in [
        ("K_(0,0)", [0, 0, 0, 0, 0, 1], (0, 0)),
        ("K_(1,0)", [-1, 0, 0, 0, 0, 1], (1, 0)),
        ("K_(1,1)", [-1, 0, 0, 0, 0, 0], (1, 1)),
        ("K_(0,1)", [1, 0, 0, 0, 0, -1], (0, 1)),
    ]:
        vf = [Fraction(x) for x in v_int]
        u_vec, winners, slacks, mu_map, uniq = d5["predict"](vf)
        assert uniq and winners[0] == exp_s
        res = solve_perturbed_chebyshev(d5, vf, Decimal("1e-6"))
        assert res is not None and res[0] == exp_s
        for k in range(2):
            assert abs(res[3][k][1] / Decimal("1e-6") - frac_to_dec(slacks[k][1])) < Decimal("1e-2")
        print(f"    {cname}: v={v_int}, mu={mu_map[exp_s]}, slacks={[str(slacks[k][1]) for k in range(2)]}")
    verify_harmonic_jacobian("Suite 5 N=4", [frac_to_dec(e) for e in ep5],
                             [frac_to_dec(c) for c in t4_sym], Decimal(72), [Z0, Z1])

    # Asymmetric ell=3, N=3: T0(x) = x^3 - 10x + 2, M0 = 5, Q0 = 1
    t_asym = [Z2, Decimal(-10), Z0, Z1]
    m_asym = Decimal(5)
    ep_asym = sorted(find_real_roots([t_asym[0] - m_asym] + t_asym[1:], Decimal(-5), Decimal(5))
                     + find_real_roots([t_asym[0] + m_asym] + t_asym[1:], Decimal(-5), Decimal(5)))
    assert len(ep_asym) == 6
    verify_harmonic_jacobian("Asymmetric ell=3 T=x^3-10x+2, M=5", ep_asym, t_asym, m_asym, [Z1],
                             tol=Decimal("1e-44"))
    print()

    # -----------------------------------------------------------------
    # SUITE 6: k^2 Chebyshev magnification (ell=2 and ell=3!)
    # -----------------------------------------------------------------
    print("=== SUITE 6: k^2 magnification (all ell >= 2 and all sigma*) ===")
    # 6a. ell=2, m=2, k=2 and k=3 on [-1, 0] U [1, 2+eps]
    ek = Fraction(1, 10000)
    m2e = 1 + ek
    u_drop = Fraction(-1) / m2e
    rel2 = (m2e - 1) / m2e
    rel4 = 1 - (2 * u_drop * u_drop - 1)
    rel6 = 1 + (4 * u_drop**3 - 3 * u_drop)
    assert abs(float(rel4 / rel2) - 4.0) < 1e-3 and abs(float(rel6 / rel2) - 9.0) < 2e-3
    print(f"    ell=2, m=2, k=2 (eps=1e-4): rel4/rel2 = {float(rel4/rel2):.8f} (-> 4)")
    print(f"    ell=2, m=2, k=3 (eps=1e-4): rel6/rel2 = {float(rel6/rel2):.8f} (-> 9)")
    # 6b. ell=3, m=3, k=2, sigma*=(1,0) on [-3,-2] U [-1+eps,1-eps] U [2,3] (B2 has 0 active points!)
    t3_drop = (1 - ek)**3 - 7 * (1 - ek)
    rel_m3 = (6 + t3_drop) / 6
    t6_drop = t3_drop**2 - 18
    rel_m6 = (18 - t6_drop) / 18
    assert t6_drop < 18 and abs(float(rel_m6 / rel_m3) - 4.0) < 1e-3
    print(f"    ell=3, m=3, k=2, sigma=(1,0) (B2 empty): rel6/rel3 = {float(rel_m6/rel_m3):.8f} (-> 4)")
    print()

    # -----------------------------------------------------------------
    # SUITE 7: Conditioning, three-regime dropped mass, LP, chi^2, continuous TV
    # -----------------------------------------------------------------
    print("=== SUITE 7: Conditioning, three-regime mass, LP, chi^2, continuous TV ===")
    # 7a. Exact mixture sandwich and chi^2 curvature on [-1,0] U [1, 2+eps], N=2
    ed_c = Decimal("1e-4")
    md_c = Z1 + ed_c
    vs_c = Z1 / (md_c * md_c)
    x_e = [Decimal(-1), Z0, Z1, Z2 + ed_c]
    ws_raw = [Z1 / (Z2 * (Z3 + ed_c)), Z0, Z1 / (Z2 * (Z1 + ed_c)), Z1 / ((Z1 + ed_c) * (Z3 + ed_c))]
    ws_c = [v / sum(ws_raw) for v in ws_raw]
    w1_raw = [Z1 / (Z3 + ed_c), Z1 / (Z2 + ed_c), Z0, Z1 / ((Z2 + ed_c) * (Z3 + ed_c))]
    w1_c = [v / sum(w1_raw) for v in w1_raw]
    assert abs(var_linf_dec(x_e, ws_c, 2) - vs_c) < Decimal("1e-65")
    for lam_s in ["0.01", "0.1", "0.5", "1.0"]:
        lam = Decimal(lam_s)
        wl = [(Z1 - lam) * a + lam * b for a, b in zip(ws_c, w1_c)]
        d_obs = var_linf_dec(x_e, wl, 2) / vs_c - Z1
        d_lin = lam * ed_c
        assert abs(d_obs / d_lin - Z1) < Decimal("1e-3")
        print(f"    sandwich eps=1e-4, lam={lam_s:>4}: delta_obs/(lam*eps)={float(d_obs/d_lin):.8f}")
    u_perp = [Z1, Z0, -Z2, Z1]
    chi2_coeff = sum(u_perp[i]**2 / ws_c[i] for i in [0, 2, 3])
    t_step = Decimal("1e-5")
    d_chi2 = var_linf_dec(x_e, [ws_c[i] + t_step * u_perp[i] for i in range(4)], 2) / vs_c - Z1
    assert abs(d_chi2 / (chi2_coeff * t_step * t_step) - Z1) < Decimal("1e-3")
    print(f"    chi^2 check (u=(1,0,-2,1), t=1e-5): ratio={float(d_chi2/(chi2_coeff*t_step*t_step)):.8f}")

    # 7b. Three-regime dropped-endpoint mass at eps=1e-8 on [-1,0] U [1, 2+eps]
    e_tiny = Decimal("1e-8")
    vs_tiny = Z1 / ((Z1 + e_tiny) ** 2)
    pts_1 = [Decimal(-1), Z0, Z2 + e_tiny]
    for delta_s, w0_val in [("1e-2", "0.54"), ("10", "0.97")]:
        w0 = Decimal(w0_val)
        w_try = [Z2 * (Z1 - w0) / Z3, w0, (Z1 - w0) / Z3]
        d_obs = var_linf_dec(pts_1, w_try, 2) / vs_tiny - Z1
        assert d_obs <= Decimal(delta_s) and w0 > Decimal("0.5")
        print(f"    regime(ii/iii) ell=2 (eps=1e-8, delta={delta_s:>4}): w0={w0_val}, actual delta={float(d_obs):.6f}")
    # Also check ell=3 max vertex weight W_1^* = 0.40 > w_{-2}^{(1,0)} = 0.30
    _, _, w10_4, _ = d4["vertex_design"]((1, 0))
    _, _, w11_4, _ = d4["vertex_design"]((1, 1))
    assert w10_4[1] == Fraction(3, 10) and w11_4[1] == Fraction(2, 5)
    print(f"    ell=3 regime(ii) peak weight at gamma_1=-2: w^(1,0)={w10_4[1]} < w^(1,1)={w11_4[1]} = W_1^*")

    # 7c. ell=3 two-vertex pair achieving C_TV on [-3,-2] U [-1,1] U [2,3], v=(0,0,0,0,0,1)
    _, _, w00_4, _ = d4["vertex_design"]((0, 0))
    _, _, w01_4, _ = d4["vertex_design"]((0, 1))
    vec1 = [(a - b) / Fraction(1) for a, b in zip(w10_4, w00_4)]
    vec2 = [(a - b) / Fraction(5, 2) for a, b in zip(w01_4, w00_4)]
    tv_v1 = sum(abs(z) for z in vec1) / Fraction(2)
    tv_v2 = sum(abs(z) for z in vec2) / Fraction(2)
    tv_v12 = sum(abs(a - b) for a, b in zip(vec1, vec2)) / Fraction(2)
    assert tv_v1 == Fraction(2, 5) and tv_v2 == Fraction(21, 100) and tv_v12 == Fraction(9, 20)
    e3 = Decimal("1e-5")
    d3_t = Decimal("1e-7")
    pts_a = [Decimal(-3), Decimal(-1), Z2, Z3 + e3]
    sol_a = d_solve([[Z1, x, x * x, -s] for x, s in zip(pts_a, [-Z1, Z1, -Z1, Z1])],
                    [-(x ** 3) for x in pts_a])
    m3_e = sol_a[3]
    v3s = Z1 / (m3_e * m3_e)
    x3e = [Decimal(-3), Decimal(-2), Decimal(-1), Z1, Z2, Z3 + e3]
    ws_ = lagrange_weights([-Z3, -Z1, Z2, Z3 + e3])
    ws_6 = [ws_[0], Z0, ws_[1], Z0, ws_[2], ws_[3]]
    w1_ = lagrange_weights([-Z3, -Z2, Z2, Z3 + e3])
    w1_6 = [w1_[0], w1_[1], Z0, Z0, w1_[2], w1_[3]]
    w2_ = lagrange_weights([-Z3, -Z1, Z1, Z3 + e3])
    w2_6 = [w2_[0], Z0, w2_[1], w2_[2], Z0, w2_[3]]
    a1 = (Decimal(6) * d3_t) / (Z2 * e3 * Z1) * Decimal("0.999")
    a2 = (Decimal(6) * d3_t) / (Z2 * e3 * Decimal("2.5")) * Decimal("0.999")
    p1 = [ws_6[i] + a1 * (w1_6[i] - ws_6[i]) for i in range(6)]
    p2 = [ws_6[i] + a2 * (w2_6[i] - ws_6[i]) for i in range(6)]
    dp1 = var_linf_dec(x3e, p1, 3) / v3s - Z1
    dp2 = var_linf_dec(x3e, p2, 3) / v3s - Z1
    tv_pair = sum(abs(x - y) for x, y in zip(p1, p2)) / Z2
    pred_pair = Decimal(6) * d3_t / (Z2 * e3) * frac_to_dec(tv_v12)
    assert dp1 <= d3_t and dp2 <= d3_t and abs(tv_pair / pred_pair - Z1) < Decimal("0.01")
    print(f"    ell=3 C_TV pair: ||v1||={tv_v1}, ||v2||={tv_v2}, ||v1-v2||={tv_v12}; "
          f"obs/pred={float(tv_pair/pred_pair):.6f}")

    # 7d. Continuous TV=1 witness shifting all 3 atoms on [-1, 1], N=2
    w_base = [Z1 / Z4, Z1 / Z2, Z1 / Z4]
    c_val, cp_val = Decimal("0.1"), Decimal("0.25")
    pred_coef = Z4 * c_val + Decimal("2.5") * cp_val * cp_val
    for ds in ["1e-4", "1e-6"]:
        del_d = Decimal(ds)
        pts_s = [Decimal(-1) + c_val * del_d, cp_val * del_d.sqrt(), Z1 - c_val * del_d]
        d_s = var_linf_dec(pts_s, w_base, 2) / Z4 - Z1
        assert d_s <= del_d
        print(f"    continuous TV=1 on [-1,1] (delta={ds}): delta_obs/delta={float(d_s/del_d):.7f} "
              f"(analytic {float(pred_coef):.5f})")
    print()

    # -----------------------------------------------------------------
    # SUITE 8: D-optimal contrast (exact Q(sqrt(73)) & degree-6 KW)
    # -----------------------------------------------------------------
    print("=== SUITE 8: D-optimal contrast (exact Q(sqrt(73)) & degree-6 KW) ===")
    p_q = QSqrt73(Fraction(7, 48), Fraction(1, 48))
    w_q = [p_q, QSqrt73(Fraction(1, 2)) - p_q, QSqrt73(Fraction(1, 2)) - p_q, p_q]
    pts_q = [Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
    feats_q = [[QSqrt73(1), QSqrt73(x), QSqrt73(x * x)] for x in pts_q]
    m_q = [[sum((w_q[k] * feats_q[k][i] * feats_q[k][j] for k in range(4)), QSqrt73(0))
            for j in range(3)] for i in range(3)]
    mi_q = q_inv(m_q)
    q_mat = [[sum((feats_q[a][i] * mi_q[i][j] * feats_q[b][j] for i in range(3) for j in range(3)), QSqrt73(0))
              for b in range(4)] for a in range(4)]
    for a in range(4):
        assert (q_mat[a][a] - QSqrt73(3)).is_zero()
    # Leading coeff (M_*^-1)_{2,2} = (-23 + 5*sqrt(73)) / 18 > 0
    assert (mi_q[2][2] - QSqrt73(Fraction(-23, 18), Fraction(5, 18))).is_zero()
    assert mi_q[2][2].to_decimal() > 0
    # Exact IFT derivative dw_D / de_4 in Q(sqrt(73))
    h_q = [[-(q_mat[a][b] * q_mat[a][b] - q_mat[a][3] * q_mat[a][3]
              - q_mat[3][b] * q_mat[3][b] + q_mat[3][3] * q_mat[3][3])
            for b in range(3)] for a in range(3)]
    fp3 = [QSqrt73(0), QSqrt73(1), QSqrt73(4)]
    qp3 = [sum((feats_q[a][i] * mi_q[i][j] * fp3[j] for i in range(3) for j in range(3)), QSqrt73(0))
           for a in range(4)]
    d0p3 = QSqrt73(2) * qp3[3]
    rhs_q = [-((-QSqrt73(2) * w_q[3] * q_mat[a][3] * qp3[a])
               - (-QSqrt73(2) * w_q[3] * q_mat[3][3] * qp3[3] + d0p3)) for a in range(3)]
    dw_q = q_solve(h_q, rhs_q)
    dw_q.append(-sum(dw_q, QSqrt73(0)))
    expected_dw = [
        QSqrt73(Fraction(-1, 72), Fraction(7, 10512)),
        QSqrt73(Fraction(-11, 32), Fraction(-107, 2336)),
        QSqrt73(Fraction(5, 16), Fraction(7, 146)),
        QSqrt73(Fraction(13, 288), Fraction(-59, 21024)),
    ]
    for got_z, exp_z in zip(dw_q, expected_dw):
        assert (got_z - exp_z).is_zero()
    dw_d = [z.to_decimal() for z in dw_q]
    print(f"8a. ell=2 N=2: p=(7+sqrt(73))/48={float(p_q.to_decimal()):.10f}, "
          f"(M^-1)_22=(-23+5*sqrt(73))/18={float(mi_q[2][2].to_decimal()):.6f} > 0 (global deg-4 KW)")
    print(f"    Exact dw_D/de_4 = {[round(float(z), 8) for z in dw_d]}")

    def solve_d_opt(pts, w_init, deg):
        m = len(pts)
        p = deg + 1
        w = list(w_init[:-1])
        for _ in range(35):
            wf = w + [Z1 - sum(w)]
            feats = [[Z1 if d == 0 else pt ** d for d in range(p)] for pt in pts]
            mat = [[sum(wf[idx] * feats[idx][i] * feats[idx][j] for idx in range(m))
                    for j in range(p)] for i in range(p)]
            mi = d_inv(mat)
            dvals = [sum(feats[idx][i] * mi[i][j] * feats[idx][j]
                         for i in range(p) for j in range(p)) for idx in range(m)]
            grad = [dvals[i] - dvals[m - 1] for i in range(m - 1)]
            if max(abs(g) for g in grad) < Decimal("1e-65"):
                return wf, mi, dvals
            qmat = [[sum(feats[a][i] * mi[i][j] * feats[b][j]
                         for i in range(p) for j in range(p)) for b in range(m)] for a in range(m)]
            hmat = [[-(qmat[a][b]**2 - qmat[a][m - 1]**2 - qmat[m - 1][b]**2 + qmat[m - 1][m - 1]**2)
                     for b in range(m - 1)] for a in range(m - 1)]
            dw = d_solve(hmat, [-g for g in grad])
            w = [a + b for a, b in zip(w, dw)]
        raise RuntimeError("D-optimal Newton failed")

    # Cross-check exact dw_D/de_4 against eps = +-1e-6
    wf0_2 = [z.to_decimal() for z in w_q]
    d2_lr = []
    for es in ["-1e-6", "1e-6"]:
        ed = Decimal(es)
        wfe, _, dve = solve_d_opt([Decimal(-1), Z0, Z1, Z2 + ed], wf0_2, 2)
        assert max(abs(dv - Z3) for dv in dve) < Decimal("1e-60") and min(wfe) > 0
        dq = [(wfe[i] - wf0_2[i]) / ed for i in range(4)]
        d2_lr.append(dq)
        err_exact = max(abs(dq[i] - dw_d[i]) for i in range(4))
        assert err_exact < Decimal("1e-5")
        print(f"    eps={es:>5}: max|FD - exact|={float(err_exact):.3e}")

    # 8b. ell=3, N=3: [-3,-2] U [-1,1] U [2,3], exact degree-6 global KW proof!
    pts3_0 = [Decimal(x) for x in [-3, -2, -1, 1, 2, 3]]
    w3_init = [Decimal("0.246"), Decimal("0.040"), Decimal("0.214"),
               Decimal("0.214"), Decimal("0.040"), Decimal("0.246")]
    wf3_0, mi3_0, dv3_0 = solve_d_opt(pts3_0, w3_init, 3)
    assert max(abs(dv - Z4) for dv in dv3_0) < Decimal("1e-60") and mi3_0[3][3] > 0
    print(f"8b. ell=3 N=3: w_D={[round(float(z), 8) for z in wf3_0]}, "
          f"(M^-1)_33={float(mi3_0[3][3]):.6f} > 0 (global deg-6 KW)")
    d3_lr = []
    for es in ["-1e-6", "1e-6"]:
        ed = Decimal(es)
        wfe, _, dve = solve_d_opt([Decimal(-3), Decimal(-2), Decimal(-1), Z1, Z2, Z3 + ed], wf3_0, 3)
        assert max(abs(dv - Z4) for dv in dve) < Decimal("1e-60") and min(wfe) > 0
        dq = [(wfe[i] - wf3_0[i]) / ed for i in range(6)]
        d3_lr.append(dq)
        print(f"    eps={es:>5}: (w_D(eps)-w_D(0))/eps={[round(float(z), 6) for z in dq]}")
    diff3_lr = max(abs(d3_lr[0][i] - d3_lr[1][i]) for i in range(6))
    assert diff3_lr < Decimal("1e-5")
    print(f"    max|d_- - d_+| = {float(diff3_lr):.3e} (smooth across eps=0)")
    print()
    print("ALL VERIFICATION CHECKS PASSED.")


def main():
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "verify_near_torsion_sensitivity.txt")
    if "--check" in sys.argv:
        buf = io.StringIO()
        old = sys.stdout
        try:
            sys.stdout = buf
            run_all()
        finally:
            sys.stdout = old
        got = buf.getvalue()
        with open(out_path, "r", encoding="utf-8") as fh:
            expected = fh.read()
        if got == expected:
            print("EXACT MATCH")
            sys.exit(0)
        print("MISMATCH")
        sys.exit(1)
    run_all()


if __name__ == "__main__":
    main()
