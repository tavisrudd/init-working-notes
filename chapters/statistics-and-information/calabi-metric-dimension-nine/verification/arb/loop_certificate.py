"""Certified monodromy loop for Calabi's radial equation, uniformly in the dimension.

Equation (real n >= 2, e = n^{-1/2}); origin t = 0 is the point k_* with k_* V(k_*) = n, k = k_*(1+e t):
    X' = J,  J = mu exp(rho),  rho' = -(t+e)/(1+e t) - (exp(e^2 lam)-1)/e,  lam = log X (continued),
    X(0) = 1, rho(0) = 0, lam(0) = 0,  mu = sqrt(n) beta(1),  beta = k V'/V.
What is certified, for every e in a closed cell:
  (a) an enclosure of mu from verified sub/super-solutions of  db/du = b(eta-b)/((1-e eta)(1+e b)), eta = m-u,
      started from  eta < b <= bbar(eta)  (lemma "Autonomous form and explicit bounds");
  (b) the solution continues along the right path 0 -> x2 -> x2+i top -> x1+i top and the left path
      0 -> x1 -> x1+i top, and lam(right end) - lam(left end) is certified nonzero (near 2 pi i for small e);
      a single-valued lam on the enclosed rectangle would give 0;
  (c) top < sqrt(n) h/k_*, hence both paths lie in the tube; see tube_top.
Every accepted Taylor step uses an a-priori disc from the Picard theorem and Cauchy tail bounds.
All decisions use Arb balls (python-flint). Floating point is used only to propose loops and barriers.

Replay:  uv run --with python-flint --with numpy --with scipy python loop_certificate.py E_LO E_HI FIRST_CELL_WIDTH
"""
import cmath
import math
import sys

import numpy as np
from flint import acb, arb, ctx
from scipy.integrate import solve_ivp

ctx.prec = 80
N = 14          # Taylor order of the complex steps
THETA = 0.3     # step / a-priori radius


def ball(lo, hi):
    return arb(lo).union(arb(hi))


def up(x):       # float upper bound of |x|
    return float(abs(x).upper()) * (1 + 1e-14) + 1e-300


def box(z):
    """Real and imaginary part of a complex ball as intervals, rounded outwards to three decimals."""
    lo = lambda x: math.floor(float(x.lower()) * 1000 - 1e-6) / 1000
    hi = lambda x: math.ceil(float(x.upper()) * 1000 + 1e-6) / 1000
    return "re [%.3f,%.3f] im [%.3f,%.3f]" % (lo(z.real), hi(z.real), lo(z.imag), hi(z.imag))


def disc(r):     # complex ball containing |z| <= r
    return acb(arb(0, r), arb(0, r))


def f0(e, lam):
    """(exp(e^2 lam)-1)/e = e lam phi(z), phi(z) = sum z^j/(j+1)!, z = e^2 lam, |z| < 1; regular at e = 0.
    The tail from j = 8 on is at most (|z|^8/9!) / (1-|z|/10)."""
    z = e * e * lam
    a = up(z)
    assert a < 1
    s = acb(0)
    for j in range(9, 1, -1):
        s = (s + 1) * z / j
    return e * lam * (1 + s + disc(1.2 * a ** 8 / 362880))


def step(st, dt, e, mu, rad=None):
    """Return the enclosure at t0+dt, or None if dt exceeds THETA times the certified radius.
    A given rad >= |dt|/THETA is certified instead of the default radius |dt|/THETA."""
    t0, X0, r0, l0 = st
    X0lo = float(abs(X0).lower())
    if not all(z.is_finite() for z in (X0, r0, l0)):
        raise ArithmeticError("non-finite state")
    if not X0lo > 0:
        raise ArithmeticError("X may vanish")
    R = abs(dt) / THETA * (1 + 1e-12)
    if rad is not None:
        assert rad >= R
        R = rad
    # a-priori box: |X-X0| <= q|X0|, |rho-rho0| <= 1/2 on |t-t0| <= R
    q = 0.25
    supJ = float((abs(acb(mu)).upper() * arb(r0.real.upper() + arb("0.5")).exp()).upper()) * (1 + 1e-12)
    # acceptance tests are written as `not (a <= b)` so that a NaN rejects
    if not R * supJ <= q * X0lo:
        return None
    dl = -math.log(1 - q) * (1 + 1e-12)
    td = acb(t0) + disc(R)
    den = 1 + e * td
    if not float(abs(den).lower()) > 0:
        return None
    rp = (td + e) / den + f0(e, l0 + disc(dl))
    if not R * up(rp) <= 0.5:
        return None
    # Taylor coefficients at t0 for all initial data in the balls
    a = [1 / (1 + e * acb(t0))]
    for j in range(N):
        a.append(-e * a[-1] * a[0])
    X, rho, lam, L, J = [X0], [r0], [l0], [], [mu * r0.exp()]
    g, f = [(e * e * l0).exp()], [f0(e, l0)]
    gam = [None]
    X0inv = 1 / X0
    for j in range(N):
        T = (acb(t0) + e) * a[j] + (a[j - 1] if j else 0)
        rho.append((-T - f[j]) / (j + 1))
        X.append(J[j] / (j + 1))
        s = J[j]
        for i in range(1, j + 1):
            s -= X[i] * L[j - i]
        L.append(s * X0inv)
        lam.append(L[j] / (j + 1))
        m = j + 1
        s, w = acb(0), acb(0)
        for i in range(1, m + 1):
            s += i * rho[i] * J[m - i]
            w += i * lam[i] * g[m - i]
        J.append(s / m)
        gam.append(w / m)
        g.append(e * e * gam[m])
        f.append(e * gam[m])
    tail = THETA ** (N + 1) / (1 - THETA) * (1 + 1e-9)

    def ev(c, M):
        r = acb(0)
        for x in reversed(c):
            r = r * dt + x
        return r + disc(M * tail)
    out = (t0 + dt, ev(X, q * up(X0)), ev(rho, 0.5), ev(lam, dl))
    return out if all(z.is_finite() for z in out[1:]) else None


def segment(st, t1, e, mu, count):
    h = None
    while st[0] != t1:
        rem = t1 - st[0]      # exact: paths are axis-parallel, all abscissae are multiples of 2^-30
        if h is None or h > abs(rem):
            h = abs(rem)
        while True:
            hq = math.floor(h * 2 ** 30) / 2 ** 30
            dt = rem if hq >= abs(rem) else rem / abs(rem) * hq
            new = step(st, dt, e, mu)
            if new and hq > 0:
                break
            h *= 0.8
            if h < 1e-8:
                raise ArithmeticError("step underflow at %s" % st[0])
        new = (t1 if dt == rem else st[0] + dt,) + new[1:]
        st = new
        h *= 1.5
        count[0] += 1
    return st


def mu_enclosure(e, de):
    """Verified enclosure of mu for all e in [e-de, e+de]."""
    E = ball(max(0.0, e - de), e + de)
    emax = e + de
    m = min(7.0, 0.85 / emax)
    res = []
    for sgn in (-1, 1):
        def kap(eta, b):
            return sgn * (2.5 * de * (eta + b + 1) * (1 + b) + 5e-5)

        def F(u, b):
            eta = m - u
            return b * (eta - b) / ((1 - e * eta) * (1 + e * b)) + kap(eta, b)
        if sgn < 0:
            b0 = m
        else:
            ym = 1 - E * arb(m)
            c = arb(m) + E * ym
            b0 = float(((c + (c * c + 4 * ym).sqrt()) / 2).upper()) + 1e-12
        s = solve_ivp(F, (0, m), [b0], method="LSODA", rtol=1e-11, atol=1e-13, dense_output=True)
        # piecewise cubic Hermite barrier, exactly representable data, verified on each piece
        K = 900
        us = m * np.linspace(0, 1, K + 1) ** 1.6
        us[-1] = m
        bs = [float(s.sol(u)[0]) for u in us]
        bs[0] = b0
        ds = [float(F(u, b)) for u, b in zip(us, bs)]
        for i in range(K):
            w = arb(us[i + 1]) - arb(us[i])
            A, B, C, D = arb(bs[i]), arb(bs[i + 1]), w * arb(ds[i]), w * arb(ds[i + 1])
            c2, c3 = 3 * (B - A) - 2 * C - D, 2 * (A - B) + C + D
            def G(eta, b):
                return b * (eta - b) / ((1 - E * eta) * (1 + E * b))

            todo = [(1, 2)]          # sub-interval centre p/2^k and radius 1/2^k of [0,1]
            while todo:
                p, q2 = todo.pop()
                x0, dx = arb(p) / q2, arb(0, 1.0 / q2)
                # value and slope in centred form to limit dependency
                b_ = A + x0 * (C + x0 * (c2 + x0 * c3))
                xx = x0 + dx
                bder = C + xx * (2 * c2 + 3 * xx * c3)
                bb = b_ + dx * bder
                bp0 = (C + x0 * (2 * c2 + 3 * x0 * c3)) / w
                eta0 = arb(m) - arb(us[i]) - x0 * w
                eta = eta0 - dx * w
                g0 = G(eta0, b_)
                den = (1 - E * eta) * (1 + E * bb)
                gb = (eta - 2 * bb) / den - bb * (eta - bb) * E / (den * (1 + E * bb))
                ge = bb / den + bb * (eta - bb) * E / (den * (1 - E * eta))
                r = bp0 - g0 + dx * ((2 * c2 + 6 * xx * c3) / w - gb * bder + ge * w)
                if not (r.is_finite() and (r > 0 if sgn > 0 else r < 0)):
                    if q2 >= 1024:
                        raise ArithmeticError("barrier fails sgn %d u %.3f %s" % (sgn, us[i], r))
                    todo += [(2 * p - 1, 2 * q2), (2 * p + 1, 2 * q2)]
        res.append(bs[-1])
    return arb(res[0]).union(arb(res[1])), res


def float_rhs(e, mu):
    def f(t, y, d):
        X, rho, lam = y
        J = mu * cmath.exp(rho)
        z = e * e * lam
        fe = (cmath.exp(z) - 1) / e if e > 1e-3 else e * lam * (1 + z / 2)
        return [d * J, d * (-(t + e) / (1 + e * t) - fe), d * J / X]
    return f


def float_zero(e, mu, guess):
    """Uncertified position of the zero of X."""
    f = float_rhs(e, mu)
    st, t = [1 + 0j, 0j, 0j], 0j
    def go(t, st, t1):
        d = t1 - t
        s = solve_ivp(lambda u, y: f(t + u * d, y, d), (0, 1), st, rtol=1e-10, atol=1e-12)
        return t1, list(s.y[:, -1])
    t, st = go(t, st, complex(guess.real + 0.4, 0))
    t, st = go(t, st, complex(guess.real + 0.4, guess.imag))
    for _ in range(40):
        J = mu * cmath.exp(st[1])
        dt = -st[0] / J
        if abs(dt) < 1e-4:
            return t + dt
        dt *= 0.5 * min(1, 1 / abs(dt))
        t, st = go(t, st, t + dt)
    return t


def certify(e, de, guess, topmax):
    E = ball(max(0.0, e - de), e + de)
    MU, mm = mu_enclosure(e, de)
    z = float_zero(e, 0.5 * (mm[0] + mm[1]), guess)
    gap = topmax - z.imag
    if gap <= 0:
        raise ArithmeticError("zero outside, %s top %.4f" % (z, topmax))
    q = lambda x: round(x * 1024) / 1024
    top = q(z.imag + min(0.8, 0.5 * gap))
    x1, x2 = q(z.real - 0.7), q(z.real + 0.9)
    assert top < topmax
    assert 0 < x1 < x2, "paths must stay in Re t > 0, inside the half strip Re t > -1/e"
    cnt, ends = [0], []
    for pts in ([complex(x2, 0), complex(x2, top), complex(x1, top)], [complex(x1, 0), complex(x1, top)]):
        st = (0j, acb(1), acb(0), acb(0))
        for p in pts:
            st = segment(st, p, E, acb(MU), cnt)
        ends.append(st)
    mono = ends[0][3] - ends[1][3]
    return mono.is_finite() and not mono.contains(acb(0)), z, top, mm, mono, cnt[0]


def tube_top(e, de):
    """Certified lower bound of sqrt(n) h/k_* on the cell: h^2 >= 2(n+1), k_*^2 <= 2n(n+2)/(n+4)."""
    E = ball(max(0.0, e - de), e + de)
    q = (1 + E * E) * (1 + 4 * E * E) / (1 + 2 * E * E)
    return float((q.sqrt()).lower()) * (1 - 1e-14) / (e + de) * (1 - 1e-14)


if __name__ == "__main__":
    lo, hi, w = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    a, cells, worst, guess, nextp = lo, 0, math.inf, 1.9 + 2.8j, lo
    while a < hi:                       # cells [a,b] share endpoints, so their union is [lo,hi]
        b = min(hi, a + w)
        c, d = (a + b) / 2, (b - a) / 2 * (1 + 1e-12) + 1e-15
        try:
            ok, z, top, mm, mono, cnt = certify(c, d, guess, tube_top(c, d))
            err = "enclosure contains 0"
        except ArithmeticError as ex:
            ok, err = False, str(ex)
        if not ok:
            w /= 2
            if w < 1e-7:
                print("FAILED at e = %.6f: %s" % (a, err))
                sys.exit(1)
            continue
        guess, cells = z, cells + 1
        # distance from 0 of the enclosing rectangle, from below: the larger of the distances of its two sides
        gap = max(float(max(x.lower(), -x.upper())) for x in (mono.real, mono.imag))
        worst = min(worst, math.floor(gap * 1000 - 1e-6) / 1000)
        if a >= nextp or b == hi:
            print("e in [%.6f,%.6f] zero %.4f%+.4fi top %.4f tube %.4f mu [%.5f,%.5f] difference %s steps %d"
                  % (a, b, z.real, z.imag, top, tube_top(c, d), mm[0], mm[1], box(mono), cnt), flush=True)
            nextp = a + (hi - lo) / 25
        a = b
        w *= 1.25
    print("CERTIFIED e in [%s, %s]: cells %d, no enclosure of the difference contains 0; min |difference| >= %.3f" % (lo, hi, cells, worst))
