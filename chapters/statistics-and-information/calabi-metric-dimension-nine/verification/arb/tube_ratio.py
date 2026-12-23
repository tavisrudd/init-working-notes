"""Certified enclosures, for all real n in a cell, of mu = sqrt(n) beta(y=1) and theta = sqrt(n) h/k_*.

With y = kV/n, beta = kV'/V, u = log|y|:  d beta/du = n beta (1-y-beta)/(1+beta),  d log k/du = 1/(1+beta).
Real k: y > 0, k_* is y = 1.  Imaginary k = ir: y = -z < 0, and r -> h as z -> infinity.
 1. |y| <= y0: polynomial barriers 1 - c y + (c2 -+ s) y^2, c = n/(n+2), checked coefficientwise.
 2. y0 <= |y| <= 1 or Z: cubic Hermite sub/super-solutions in u, checked with Arb on every piece.
 3. z >= Z: 1 + n z/(n+2) <= beta <= 1 + n z/(n+1) (explicit barriers).
Replay (table): uv run --with python-flint --with numpy --with scipy python tube_ratio.py
"""
import math

import numpy as np
from flint import arb, ctx
from scipy.integrate import solve_ivp

Y0, ZMAX = 0.125, 8192.0


def log_point(x):
    """A double u near log x, and a ball about 0 that contains log x - u."""
    u = math.log(x)
    d = arb(x).log() - arb(u)
    assert abs(d) < 5e-15, "log"
    return u, arb(0, float(abs(d).upper()) * (1 + 1e-12))


def ball(lo, hi):
    return arb(lo).union(arb(hi))


def poly_mul(a, b):
    r = [arb(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def near_zero(n, nm, side, spread):
    """Barriers B = 1 - c y + q y^2 on 0 < |y| <= Y0; returns (q_lower, q_upper) as floats."""
    # second Taylor coefficient of beta, from y(1+b)b' = n b(1-y-b)
    c = nm / (nm + 2)
    # order y^2:  4 q + c^2 = n( -q + c(c... ) ) solved by matching numerically below
    # y b'(1+b): coefficient y^2: 2*2q + c*c ; n b(1-y-b): b=1-cy+qy^2, 1-y-b=(c-1)y-q y^2 -> -q - c(c-1)
    q = (-nm * c * (c - 1) - c * c) / (4 + nm)
    out = []
    for sg in (-1, 1):
        Q = q + sg * spread
        C = n / (n + 2)
        B = [arb(1), -C, arb(Q)]
        dB = [arb(0), -C, 2 * arb(Q)]                       # y B'
        left = poly_mul(dB, [arb(2), -C, arb(Q)])
        right = poly_mul(B, [arb(0), C - 1, -arb(Q)])
        # coefficient of y: -2C - n(C-1) = 0 exactly; the rest divided by y^2
        res = [left[i] - n * right[i] for i in range(2, 5)]
        y = ball(0, Y0) if side > 0 else ball(-Y0, 0)
        R = res[0] + y * (res[1] + y * res[2])              # (y(1+B)B' - nB(1-y-B))/y^2
        # upper barrier needs dB/d|y| above the field, i.e. R > 0 (same sign for both sides, u = log|y|)
        assert (R > 0) if sg > 0 else (R < 0), "polynomial barrier %s %s" % (sg, R)
        out.append(Q)
    return out


def march(n, nm, dn, side, b0, u0, u1, sg, K):
    """Sub/super-solution from b0; returns (beta at u1, enclosure of int du/(1+B))."""
    sig = 1 if side > 0 else -1

    def field(u, b):
        return nm * b * (1 - sig * math.exp(u) - b) / (1 + b)

    def F(u, b):
        b = b[0] if hasattr(b, "__len__") else b
        g = field(u, b)
        return g + sg * (1.1 * dn * abs(g) / nm + 1e-6 * b)
    s = solve_ivp(F, (u0, u1), [b0], method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.03, dense_output=True)
    us = np.linspace(u0, u1, K + 1)
    us[0], us[-1] = u0, u1
    bs = [float(s.sol(u)[0]) for u in us]
    bs[0] = b0
    ds = [float(F(u, b)) for u, b in zip(us, bs)]
    total = arb(0)
    for i in range(K):
        w = arb(us[i + 1]) - arb(us[i])
        A, C = arb(bs[i]), w * arb(ds[i])
        D, Be = w * arb(ds[i + 1]), arb(bs[i + 1])
        c2, c3 = 3 * (Be - A) - 2 * C - D, 2 * (A - Be) + C + D
        todo = [(1, 2)]
        while todo:
            p, q2 = todo.pop()
            x0, dx = arb(p) / q2, arb(0, 1.0 / q2)
            b_ = A + x0 * (C + x0 * (c2 + x0 * c3))
            xx = x0 + dx
            bder = C + xx * (2 * c2 + 3 * xx * c3)
            bb = b_ + dx * bder
            bp0 = (C + x0 * (2 * c2 + 3 * x0 * c3)) / w
            y0 = sig * (arb(us[i]) + x0 * w).exp()
            yy = sig * (arb(us[i]) + xx * w).exp()
            g0 = b_ * (1 - y0 - b_) / (1 + b_)
            gb = (1 - yy - bb) / (1 + bb) ** 2 - bb / (1 + bb)
            gy = -bb / (1 + bb) * yy
            r = bp0 - n * g0 + dx * ((2 * c2 + 6 * xx * c3) / w - n * (gb * bder + gy * w))
            if (r > 0) if sg > 0 else (r < 0):
                total += 2 * w / q2 * (1 / (1 + b_) - dx * bder / (1 + bb) ** 2)
            else:
                if q2 >= 256:
                    raise ArithmeticError("barrier side %d sg %d u %.3f %s (sub-interval 1/%d)" % (side, sg, us[i], r.str(5, more=True), q2))
                todo += [(2 * p - 1, 2 * q2), (2 * p + 1, 2 * q2)]
    return bs[-1], total


def cell(nlo, nhi, K=500):
    n, nm, dn = ball(nlo, nhi), (nlo + nhi) / 2, (nhi - nlo) / 2
    spread = 0.007 + 0.02 * dn
    out = {}
    (u0, du0), (uz, duz) = log_point(Y0), log_point(ZMAX)
    for side, uend in ((1, 0.0), (-1, uz)):
        qs = near_zero(n, nm, side, spread)
        c = n / (n + 2)
        betas, logs = [], []
        for sg, Q in zip((-1, 1), qs):
            y0 = arb(Y0) * side
            B0 = 1 - c * y0 + arb(Q) * y0 * y0
            b0 = float(B0.lower()) - 1e-15 if sg < 0 else float(B0.upper()) + 1e-15
            # The numerical part starts at |y| = exp(u0), not at Y0.  There |d beta/du| <= n |1-y-beta| < n/8 (B0 is
            # within 1/8 of 1-y), so the true solution moves by less than n |log Y0 - u0| / 8, below the slack 1e-13.
            assert n * abs(du0) / 8 < 1e-14 and abs(1 - y0 - B0) < arb("0.12"), "start"
            b, L = march(n, nm, dn, side, b0 + sg * 1e-13, u0, uend, sg, K)
            betas.append(b)
            # log k at |y| = Y0:  (log n + log Y0)/2 + int (1-B)/(2 y (1+B)) dy; (1-B)/y = c - Q y
            M = 64
            I = arb(0)
            for j in range(M):
                y = side * arb(Y0) * ball(j / M, (j + 1) / M)
                I += side * arb(Y0) / M * (c - arb(Q) * y) / (2 * (2 - c * y + arb(Q) * y * y))
            # d log k/du = 1/(1+beta) lies in (0,1): the gap at u0, and at uend on the imaginary side, costs at most its length
            logs.append(I + L + du0 + (duz if side < 0 else 0))
        # d log k/du = 1/(1+beta) decreases with beta
        out[side] = (betas, logs[1].union(logs[0]))
    Z = arb(ZMAX)
    t1 = (1 + 2 * (n + 1) / (n * Z)).log() / 2
    t2 = (1 + 2 * (n + 2) / (n * Z)).log() / 2
    theta = n.sqrt() * (out[-1][1] - out[1][1] + t1.union(t2)).exp()
    b = out[1][0]
    mu = n.sqrt() * arb(b[0]).union(arb(b[1]))
    # k_*^2 = n Y0 exp(2(I+L)), h = theta k_*/sqrt n
    ks = (n * arb(Y0)).sqrt() * out[1][1].exp()
    return mu, theta, ks


if __name__ == "__main__":
    ctx.prec = 80
    for lo, hi in ((10, 10), (9, 9), (9.698, 9.698), (9.7, 9.701), (9.7, 9.71)):
        mu, th, ks = cell(lo, hi)
        print("n in [%s,%s]: mu %s theta %s k_* %s h %s" % (lo, hi, mu.str(8), th.str(8), ks.str(8), (th * ks / ball(lo, hi).sqrt()).str(8)))
