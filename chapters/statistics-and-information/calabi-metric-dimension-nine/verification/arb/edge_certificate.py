"""Certified strip-edge integral for real n: for every n in the cells,
  K_n = 1/(pi(n+1)) * integral over R of (1+x^2/h^2)^((n-1)/4) |Im V(x+ih)| dx < 1,
PROVIDED V is holomorphic in |Im k| < h_n (hypothesis (H)).  Under (H), the strip criterion of the chapter shows that
V(k)/k is a positive mixture of Bessel characters of dimension n+2.
Scaled variables of loop_certificate.py: k = k_*(1+e t), v = V/V_* = exp(e^2 lam), edge Im t = theta = sqrt(n) h/k_*,
x/h = (1+e Re t)/(e theta), and K_n = 2 sqrt(n)/(pi(n+1)) * int (1+x^2/h^2)^((n-1)/4) |Im v| d(Re t) over Re t > -1/e.
Pieces:  0<x<h/40: |V-(n+1)/(k-ih)| <= 4(n+1)/h (lemma "Near the pole", n <= 9.71);
         h/40 .. z-g and z+g .. TR: Taylor steps along the edge, |Im v| enclosed on every box
         (variables T, E of arXiv:2612.03954 Section 2 for Re t < 1/4, where the pole dominates);
         |Re t - z| < g: only |Im v| <= |v| <= M^(1/n), M from a Picard estimate under (H);  x beyond TR: exponential tail.
Replay: uv run --with python-flint --with numpy --with scipy python edge_certificate.py N_LO N_HI CELL_WIDTH
"""
import math
import sys

from flint import acb, arb, ctx

import loop_certificate as L
import tube_ratio as R
from loop_certificate import disc, float_zero, up

ctx.prec = 80
N, THETA = L.N, L.THETA
L.f0 = lambda e, lam: ((e * e * lam).exp() - 1) / e     # e is bounded away from 0 here
low = lambda x: float(x.lower()) * (1 - 1e-14)


def slab(theta, tm):
    """theta - tm as a ball that contains 0, as the mean-value form about Im t = tm needs."""
    d = theta - arb(tm)
    if not d.contains(arb(0)):
        d = d.union(arb(0))
    assert d.contains(arb(0)) and d.contains(theta - arb(tm)), "slab"
    return d


def coeffs(st, e, mu):
    """Taylor polynomial of lam at t0 (same recurrences as loop_certificate.step)."""
    t0, X0, r0, l0 = st
    a = [1 / (1 + e * acb(t0))]
    for j in range(N):
        a.append(-e * a[-1] * a[0])
    X, rho, lam, Lm, J = [X0], [r0], [l0], [], [mu * r0.exp()]
    g, f, inv = [(e * e * l0).exp()], [L.f0(e, l0)], 1 / X0
    for j in range(N):
        T = (acb(t0) + e) * a[j] + (a[j - 1] if j else 0)
        rho.append((-T - f[j]) / (j + 1))
        X.append(J[j] / (j + 1))
        Lm.append((J[j] - sum((X[i] * Lm[j - i] for i in range(1, j + 1)), acb(0))) * inv)
        lam.append(Lm[j] / (j + 1))
        m = j + 1
        J.append(sum((i * rho[i] * J[m - i] for i in range(1, m + 1)), acb(0)) / m)
        gm = sum((i * lam[i] * g[m - i] for i in range(1, m + 1)), acb(0)) / m
        g.append(e * e * gm)
        f.append(e * gm)
    return lam


def edge(st, x1, e, mu, theta, tm, weight, cnt):
    """Integrate |Im v| * weight along Im t = theta from Re st[0] to x1; the centres run on Im t = tm."""
    total, h = arb(0), 0.05
    dth = slab(theta, tm)
    while st[0].real != x1:
        rem = x1 - st[0].real
        s = 1 if rem > 0 else -1
        while True:
            hq = math.floor(min(h, abs(rem)) * 2 ** 30) / 2 ** 30
            # the certified radius must cover the box [t0, t0+dt] x theta-ball: ask for a slightly longer step
            pad = math.hypot(hq, up(dth)) * 1.0001
            if hq > 0 and L.step(st, complex(s * math.ceil(pad * 2 ** 30) / 2 ** 30), e, mu):
                break
            h *= 0.8
            if h < 1e-4:
                raise ArithmeticError("edge step underflow at %s" % st[0])
        lam = coeffs(st, e, mu)
        tail = disc(0.2877 * THETA ** (N + 1) / (1 - THETA) * 1.001)
        S = 3
        for j in range(S):
            c = s * hq * (2 * j + 1) / (2 * S)
            d = acb(arb(c, hq / (2 * S) * (1 + 1e-12)), dth)
            dc = acb(arb(c))
            val = der = acb(0)
            for q in range(N, -1, -1):
                val = val * dc + lam[q]
            for q in range(N, 0, -1):
                der = der * d + q * lam[q]
            l = val + (d - dc) * der + tail
            v = (e * e * l).exp()
            xs = arb(st[0].real) + d.real
            total += weight(xs) * up(v.imag) * arb(hq) / S
        st = L.step(st, complex(s * hq), e, mu)
        h *= 1.4
        cnt[0] += 1
    return st, total


def pole_edge(st, xl, e, n, mu, theta, tm, weight, cnt, verbose=False):
    """Continue the edge integral from st to Re t = xl near the pole, in the variables T = (n+1)/P, E.
    Units k_* = 1:  r = -i(1+e t),  T = i(n+1)/(n v),  E = (beta-c)/r - 1/T,  beta = (1+e t) e J/X,  c = (n-1)/n,
      dT/dr = -1-(c/r+E)T,  E = F/S,  S = (T/T0)^(-n),  dF/dr = c S/r^2   (S = 1, F = E at each step start)."""
    t0, X0, r0, l0 = st
    one = 1 + e * acb(t0)
    v0 = (e * e * l0).exp()
    m, c = n + 1, (n - 1) / n
    I = acb(0, 1)
    rr = -I * one
    T0 = I * m / (n * v0)
    E0 = (one * e * mu * r0.exp() / X0 - c) / rr - 1 / T0
    q = 0.1
    x, total, h = t0.real, arb(0), 0.02
    dth = slab(theta, tm)
    tail = THETA ** (N + 1) / (1 - THETA) * 1.001
    while x != xl:
        rr = -I * (1 + e * acb(x, tm))
        while True:
            hq = math.floor(min(h, x - xl) * 2 ** 30) / 2 ** 30
            Rr = up(e) * math.hypot(hq, up(dth)) * 1.0001 / THETA      # radius in the r variable
            Smax = up((-(n * arb(1 - q).log())).exp())                 # bounds |S| and |1/S|
            rd = rr + disc(Rr)
            rmin = float(abs(rd).lower()) * (1 - 1e-12)
            if hq > 0 and rmin > 0:
                Emax = (up(E0) + Rr * up(c) * Smax / rmin ** 2) * Smax
                if Rr * (1 + (up(c) / rmin + Emax) * up(T0) * (1 + q)) * 1.0001 <= q * float(abs(T0).lower()):
                    break
            h *= 0.8
            if h < 1e-5:
                raise ArithmeticError("pole step underflow at x = %s" % x)
        a = [1 / rr]
        for j in range(N):
            a.append(-a[-1] * a[0])
        T, S, F, E, Li, inv = [T0], [acb(1)], [E0], [E0], [], 1 / T0
        for j in range(N):
            dT = -sum(((c * a[i] + E[i]) * T[j - i] for i in range(j + 1)), acb(0)) - (1 if j == 0 else 0)
            T.append(dT / (j + 1))
            Li.append((dT - sum((T[i] * Li[j - i] for i in range(1, j + 1)), acb(0))) * inv)
            S.append(-n * sum((Li[i] * S[j - i] for i in range(j + 1)), acb(0)) / (j + 1))
            a2 = [sum((a[i] * a[p - i] for i in range(p + 1)), acb(0)) for p in range(j + 1)]
            F.append(c * sum((a2[i] * S[j - i] for i in range(j + 1)), acb(0)) / (j + 1))
            E.append(F[j + 1] - sum((S[i] * E[j + 1 - i] for i in range(1, j + 2)), acb(0)))
        Tt, Ft, St = disc(q * up(T0) * tail), disc(Emax * tail), disc(Smax * tail)

        def ev(co, d):
            val = acb(0)
            for z in reversed(co):
                val = val * d + z
            return val
        SUB = 2
        for j in range(SUB):
            cen = -hq * (2 * j + 1) / (2 * SUB)
            d = acb(arb(cen, hq / (2 * SUB) * (1 + 1e-12)), dth)
            dr, drc = -I * e * d, -I * e * acb(arb(cen))
            der = ev([(i + 1) * T[i + 1] for i in range(N)], dr)
            Tb = ev(T, drc) + (dr - drc) * der + Tt
            v = I * m / (n * Tb)
            total += weight(arb(x) + d.real) * up(v.imag) * arb(hq) / SUB
        dr = I * e * hq
        # E = F/S evaluated as a quotient keeps the contraction |1/S| < 1 of the error in E0
        T0, E0 = ev(T, dr) + Tt, (ev(F, dr) + Ft) / (ev(S, dr) + St)
        if verbose:
            print("   x %.3f T %.4f%+.4fi rad %.1e E rad %.1e" % (x - hq, T0.real.mid(), T0.imag.mid(), up(T0.rad()), up(E0.rad())))
        x -= hq
        h *= 1.4
        cnt[0] += 1
    return total


def certify(nlo, nhi, guess, g=0.0625, TR=4.5, verbose=False):
    n = R.ball(nlo, nhi)
    mu, theta, ks = R.cell(nlo, nhi)
    e = 1 / n.sqrt()
    em = float(e.mid())
    z = float_zero(em, float(mu.mid()), guess)
    q = lambda x: round(x * 1024) / 1024
    tm = q(float(theta.mid()))
    zx = q(z.real)
    MU = acb(mu)
    weight = lambda t: (1 + ((1 + e * t) / (e * theta)) ** 2).log().__mul__((n - 1) / 4).exp()
    pref = 2 * n.sqrt() / (arb.pi() * (n + 1))
    cnt, parts = [0], {}
    # pole piece: x < h/40
    parts["pole"] = 2 / (arb.pi() * (n + 1)) * (4 * (n + 1) / 40) * (1 + arb(1) / 1600) ** ((n - 1) / 4)
    # left part, integrated from the gap towards the pole (the stable direction)
    tl = math.floor(low((e * theta / 40 - 1) / e) * 1024) / 1024
    # columns: Re t = 1/4 (then left to the pole and right to the gap) and Re t = z+g (then right to TR)
    def column(xs):
        st = (0j, acb(1), acb(0), acb(0))
        for p in (complex(xs, 0), complex(xs, tm)):
            st = L.segment(st, p, e, MU, cnt)
        return st
    st = column(0.25)
    left = pole_edge(st, tl, e, n, MU, theta, tm, weight, cnt)
    P, mid = edge(st, zx - g, e, MU, theta, tm, weight, cnt)
    _, right = edge(column(zx + g), TR, e, MU, theta, tm, weight, cnt)
    parts["left"], parts["mid"], parts["right"] = pref * left, pref * mid, pref * right
    # gap, from the left end point P: |X| <= M on the strip side within path length s
    s = 2 * g + 2 * up(theta - tm)
    JP = up(MU * P[2].exp())
    M = 2 * up(P[1])
    for _ in range(200):
        box = acb(arb(zx, g), theta.union(arb(tm)))
        T = up((box + e) / (1 + e * box))
        r = s * (T + (up(arb(M) ** (e * e)) + 1) / low(e))
        need = up(P[1]) + s * JP * math.exp(r) * 1.0001
        if need < M:
            break
        M *= 1.25
    else:
        raise ArithmeticError("gap estimate")
    parts["gap"] = pref * weight(arb(zx + g)) * arb(max(M, 1)) ** (e * e) * 2 * g
    # tail beyond Re t = TR, from the real-axis data at TR
    st = L.segment((0j, acb(1), acb(0), acb(0)), complex(TR, 0), e, MU, cnt)
    vT = (e * e * st[3]).exp().real
    D = e * e * vT * (MU * st[2].exp() / st[1]).real
    dl = arb("0.0625")
    y = e * theta / (1 + e * TR)
    A = (1 + y * y) ** ((n - 1) / 2) * (1 - dl) ** (-(n - 1)) * (theta * dl / e).exp()
    gam, om = vT / e - (n - 1) * e / (1 + e * TR), e * (n - 1) / (2 * (1 + e * TR))
    assert vT > 1 and D > 0 and theta * A * D < dl and gam > om, "tail"
    parts["tail"] = pref * weight(arb(TR)) * theta * A * D / (gam - om)
    K = sum(parts.values(), arb(0))
    return K, parts, z, theta, cnt[0]


if __name__ == "__main__":
    a, hi, w = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    lo, cells, worst, guess, nextp = a, 0, 0, 1.0 + 3.68j, a
    while a < hi:
        b = min(hi, a + w)
        try:
            K, parts, z, th, cnt = certify(a, b, guess)
            ok, err = K.is_finite() and K < 1, "K = %s" % K.str(5)
        except (ArithmeticError, AssertionError) as ex:
            ok, err = False, str(ex)
        if not ok:
            w /= 2
            if w < 1e-6:
                sys.exit("FAILED at n = %.6f: %s" % (a, err))
            continue
        guess, cells, worst = z, cells + 1, max(worst, up(K))
        if a >= nextp or b == hi:
            print("n in [%.5f,%.5f] K <= %.4f (%s) theta %.4f+-%.4f zero %.4f%+.4fi steps %d" % (
                a, b, up(K), " ".join("%s %.3f" % (k, up(v)) for k, v in parts.items()),
                float(th.mid()), float(th.rad()), z.real, z.imag, cnt), flush=True)
            nextp = a + (hi - lo) / 20
        a = b
        w *= 1.2
    print("CERTIFIED (under H) K_n < 1 for all real n in [%s, %s]: cells %d, max K <= %.4f" % (lo, hi, cells, worst))
