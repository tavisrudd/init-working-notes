"""Hypothesis (H) at one exact decimal n0 (default 9.69): V continues to a single-valued holomorphic function on |Im k| < h.

Cover of the closed quarter strip {Re k >= 0, 0 <= Im k <= h_up}:
  |k| <= r: Taylor series of p with the tail test of dimension_ten.py (r ~ 0.98 h);
  |k-ih| <= h/40, Im k <= h: lemma "Near the pole" of the chapter;
  h/100 <= Re k <= k(TR): vertical columns started in the series disc.  Every Taylor disc of a column contains
      the slab between this column and the next one, so neighbouring columns agree;
  Re k >= k(TR): exponential tail, checked in edge_certificate.py (its tail step does not use H).
Reflections give the other quadrants.
Replay: uv run --with python-flint --with numpy --with scipy python cover_certificate.py 9.69 [X_START X_STOP]
(chunks with matching ends together cover the whole range)"""
import math
import sys

from flint import acb, arb, ctx

import edge_certificate as C
import loop_certificate as L
from dimension_ten import series

if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv) > 1 else "9.69"
    ctx.prec = 500
    n, N = arb(name), 3600
    p, b = series(n, N)

    def horner(c, x):
        s = acb(0)
        for y in reversed(c):
            s = s * x + y
        return s
    r = arb(name).__add__(1).__mul__(2).sqrt() * arb("1.018") * arb("0.980")   # proposal; h is certified below
    rho = (r * arb("1.004")) ** 2
    P, B = horner([abs(c) for c in p], acb(rho)).real, horner([abs(c) for c in b], acb(rho)).real
    X, Z = 2 * P, 2 * B
    assert X * Z / (2 * N + 2) <= P and (rho * X * (1 + Z) + n * Z * Z) / (n + 2 * N + 2) <= B, "tail test"
    tail = lambda q, M: L.disc(float((M * (abs(q) / rho) ** (N + 1)).upper()) * (1 + 1e-12) + 1e-300)
    pm, pr, bm, br = [c.mid() for c in p], [c.rad() for c in p], [c.mid() for c in b], [c.rad() for c in b]

    def value(cm, cr, q, M):
        """Exact midpoints at an exact point in high precision (rectangular Horner loses sqrt 2 per step),
        plus the coefficient radii, the radius of q and the Taylor tail, all bounded on real balls."""
        old = ctx.prec
        q0 = acb(q.real.mid(), q.imag.mid())
        dq = abs(q - q0)
        ctx.prec = 2600
        s = horner(cm, q0)
        ctx.prec = old
        a = abs(q)
        err = dq * horner([(j + 1) * abs(p_) for j, p_ in enumerate(cm[1:])], acb(a + dq)).real if not dq == 0 else arb(0)
        err += horner(cr, acb(a + dq)).real
        return acb(s) * 1 + L.disc(float(err.upper()) * (1 + 1e-12)) + tail(q, M)
    pval = lambda q: value(pm, pr, q, P)
    bval = lambda q: value(bm, br, q, B)
    T = ((n + 1) / (r * pval(acb(r * r)))).real
    # c/r <= c/r+E <= 1/r in T' = -1-(c/r+E)T gives (rT)' >= -r and (r^c T)' <= -r^c, c = (n-1)/n:
    c = (n - 1) / n
    hlo, hup = (r * r + 2 * r * T).sqrt(), ((1 + c) * r ** c * T + r ** (1 + c)) ** (1 / (1 + c))
    assert r < hlo and arb("0.9775") * hup < r
    print("h in [%s, %s], series radius r/h_up = %s" % (hlo.str(10), hup.str(10), (r / hup).str(6)))
    lo, hi = arb(3), arb(r.mid())
    for _ in range(120):                    # k_*: k^2 p(-k^2) = n, increasing in k
        mid = ((lo + hi) / 2).mid()
        s = (mid * mid * pval(acb(-mid * mid))).real - n
        if s > 0:
            hi = mid
        elif s < 0:
            lo = mid
        else:
            break
    ks = lo.union(hi)
    ctx.prec = 110
    e = 1 / n.sqrt()
    top = math.ceil(float((n.sqrt() * hup / ks).upper()) * 2 ** 20) / 2 ** 20
    print("k_* = %s, cover up to Im t = %.6f (theta <= %s)" % (ks.str(12), top, (n.sqrt() * hup / ks).str(8)))

    def start(t):
        """State at t inside the series disc, normalised X = 1, mu = 1."""
        k = ks * (1 + e * acb(t))
        assert abs(k) < r
        q = -k * k
        pv, beta = pval(q), 1 + bval(q)
        v = k * pv * ks / n                      # V/V_*, V_* = n/k_*
        lam = n * v.log()
        J = n.sqrt() * beta / (1 + e * acb(t))
        out = (t, acb(1), J.log(), lam)
        assert all(z.is_finite() for z in out[1:]), "start %s %s" % (t, v)
        return out

    ea, ka, ra = e, ks, r
    tA = math.floor(float(((hlo / 100 / ks - 1) / e).lower()) * 1024) / 1024
    TR, x, w, cols, disks, wmin = 4.5, tA, 0.02, 0, 0, 1.0
    L.N, L.THETA = 24, 0.2                             # Taylor order for the columns
    L.f0 = lambda e, lam: ((e * e * lam).exp() - 1) / e
    if len(sys.argv) > 2:                   # resume: columns to the left were covered by an earlier run
        x = float(sys.argv[2])
    stop = float(sys.argv[3]) if len(sys.argv) > 3 else TR
    first = x
    real_state = start(0j)
    while x < stop:
        w = math.floor(min(w, stop - x) * 2 ** 20) / 2 ** 20
        # base height of this column: the rectangle [x, x+w] x [0, y0] must lie in the series disc
        kr = ks * (1 + e * arb(x + w))
        if kr < r * arb("0.999"):
            y0 = float(((r * arb("0.999")) ** 2 - kr * kr).sqrt().lower() / (ks * e))
            y0 = math.floor(max(0.0, y0) * 2 ** 16) / 2 ** 16
            st = start(complex(x, y0))
        else:
            y0 = 0.0
            st = L.segment(real_state, complex(x, 0.0), e, acb(1), [0])
        y, h, ok, used, cur = y0, 0.203 * w, True, 0, st
        while y < top:
            hq = math.floor(min(h, top - y) * 2 ** 30) / 2 ** 30
            pad = math.ceil(max(math.hypot(hq, w), hq / L.THETA) * 1.001 * 2 ** 30) / 2 ** 30
            # rad = pad is certified as a disc of existence; it contains [x, x+w] x [y, y+hq]
            new = L.step(cur, complex(0, hq), e, acb(1), pad) if hq > 0 else None
            if new:
                cur = new
                y += hq
                used += 1
                h *= 1.3
            else:
                h *= 0.8
                if h < 0.08 * w:
                    ok = False
                    break
        if not ok:
            w *= 0.7
            if w < 2 ** -19:
                sys.exit("FAILED: column width underflow at x = %.6f" % x)
            continue
        if cols % 10 == 0:
            print('  x %.5f width %.2e discs %d' % (x, w, used), flush=True)
        cols, disks, wmin, x = cols + 1, disks + used, min(wmin, w), x + w
        w *= 1.3
    L.N, L.THETA = C.N, C.THETA
    print("COVERED columns x in [%.9f, %.9f]: columns %d, discs %d, smallest width %.2e" % (first, x, cols, disks, wmin))
    if x < TR:
        sys.exit(0)
    # The decimal is not a double: the tail step is done on a cell of doubles that contains it.
    below, above = math.nextafter(float(name), 0), math.nextafter(float(name), 99)
    assert arb(below) < n < arb(above)
    K, parts, *_ = C.certify(below, above, 1.02 + 3.677j)
    print("tail step verified (%.4f)" % float(parts["tail"].upper()))
    print("CERTIFIED (H) at n = %s" % name)
