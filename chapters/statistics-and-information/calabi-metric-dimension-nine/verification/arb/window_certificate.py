"""Real n in a window [N_LO, N_HI]: the loop of loop_certificate.py lies in the tube, so V is not holomorphic in |Im k| < h_n.
Here theta = sqrt(n) h/k_* and mu come from tube_ratio.py.
Replay:  uv run --with python-flint --with numpy --with scipy python window_certificate.py loop 9.76 11 0.0005
The endpoints are read as doubles. 9.71 as a double is slightly above 9.71, so a run that must contain 9.71 starts below it."""
import math
import sys

from flint import acb, arb, ctx

import loop_certificate as L
import tube_ratio as R

ctx.prec = 80
f0_small = L.f0
L.f0 = lambda e, lam: ((e * e * lam).exp() - 1) / e
qz = lambda x: math.floor(x * 2 ** 20) / 2 ** 20


def loop(nlo, nhi, guess):
    n = R.ball(nlo, nhi)
    mu, theta, _ = R.cell(nlo, nhi)
    e = 1 / n.sqrt()
    z = L.float_zero(float(e.mid()), float(mu.mid()), guess)
    lim = float(theta.lower()) * (1 - 1e-14)
    if lim <= z.imag:
        raise ArithmeticError("zero %s not below %.6f" % (z, lim))
    top = qz(z.imag + 0.55 * (lim - z.imag))
    assert top < lim
    cnt, ends = [0], []
    xl = qz(z.real - 0.25)
    assert 0 < xl < z.real, "paths must stay in Re t > 0, inside the half strip Re t > -1/e"
    for xs in (qz(z.real + 0.3), None):
        st = (0j, acb(1), acb(0), acb(0))
        pts = [complex(xs, 0), complex(xs, top), complex(xl, top)] if xs else [complex(xl, 0), complex(xl, top)]
        for p in pts:
            st = L.segment(st, p, e, acb(mu), cnt)
        ends.append(st)
    mono = ends[0][3] - ends[1][3]
    return mono.is_finite() and not mono.contains(acb(0)), z, top, lim, mono, cnt[0]


if __name__ == "__main__":
    a, hi, w = map(float, sys.argv[2:5])
    lo, guess, cells, nextp = a, 1.0229 + 3.677j, 0, a
    while a < hi:
        b = min(hi, a + w)
        try:
            ok, z, top, lim, mono, cnt = loop(a, b, guess)
            err = "contains 0: %s" % mono.str(4)
        except (ArithmeticError, AssertionError) as ex:
            ok, err = False, str(ex)
        if not ok:
            w /= 2
            if w < 1e-6:
                sys.exit("FAILED at n = %.6f: %s" % (a, err))
            continue
        guess, cells = z, cells + 1
        if a >= nextp or b == hi:
            print("n in [%.5f,%.5f] zero %.5f%+.5fi top %.5f theta >= %.5f difference %s steps %d"
                  % (a, b, z.real, z.imag, top, lim, L.box(mono), cnt), flush=True)
            nextp = a + (hi - lo) / 20
        a = b
        w *= 1.3
    print("CERTIFIED not holomorphic for all real n in [%s, %s]: cells %d" % (lo, hi, cells))
