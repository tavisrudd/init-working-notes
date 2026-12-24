"""Certificate checker, independent of sampler.rs. It draws no samples.

  check_atlas.py atlas            proves the atlas inequalities of both models in ball arithmetic or exactly,
                                  and a lower bound for the acceptance probability of the circle, for all n >= 0
  check_atlas.py evidence FILE    for each JSON line of `sampler evidence`: recomputes the envelope mass E_n from the tangent
                                  points in ball arithmetic, and compares E_n A/M with Z(n). For the circle Z(n) is a rigorous
                                  enclosure, for rrr without data a quadrature in 30 digits without an error bound.
  check_atlas.py path FILE        compares the counted changes of `sampler path` with the integral of half the mean difference of K

Needs python-flint and sympy: uv run --with python-flint --with sympy python check_atlas.py ...
"""
import json
import sys
from fractions import Fraction as F

from flint import acb, arb, ctx, fmpq

ctx.prec = 128
q = lambda a, b=1: arb(fmpq(a, b))


def ball(a, b):
    """the ball that covers [a,b], for rationals a<=b"""
    m, r = (a + b) / 2, (b - a) / 2
    return arb(fmpq(m.numerator, m.denominator)) + arb(0, 1) * arb(fmpq(r.numerator, r.denominator))


def rng(f, a, b, n=256):
    """bounds for f on [a,b] by subdivision: returns lower, upper as arb"""
    lo = hi = None
    for i in range(n):
        v = f(ball(a + (b - a) * F(i, n), a + (b - a) * F(i + 1, n)))
        l, u = v.lower(), v.upper()
        lo = l if lo is None or l < lo else lo
        hi = u if hi is None or u > hi else hi
    return lo, hi


# ---------------------------------------------------------------- circle: K = 32 w^4 (1-w) e^{3-6w}, w = sin^2(x/2), rho = e^{-7 cos x/2}
ETA = q(7, 2)
K = lambda w: 32 * w**4 * (1 - w) * (3 - 6 * w).exp()
flat_unit = lambda w: 32 * (1 - w) * (3 - 6 * w).exp() / 65536          # K / u^8,  sin(x/2) = u/4
quad_unit = lambda w: 2 * (1 - w)**4 * (6 * w - 3).exp()                # K / u^2,  cos(x/2) = u/4, w = cos^2(x/2)
flat_amp = lambda w: (-ETA * (1 - 2 * w)).exp() / (1 - w).sqrt()        # 2 * rho * dx/du
quad_amp = lambda w: (ETA * (1 - 2 * w)).exp() / (1 - w).sqrt()
mid_amp = lambda w: (-ETA * (1 - 2 * w)).exp() / (w * (1 - w)).sqrt() / 8


def circle():
    """charts as (q, kappa, c, A+), a = 1 in all of them, with the constants that sampler.rs uses"""
    x = q(1, 16)
    out = [(8, arb(0), flat_unit(x), flat_amp(x)), (2, arb(0), quad_unit(arb(0)), quad_amp(arb(0)))]
    for j in range(1, 15):
        a, b = q(j, 16), q(j + 1, 16)
        k = K(a) if (K(a) < K(b)) else K(b)
        s = a * (1 - a) if (a * (1 - a) < b * (1 - b)) else b * (1 - b)
        out.append((0, k, arb(0), (-ETA * (1 - 2 * b)).exp() / s.sqrt() / 8))
    return out


def J(a, qq, N):
    """int_0^1 x^{a-1} e^{-N x^q} dx, q>0"""
    s = arb(a) / qq
    return 1 / arb(a) if N == 0 else N**(-s) * arb.gamma_lower(N, s) / qq


def env(n):
    n = arb(n)
    return sum((A * (-n * k).exp() * (J(1, qq, n * c) if qq else 1) for qq, k, c, A in circle()), arb(0))


def zcircle(n):
    """enclosure of Z(n) = 2 int_0^pi rho e^{-nK} dx, split at pi/2; the distance to the well, 0 or pi, is 4 atan(e^v)"""
    name, n = n, acb(n)
    end = (arb(2).sqrt() - 1).log()                                    # 4 atan(e^end) = pi/2
    total, B = acb(0), 60
    for sign in (1, -1):
        def g(v, _):
            e = v.exp()
            w = (2 * e / (1 + e * e))**2                                # sin^2 of half the distance
            c = 1 - 2 * w
            k = 32 * (3 * sign * c).exp() * (w**4 * (1 - w) if sign == 1 else (1 - w)**4 * w)
            return 2 * (-sign * acb(ETA) * c - n * k).exp() * 4 * e / (1 + e * e)
        cuts = [arb(i) / 4 for i in range(-4 * B, -3)] + [end]
        for a, b in zip(cuts, cuts[1:]):
            total += acb.integral(g, acb(a), acb(b), rel_tol=arb(2)**-60, abs_tol=arb(2)**-90)
    tail = 2 * 8 * arb(-B).exp() * ETA.exp()                            # distance below 4 e^{-60}, at both wells
    z = total.real + arb(0, 1) * tail
    if not z.rad() < z.mid() / 10**8:
        sys.exit(f'enclosure of Z({name}) too wide: {z}')
    return z


def atlas():
    ch = circle()
    ok = []

    def test(name, cond):
        ok.append(bool(cond))
        print(('ok  ' if cond else 'BAD ') + name)
    x = F(1, 16)
    slack = 1 + q(1, 10**9)
    # monotone functions: the sign of the logarithmic derivative, in balls
    lo, hi = rng(lambda w: -1 / (1 - w) - 6, F(0), x)
    test('flat well: K/u^8 decreasing in w, so K >= c u^8 with c the value at w = 1/16', hi < 0)
    lo, hi = rng(lambda w: 7 + 1 / (2 * (1 - w)), F(0), x)
    test('flat well: amplitude increasing, maximum at w = 1/16', lo > 0)
    lo, hi = rng(lambda w: 6 - 4 / (1 - w), F(0), x)
    test('quadratic well: K/u^2 increasing in w, minimum at w = 0', lo > 0)
    lo, hi = rng(lambda w: -7 + 1 / (2 * (1 - w)), F(0), x)
    test('quadratic well: amplitude decreasing, maximum at w = 0', hi < 0)
    # d log K/dw = (6w^2 - 11w + 4)/(w(1-w)): positive left of 1/2, negative right of it on [1/2, 1]
    p = lambda w: 6 * w * w - 11 * w + 4
    test('K has its only critical point in (0,1) at w = 1/2, with K = 1', 6 * F(1, 4) - F(11, 2) + 4 == 0 and p(F(4, 3)) == 0 and (K(q(1, 2)) - 1).contains(0))
    good = True
    for j in range(1, 15):
        _, k, _, A = ch[j + 1]
        lo, hi = rng(K, F(j, 16), F(j + 1, 16), 4096)
        lo2, hi2 = rng(mid_amp, F(j, 16), F(j + 1, 16), 4096)
        good &= bool(lo >= k * q(998, 1000)) and bool(hi2 <= A * q(1002, 1000))   # sanity; the proof is unimodality
    test('middle charts: kappa and A+ agree with a subdivision to 0.2 percent (exact by unimodality and monotone factors)', good)
    # acceptance: good charts have r_i = min(A)/A+ * (c/C)^lambda
    r1 = flat_amp(arb(0)) / flat_amp(q(1, 16)) * (flat_unit(q(1, 16)) / flat_unit(arb(0)))**q(1, 8)
    r2 = quad_amp(q(1, 16)) / quad_amp(arb(0)) * (quad_unit(arb(0)) / quad_unit(q(1, 16)))**q(1, 2)
    print('     flat well accepts with probability at least', r1.str(8), ' quadratic well', r2.str(8))
    r = r1 if r1 < r2 else r2
    grid = [F(0)] + [F(6, 5)**i / 4 for i in range(0, 60)]
    ok.append(True)
    best = None
    for a, b in zip(grid, grid[1:]):
        v = zcircle(fmpq(b.numerator, b.denominator)) / env(fmpq(a.numerator, a.denominator))
        best = v if best is None or v < best else best
    n1 = grid[-1]
    N1 = arb(fmpq(n1.numerator, n1.denominator))
    rest = sum((A * (-N1 * k).exp() for qq, k, c, A in ch if qq == 0), arb(0))
    goodmass = ch[1][3] * J(1, 2, N1 * ch[1][2])
    kmin = min((k for qq, k, c, A in ch if qq == 0), key=lambda z: float(z.mid()))
    test(f'n^(1/2) e^(-n kappa) decreases for n >= {float(n1):.0f}', bool(kmin * N1 > 1))
    tail = r / (1 + rest / goodmass)
    print('     acceptance on [0, %.0f] at least %s, beyond at least %s' % (float(n1), best.str(6), tail.str(6)))
    test('acceptance probability of the circle at least 0.55 for every n >= 0', bool(best > q(55, 100)) and bool(tail > q(55, 100)))
    # ------------------------------------------------ rrr: identities, exactly
    import sympy as S
    s, t, g, z, y = S.symbols('s t g z y', positive=True)
    dens = lambda ss, tt, r1_, r2_: 48 * ss**3 * (1 - tt**2) * r1_ * r2_
    KK = lambda ss, tt, r1_, r2_: ss**2 * (r1_**2 + tt**2 * r2_**2) / 2
    D = 1 + t**2 * z**2
    G = 1 + z**2
    sect = {
        'rho1 <= t rho2': ((s, t, t * z * g / S.sqrt(D), g / S.sqrt(D)), (s, t, g, z), s**3 * t**2 * g**3 * z, 48 * (1 - t**2) / D**2, s**2 * t**2 * g**2, G / D / 2, S.Rational(1, 2)),
        't rho2 <= rho1 <= rho2': ((s, z * y, z * g / S.sqrt(G), g / S.sqrt(G)), (s, z, g, y), s**3 * z**2 * g**3, 48 * (1 - z**2 * y**2) / G**2, s**2 * z**2 * g**2, (1 + y**2) / G / 2, S.Rational(1, 4)),
        'rho2 <= rho1': ((s, t, g / S.sqrt(G), z * g / S.sqrt(G)), (s, g, t, z), s**3 * g**3 * z, 48 * (1 - t**2) / G**2, s**2 * g**2, D / G / 2, S.Rational(1, 4)),
    }
    total = 0
    for name, (m, v, mono, amp, kmono, unit, c) in sect.items():
        jac = S.Matrix(m).jacobian(v).det()
        test(f'rrr, {name}: Jacobian', S.simplify(jac**2 * dens(*m)**2 - (mono * amp)**2) == 0)
        test(f'rrr, {name}: loss', S.simplify(KK(*m) - kmono * unit) == 0)
        # unit >= c on [0,1]^k: numerator of unit - c, written in the squares, has a sign; checked at the corners because it is multi-affine
        num = S.numer(S.together(unit - c))
        num2 = S.numer(S.together(1 - unit))
        sy = [w for w in (t, z, y) if num.has(w) or num2.has(w)]
        X = S.symbols('X0:3')
        P = [S.Poly(e.subs({w: S.sqrt(a) for w, a in zip(sy, X)}), *X[:len(sy)]) for e in (num, num2)]
        aff = all(max(mm) <= 1 for e in P for mm in e.monoms())
        import itertools
        cor = all(e.eval(dict(zip(X, co))) >= 0 for e in P for co in itertools.product((0, 1), repeat=len(sy)))
        test(f'rrr, {name}: {c} <= K/x^q <= 1', aff and cor)
        e = mono * amp
        for w in {'rho1 <= t rho2': (z, t), 't rho2 <= rho1 <= rho2': (y, z), 'rho2 <= rho1': (t, z)}[name] + (s, g):
            e = S.integrate(S.apart(S.factor(S.together(e)), w), (w, 0, 1))
        total += e
    test('rrr: the three charts carry the whole prior mass', S.simplify(total - 1) == 0 or abs(S.N(total - 1, 40)) < 1e-30)
    print(sum(ok), 'of', len(ok), 'tests passed')
    sys.exit(not all(ok))


# ---------------------------------------------------------------- evidence
def cube_env(a, qs, t0, N):
    """envelope mass of int x^{a-1} e^{-N x^q}, from the tangent point"""
    idx = [i for i in range(len(a)) if qs[i]]
    lam = min(F(a[i], qs[i]) for i in idx)
    m = sum(F(a[i], qs[i]) == lam for i in idx)
    de = [F(a[i], qs[i]) - lam for i in idx if F(a[i], qs[i]) > lam]
    t = arb(t0)
    de = [arb(fmpq(d.numerator, d.denominator)) for d in de]
    h = t**(m - 1)
    th = arb(m - 1) / t
    for d in de:
        h *= (1 - (-d * t).exp()) / d
        th += d / ((d * t).exp() - 1)
    lamb = arb(fmpq(lam.numerator, lam.denominator)) - th
    assert lamb > 0
    mass = 1 / lamb if N == 0 else N**(-lamb) * arb.gamma_lower(N, lamb)
    out = h * (-th * t).exp() * mass
    for i in range(len(a)):
        out /= qs[i] if qs[i] else a[i]
    for i in range(2, m):
        out /= i
    return out


RRR = [((4, 3, 4, 2), (2, 2, 2, 0), q(1, 2)), ((4, 3, 4, 1), (2, 2, 2, 0), q(1, 4)), ((4, 4, 1, 2), (2, 2, 0, 0), q(1, 4))]


def zrrr(n):
    """Z(n) of rrr without data: 12 int int s^3 (1-t^2) G, G = int_0^1 e^{-au} (1-e^{-b(1-u)})/b du, a = n s^2/2, b = a t^2"""
    import mpmath as mp
    mp.mp.dps = 30
    L = mp.log(n + 1) + 12
    P = lambda k: mp.gauss_quadrature(k, 'legendre')
    xs, ws = P(24)

    def inner(a, t):
        b = a * t * t
        if a == 0:
            return mp.mpf(1) / 2
        if b < mp.mpf(10)**-8:   # b -> 0: int e^{-au}(1-u) du - b/2 int e^{-au}(1-u)^2 du
            e = mp.exp(-a)
            if a < mp.mpf(10)**-6:
                return mp.mpf(1) / 2 - a / 6 - b / 6
            i1 = (a - 1 + e) / a**2
            i2 = (a * a - 2 * a + 2 - 2 * e) / a**3
            return i1 - b / 2 * i2
        r = (mp.expm1(-b) - mp.expm1(-a)) / (a - b) if a != b else mp.exp(-a)
        return (-mp.expm1(-a) / a - r) / b
    pan = 14
    nodes = []
    for i in range(pan):
        l, h = L * i / pan, L * (i + 1) / pan
        nodes += [((l + h) / 2 + (h - l) / 2 * x, (h - l) / 2 * w) for x, w in zip(xs, ws)]
    tot = mp.mpf(0)
    ex = [(mp.exp(-v), w) for v, w in nodes]
    for s, w1 in ex:
        a = mp.mpf(n) * s * s / 2
        if s**4 < mp.mpf(10)**-26:
            continue
        for t, w2 in ex:
            tot += w1 * w2 * s**4 * t * (1 - t * t) * inner(a, t)
    return 12 * tot


def evidence(path):
    bad = 0
    for line in open(path):
        r = json.loads(line)
        n = F(r['n'])
        nn = arb(fmpq(n.numerator, n.denominator))
        eta = arb(r['eta'])
        f = arb(1)
        if r['h2']:
            f = (arb(r['h2']) / (2 * eta)).exp()
        if r['model'] == 'circle':
            E = env(fmpq(n.numerator, n.denominator))
            z = zcircle(fmpq(n.numerator, n.denominator))
            kind, zv = 'enclosure', float(z.mid())
        else:
            N = nn * (1 - eta)
            E = f * 48 * sum((cube_env(a, qs, t0, N * c) for (a, qs, c), t0 in zip(RRR, r['t0'])), arb(0))
            zv, kind = (None, 'no second value') if r['h2'] else (float(zrrr(float(n))), 'quadrature')
        same = abs(float(E.mid()) / r['E'] - 1) < 1e-9 and E.rad() < E.mid() / 10**9
        p = r['A'] / r['M']
        zhat = float(E.mid()) * p
        score = None if zv is None else (zhat / zv - 1) / ((1 - p) / (p * r['M']))**.5
        ok = same and (score is None or abs(score) < 4.5)
        bad += not ok
        print(('ok ' if ok else 'BAD'), r['model'], f"n={r['n']:g} M={r['M']} accepted={p:.4f} E_nA/M={zhat:.6e}",
              f"Z={zv:.10e} ({kind}) deviation {score:+.2f} standard errors" if zv else f"h^2={r['h2']:.3f}")
    print('all lines in order' if not bad else f'{bad} bad lines')
    sys.exit(bool(bad))


def path(name):
    """expected changes per level in the limit: log 2 / B(lambda, 1/2)"""
    import math
    bad = 0
    for line in open(name):
        r = json.loads(line)
        if r['model'] == 'rrr':
            want, got = math.log(2) * 2 / math.pi, r['jumps_per_level'][25:]
        else:                                                   # quadratic well alone, before the flat well enters
            want, got = math.log(2) / math.pi, r['jumps_per_level'][9:15]
        mean = sum(got) / len(got)
        se = (want / (len(got) * r['reps']))**.5
        ok = abs(mean - want) < 5 * se + 0.004
        bad += not ok
        print('ok ' if ok else 'BAD', r['model'], f'changes per doubling {mean:.4f}, limit log(2)/B(lambda,1/2) = {want:.4f}, standard error about {se:.4f}')
        if r['model'] == 'circle':
            zs = [(l, zcircle(2**l)) for l in (0, 10, 20, 30, 40)]
            for l, z in zs:
                x = r['Z_from_V'][l] / float(z.mid()) - 1
                ok = abs(x) < 5 / r['reps']**.5
                bad += not ok
                print('ok ' if ok else 'BAD', f'1/mean(V) at n=2^{l}: relative error {x:+.4f}, standard error {r["reps"]**-.5:.4f}')
    print('all in order' if not bad else 'BAD')
    sys.exit(bool(bad))


if __name__ == '__main__':
    {'atlas': lambda: atlas(), 'evidence': lambda: evidence(sys.argv[2]), 'path': lambda: path(sys.argv[2])}[sys.argv[1]]()
