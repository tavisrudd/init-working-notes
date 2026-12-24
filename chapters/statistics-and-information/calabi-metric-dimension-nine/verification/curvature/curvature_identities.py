"""Exact algebra behind the curvature section, in the letters of the chapter. Needs sympy.

Part 1 derives the curvature form of the tube metric from the radial equation alone. Part 2 expands each quantity that has to be
positive at a barrier. With m = n - 2 it is a quotient of polynomials in s and m. The program tests that no coefficient of the
numerator is negative, that all coefficients of the denominator are positive, and that the numerator has a term free of m. This
proves positivity for all real n >= 2 and s > 0. The last line is ALL PASSED if every test passes.
"""
import sys
import sympy as sp
n, s, d, m, ep, p, q, b, z, u, v = sp.symbols('n s delta m epsilon p q beta z u v')
bad = 0


def report(name, good):
    global bad
    bad += not good
    print(('passed  ' if good else 'FAILED  ') + name, flush=True)


def zero(name, expr):
    report(name, sp.simplify(expr) == 0)


def positive(name, expr):
    num, den = sp.fraction(sp.together(expr.subs(n, m + 2)))
    num, den = sp.Poly(sp.expand(num), s, m), sp.Poly(sp.expand(den), s, m)
    if den.coeffs()[0] < 0:
        num, den = -num, -den
    good = all(c > 0 for c in num.coeffs() + den.coeffs()) and any(e[1] == 0 for e in num.monoms())
    report(f'{name} ({len(num.terms())} coefficients)', good)


# 1. The curvature form. Here z = rP/n, phi = P/r, and Dr is r d/dr on functions of (z, beta).
def Dr(F):
    return sp.diff(F, z) * z * (1 + b) + sp.diff(F, b) * n * b * (1 + z - b)


f2 = b                                    # Y'' / phi
f3 = (b - 1) * f2 + Dr(f2)                # r Y''' / phi
f4 = (b - 1) * f3 + Dr(f3) - f3           # r^2 Y'''' / phi
g1 = b - 1                                # r phi' / phi
g2 = (b - 1) * g1 + Dr(g1) - g1           # r^2 phi'' / phi
a1, a2 = p / b, q                         # p = |sigma|, q = |T|, zeta = u + iv
form = f4 * a1**2 + g2 * a1 * a2 * (4 + 2 * u) + g1 * a2**2 * (2 + u**2 + v**2) \
    - ((f3 * a1 + g1 * a2 * u)**2 + (g1 * a2 * v)**2) / f2 - 4 * g1**2 * a1 * a2
W = (s + d) * (s - n * d) - (n + 1) * d
B = 1 + s + d
L1, L2, L3 = 3 * s * B - (n - 1) * W, s * B + W, s - (n + 1) * d
put = {b: B, z: (n + 2) * s / n}
zero('curvature form on v x v', (form * b).subs(put)
     - (L1 * p**2 + 2 * p * q * (2 * L2 + L3 * u) + q**2 * (B - 1) * (2 * B + u**2 + v**2)))
zero('Einstein equation L1 + (n-1) L2 = (n+2) s beta', L1 + (n - 1) * L2 - (n + 2) * s * B)
E = s * (1 + ep) * (1 - (n + 1) * ep) - (n + 2) * ep
rds = s * (2 + s * (1 + ep))
zero('equation for epsilon', (Dr(b).subs(put) - rds).subs(d, s * ep) - ep * rds - s * E)

# 2. Barriers epsilon = s/D, D = (n+1) s + b(s).
def Delta(c):
    D = (n + 1) * s + c
    return c * (D + s) - (n + 2) * D - (c - s * sp.diff(c, s)) * (2 + s + s**2 / D)


low = n + 2 + (2 * n + 6 + s) / (n * (1 + s))
up_, lo_ = s / ((n + 1) * s + n + 2), s / ((n + 1) * s + low)
zero('upper barrier, displayed polynomial', (-((n + 1) * s + n + 2) * Delta(n + 2)).subs(n, m + 2)
     - ((m + 4) * s**2 + (2 * m**2 + 14 * m + 24) * s + 2 * (m + 4)**2))
positive('lower barrier', Delta(low))
sub = {d: s * ep}
positive('W at the upper barrier', sp.cancel(W.subs(sub) / s).subs(ep, up_))
positive('3 s beta - (beta-1)(2 beta+1) at the upper barrier', sp.cancel((3 * s * B - (B - 1) * (2 * B + 1)).subs(sub) / s).subs(ep, up_))
positive('s beta - L3 - 2W at the lower barrier', sp.cancel((s * B - L3 - 2 * W).subs(sub) / s).subs(ep, lo_))
G2 = sp.cancel(((L1 - 2 * s * B) * (B - 1) - L3**2).subs(sub) / s**2)
zero('derivative of the first determinant', sp.diff(G2, ep) - (n**2 + 2 * (n**2 - 1) * ep + 2 * (n + 1) * (1 - (n + 1) * ep)
     + s * (1 + ep) * (n * (n - 1) * (1 + 3 * ep) - 2 * (n - 2))))
positive('first determinant at the lower barrier', G2.subs(ep, lo_))

# 3. The best constant at each point.
zero('W - beta delta = s E', (W - B * d).subs(sub) - s * E)
ga = sp.cancel(((L1 - 2 * B * (B - 1)) * (B - 1) - L3**2).subs(sub) / s**2)
zero('derivative of gamma', sp.diff(ga, ep) - ((n + 2) * (n - 4 * ep)
     + s * (n - 2) * ((n - 1) + 2 * (2 * n + 1) * ep + 3 * (n + 1) * ep**2)))
positive('gamma at the lower barrier', ga.subs(ep, lo_))
print('ALL PASSED' if not bad else f'{bad} PROBLEMS')
sys.exit(bool(bad))
