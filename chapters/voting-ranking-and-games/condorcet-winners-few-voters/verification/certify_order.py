#!/usr/bin/env python3
"""Ball-arithmetic proof that (-1)^r h^(r)(c) < 0 for one even r.   (needs python-flint)

h(x) = sqrt(x) G(a),  G(a) = sinh(a)^4/(sinh(a)cosh(a)-a),  1/x = a coth(a) - 1.
Substituting x = x(a) in Cauchy's formula and using h dx = -x^(5/2) sinh(a)^2 da,

   h^(r)(c)/r! = (1/2 pi i) oint F(a) (x(a)-c)^(-r-1) da,   F(a) = -x(a)^(5/2) sinh(a)^2,   c = x(ac), ac = 13/10.

Lemma "The disc" of the chapter: on |a-ac| <= 4/5 the map x is holomorphic and injective with Re x > 0.  So
g(a) = F(a) ((a-ac)/(x(a)-c))^(r+1) is holomorphic there and the coefficient wanted is the r-th Taylor coefficient of g at ac.
The N-point trapezoid rule on |a-ac| = 3/5 returns g_r + sum_{j>=1} g_{r+jN} (3/5)^{jN}, and
|g_n| <= M (4/5)^(-n), M = sup of |g| on |a-ac| = 4/5, bounded here by covering that circle with balls.
So the error is at most 2 M (4/5)^(-r) (3/4)^N.

usage: certify_order.py r [N] [bits]
Prints an enclosure of c^r h^(r)(c)/r! and the verdict.  The run is itself the certificate check.
"""
import sys
from flint import acb, arb, ctx, fmpq

r = int(sys.argv[1])
N = int(sys.argv[2]) if len(sys.argv) > 2 else 2 * r + 2000 + (2 * r + 2000) % 2
ctx.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 9500
assert r % 2 == 0 and N % 2 == 0
AC = arb(fmpq(13, 10))
R1, R2 = arb(fmpq(3, 5)), arb(fmpq(4, 5))


def x_and_F(a):
    s = a.sinh()
    x = s / (a * a.cosh() - s)
    return x, -(x ** 2 * x.sqrt()) * s * s


c = x_and_F(acb(AC))[0].real

# trapezoid sum; F and x are real on the real axis, so nodes come in conjugate pairs
tot = arb(0)
step = 2 * arb.pi() / N
for j in range(N // 2 + 1):
    w = R1 * (acb(0, 1) * step * j).exp()
    x, F = x_and_F(AC + w)
    tot += (1 if j in (0, N // 2) else 2) * (F * w * (1 / (x - c)) ** (r + 1)).real
tot /= N

# M on the outer circle, low precision, ball cover
work = ctx.prec
ctx.prec = 200
P = 4000
logM = None
for j in range(P):
    t = arb(2 * j + 1, 1) / P          # ball covering [2j, 2j+2]/P
    a = AC + R2 * (acb(0, 1) * arb.pi() * t).exp()
    x, F = x_and_F(a)
    v = F.abs_upper().log() + (r + 1) * (R2 / (x - c).abs_lower()).log()
    logM = v if logM is None else logM.max(v)
logerr = arb(2).log() + logM - r * R2.log() + N * arb(fmpq(3, 4)).log()
ctx.prec = work
err = logerr.exp()
val = arb(tot)
lo, hi = (val - err) * c ** r, (val + err) * c ** r
print('c =', c.str(15, radius=False), ' r =', r, ' N =', N, ' bits =', work)
print('log10 of the aliasing bound times c^r:', ((logerr + r * c.log()) / arb(10).log()).str(8, radius=False))
print('c^r h^(r)(c)/r! lies between', lo.str(12), 'and', hi.str(12))
print('CERTIFIED: (-1)^r h^(r)(c) < 0' if hi < 0 else ('certified positive' if lo > 0 else 'UNDECIDED'))
