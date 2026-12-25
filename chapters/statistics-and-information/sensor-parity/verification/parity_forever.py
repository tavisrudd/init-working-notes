"""Ball-arithmetic certificate for two explicit pairs of sensors (thm:parity-example and ex:ten-thousand).

Replay:  uv run --no-project --with python-flint==0.9.0 python parity_forever.py 400        (about a second)

Part A.  Sensor X: symmetric flip with error p.  Sensor Y: blank with probability g0, otherwise flip with error p1.
  Both have the same Bhattacharyya coefficient rho.  F_n is the equivocation in bits after n reads.
  1. For n <= n0:  sign(F_n(X) - F_n(Y)) = (-1)^n is checked in ball arithmetic, 128 bits.
  2. For n >  n0:  the explicit bounds of lem:parity-tail are evaluated once at n0; they are monotone in n.
Part B.  Flip with error 1/10000 against a sensor that is blank with probability 1/71: signs for n <= 40.
The values are transcendental sums, so ball arithmetic is needed; this uses FLINT (Arb), LGPL.
"""
import sys
from flint import arb, fmpq, ctx
ctx.prec = 128
n0 = int(sys.argv[1]) if len(sys.argv) > 1 else 400
A = lambda a, b=1: arb(fmpq(a, b))
LOG2 = arb(2).log()

def h(x):
    return -(x*x.log() + (1-x)*(1-x).log())/LOG2

def phi(L, j):
    """phi(jL) = cosh(jL/2) h(1/(1+e^{jL})) in bits, j >= 0."""
    if j == 0: return arb(1)
    x = L*j
    # log(1+e^x) = x + log(1+e^-x);   h = [log(1+e^x) - x e^x/(1+e^x)] / log 2
    t = (-x).exp()
    val = (t.log1p() + x*t/(1+t))/LOG2
    return (x/2).cosh()*val

def flips(rho, L, N):
    """F_n / rho^n for the flip sensor, n = 0..N: E phi(L T_n), T_n the simple walk."""
    ph = [phi(L, j) for j in range(N+1)]
    out = []
    row = [arb(1)]                       # row[k] = P(T_n = n-2k)
    for n in range(N+1):
        out.append(sum((row[k]*ph[abs(n-2*k)] for k in range(n+1)), arb(0)))
        new = [row[0]/2] + [(row[k]+row[k-1])/2 for k in range(1, n+1)] + [row[n]/2]
        row = new
    return out

def part_A(p, p1, g0):
    P, P1, G0 = A(*p), A(*p1), A(*g0)
    # exact equality of the coefficients, in rationals (squares are checked)
    from fractions import Fraction as Q
    from math import isqrt
    def rsqrt(q):
        a, b = isqrt(q.numerator), isqrt(q.denominator); assert a*a == q.numerator and b*b == q.denominator; return Q(a, b)
    r = 2*rsqrt(Q(*p)*(1-Q(*p))); r1 = 2*rsqrt(Q(*p1)*(1-Q(*p1))); g = Q(*g0)
    assert r == g + (1-g)*r1
    beta = g/r
    print("rho =", r, " blank share beta = g0/rho =", beta)
    rho, be = A(r.numerator, r.denominator), A(beta.numerator, beta.denominator); c = 1-be
    L, L1 = ((1-P)/P).log(), ((1-P1)/P1).log()
    X, Yk = flips(rho, L, n0), flips(rho, L1, n0)
    worst = None
    pw = [arb(1)]
    for n in range(n0+1):
        if n:
            pw = [pw[0]*be] + [pw[k]*be + pw[k-1]*c for k in range(1, n)] + [pw[n-1]*c]
            Y = sum((pw[k]*Yk[k] for k in range(n+1)), arb(0))
            d = (X[n]-Y)*(-1)**n*arb(n).sqrt()
            assert d > 0, (n, d)
            if n <= 6: print(f"  n={n}: F_n(X)={float((X[n]*rho**n).mid()):.9f}  F_n(Y)={float((Y*rho**n).mid()):.9f}")
            if worst is None or d.lower() < worst[0]: worst = (d.lower(), n)
    print(f"  signs (-1)^n verified for 1 <= n <= {n0}; least margin sqrt(n)|X_n-Y_n|/rho^n = {float(worst[0].mid()):.5f} at n={worst[1]}")
    # tail: all quantities multiplied by sqrt(n)
    J = 120
    def tail(L, q):   # sum_{j>=J} j^q phi(jL) <= sum j^q (1+jL)*2 e^{-jL/2}/log2 , bounded by a geometric series with ratio <= e^{-L/4}
        first = arb(J)**q*(1+J*L)*2*(-J*L/2).exp()/LOG2
        return first/(1-(-L/4).exp())
    def s(L, sel, q=0):
        v = sum((arb(j)**q*phi(L, j) for j in range(0 if q == 0 else 1, J) if sel(j)), arb(0))
        return v, tail(L, q)
    pi = arb.pi()
    n = arb(n0)
    # flip sensor
    od, t = s(L, lambda j: j % 2 == 1);  X_odd_up = 2*(od+t)*(2/pi).sqrt()
    m = n0//2
    from math import comb
    X_even_lo = arb(0); N = 2*m                      # P(T_N=j)/P(T_N=0) increases with N
    for j in range(0, 60, 2):
        X_even_lo += (1 if j == 0 else 2)*phi(L, j)*A(comb(N, m+j//2), comb(N, m))
    X_even_lo *= (2/pi).sqrt()*(n/(n+1)).sqrt()
    # blank/flip sensor
    a0, t0 = s(L1, lambda j: True); Phi0lo, Phi0up = 2*a0-1, 2*a0-1+2*t0
    a2, t2 = s(L1, lambda j: True, 2); Phi2 = 2*(a2+t2)       # sum over all j of j^2 phi(jL1)
    tau2 = A(1, 10); tau = tau2.sqrt()
    q = 1-2*c*tau2
    assert q > 2*c-1 and 2*c*tau2 < A(1, 2)
    bad = q**n0*n.sqrt()
    assert -q.log()*n0 > A(1, 2)                    # sqrt(n) q^n decreases beyond n0
    Y_even_up = Phi0up*((1/(1-tau2)).sqrt()/(2*pi*c).sqrt() + bad)
    k = 2*c*(1+2*c*tau2)                             # (1-x)^n >= exp(-k n t^2) on |t|<=tau
    gauss = (pi/k).sqrt() - (-k*n*tau2).exp()/(k*tau*n.sqrt())
    second = (pi/(2*c)).sqrt()/(4*c*n)*(1/(1-tau2)).sqrt()**3    # int t^2 e^{-2cnt^2} dt sqrt n, with weight
    Y_odd_lo = (Phi0lo*gauss - 2*Phi2*second)/pi - Phi0up*bad
    print("  tail bounds, times sqrt(n)/rho^n, valid for all n >=", n0)
    print("   odd  n: X <=", X_odd_up.str(6), " <  Y >=", Y_odd_lo.str(6)); assert X_odd_up < Y_odd_lo
    print("   even n: Y <=", Y_even_up.str(6), " <  X >=", X_even_lo.str(6)); assert Y_even_up < X_even_lo
    print("  VERIFIED: X is the better sensor for odd n, Y for even n, for every n >= 1")

def part_B(p, e, N=40):
    P, E = A(*p), A(*e); L = ((1-P)/P).log(); rho = 2*(P*(1-P)).sqrt()
    X = flips(rho, L, N); s = ''
    for n in range(1, N+1):
        d = X[n]*rho**n - E**n
        s += '+' if d > 0 else '-' if d < 0 else '?'
    assert '?' not in s
    print("flip error", p, "against blank probability", e, ": sign(F_n(flip)-F_n(blank)), n = 1..", N); print(" ", s)

part_A((1, 50), (1, 65), (11, 245))
part_B((1, 10000), (1, 71))
