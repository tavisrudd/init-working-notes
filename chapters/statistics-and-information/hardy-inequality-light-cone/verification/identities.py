"""Exact symbolic checks of identities in the chapter. No theorem rests on them.

A. Lemma "Separation of variables": sigma^2 Box on sigma^{2-n/2} cosh(t)^{-(n-2)/2} f(sigma,t) Y_l is minus (theta+1)^2 f + H_b f, b = l+n/2-2.
   Checked for n = 3..7, l = 0..3, f arbitrary.
B. n = 4: u = x1(|x'|^2-x0^2)/|x'|^3 solves Box u = 0 outside the light cone.
C. n = 3: u = x1 (|x'|^2-x0^2)^{3/4}/|x'|^2 satisfies Box u = (3/4) u/q.
D. The symbols: prod(l_j^2+c^2) = sum c^{2(r-k)} e_k(l^2) for r = 1..4; |(c+iv)^2+k|^2 = c^4+2c^2(v^2+k)+(k-v^2)^2 for real k.
E. Lemma "The hyperbolic Laplacian": the ground state with weight 1/(4d^2)+(n-2)(n-4)/(4 sinh^2 d), n = 3..8.
F. Lemma "Bound states": A*A = H_b+b^2 and AA* = H_{b-1}+b^2, b arbitrary.
Replay: uv run --no-project --python 3.14 --with sympy==1.14.0 python identities.py
"""
from itertools import combinations
import sympy as sp
s, t = sp.symbols('s t', positive=True)
f = sp.Function('f')(s, t)
for n in range(3, 8):
    for l in range(4):
        R = sp.Rational(n - 2, 2)
        u = s**(2 - sp.Rational(n, 2)) * sp.cosh(t)**(-R) * f
        # Box = -(d_s^2+(n-1)/s d_s) + s^-2 (cosh^{-(n-2)} d_t cosh^{n-2} d_t + l(l+n-3)/cosh^2) on Y_l
        B = -(sp.diff(u, s, 2) + (n - 1) / s * sp.diff(u, s)) + s**-2 * (sp.diff(u, t, 2) + (n - 2) * sp.tanh(t) * sp.diff(u, t) + l * (l + n - 3) / sp.cosh(t)**2 * u)
        th = lambda g: s * sp.diff(g, s)
        g = th(f) + f
        g = th(g) + g
        a = l + R - 1
        rhs = -(g - (sp.diff(f, t, 2) + a * (a + 1) / sp.cosh(t)**2 * f))
        e = sp.simplify((s**2 * B / (s**(2 - sp.Rational(n, 2)) * sp.cosh(t)**(-R)) - rhs).rewrite(sp.exp))
        assert e == 0, (n, l, e)
print("A: conjugated operator checked for n = 3..7, l = 0..3")
# the polar form of Box itself, on test functions, n = 3
x0, x1, x2, x3 = sp.symbols('x0:4', real=True)
r3 = sp.sqrt(x1**2 + x2**2 + x3**2)
u = x1 * (r3**2 - x0**2) / r3**3
assert sp.simplify(sp.diff(u, x0, 2) - sum(sp.diff(u, v, 2) for v in (x1, x2, x3))) == 0
print("B: n = 4, Box u = 0 for u = x1(|x'|^2-x0^2)/|x'|^3")
r2 = sp.sqrt(x1**2 + x2**2)
S = r2**2 - x0**2
u = x1 * S**sp.Rational(3, 4) / r2**2
assert sp.simplify((sp.diff(u, x0, 2) - sp.diff(u, x1, 2) - sp.diff(u, x2, 2)) / u + sp.Rational(3, 4) / S) == 0
print("C: n = 3, Box u = -(3/4) u/(|x'|^2-x0^2)")
C0 = sp.symbols('C0', positive=True)
for r in range(1, 5):
    L = sp.symbols(f'l1:{r+1}')
    e = lambda k: sum(sp.prod([x**2 for x in c]) for c in combinations(L, k))
    assert sp.expand(sum(C0**(r - k) * e(k) for k in range(r + 1)) - sp.prod([x**2 + C0 for x in L])) == 0
v, k = sp.symbols('v k', real=True)
assert sp.expand((1 - v**2 + k**2)**2 + 4 * v**2 - (1 + 2 * (v**2 + k**2) + (k**2 - v**2)**2)) == 0
c, K = sp.symbols('c K', real=True)
assert sp.expand((c**2 - v**2 + K)**2 + 4 * c**2 * v**2 - (c**4 + 2 * c**2 * (v**2 + K) + (K - v**2)**2)) == 0
print("D: both remainder identities")
d = sp.symbols('d', positive=True)
for N in range(2, 8):
    p = sp.sinh(d)**(-sp.Rational(N - 1, 2)) * sp.sqrt(d)
    q = -(sp.diff(p, d, 2) + (N - 1) * sp.cosh(d) / sp.sinh(d) * sp.diff(p, d)) / p - sp.Rational((N - 1)**2, 4)
    assert sp.simplify((q - 1 / (4 * d**2) - sp.Rational((N - 1) * (N - 3), 4) / sp.sinh(d)**2).rewrite(sp.exp)) == 0
print("E: ground state weight on hyperbolic space, dimension 2..7")
b = sp.symbols('b', real=True)
g = sp.Function('g')(t)
A = lambda w: sp.diff(w, t) + b * sp.tanh(t) * w
As = lambda w: -sp.diff(w, t) + b * sp.tanh(t) * w
H = lambda w, b: -sp.diff(w, t, 2) - b * (b + 1) / sp.cosh(t)**2 * w
assert sp.simplify((As(A(g)) - H(g, b) - b**2 * g).rewrite(sp.exp)) == 0
assert sp.simplify((A(As(g)) - H(g, b - 1) - b**2 * g).rewrite(sp.exp)) == 0
assert sp.simplify(A(sp.cosh(t)**(-b))) == 0
print("F: factorisation of the Poeschl-Teller operator")
