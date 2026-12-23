"""Symbolic check used in the lemma on the density for three players.

With s = (x-8)(x+1)^2/(x-2)^3 and any solution P of s(1-s)P'' + (1-2s)P' - (2/9)P = 0, the function y = P(s(x))/(x-2) satisfies
    x(x+1)(x-8)y'' + (3x^2-14x-8)y' + (x-2)y = 0.
P'' is eliminated with the first equation, so the claim is that two rational functions of x, the coefficients of P and P',
vanish. The script also compares coefficients of x^(-n-1): the equation for y = sum c_n x^(-n-1) is Franel's recurrence
(n+1)^2 c_(n+1) = (7n^2+7n+2) c_n + 8n^2 c_(n-1). All arithmetic is exact.

Run: uv run --with sympy==1.14.0 python franel.py
"""
import sympy as sp

x, n, P0, P1 = sp.symbols("x n P0 P1")
s = (x - 8) * (x + 1) ** 2 / (x - 2) ** 3
P2 = (sp.Rational(2, 9) * P0 - (1 - 2 * s) * P1) / (s * (1 - s))


def derivative(e):
    return sp.diff(e, x) + (sp.diff(e, P0) * P1 + sp.diff(e, P1) * P2) * sp.diff(s, x)


y = P0 / (x - 2)
y1 = derivative(y)
y2 = derivative(y1)
residual = sp.expand(x * (x + 1) * (x - 8) * y2 + (3 * x**2 - 14 * x - 8) * y1 + (x - 2) * y)
print("coefficient of P :", sp.simplify(residual.coeff(P0)))
print("coefficient of P':", sp.simplify(residual.coeff(P1)))

# The operator applied to x^(-m-1), sorted by powers x^(-m), x^(-m-1), x^(-m-2).
term = x ** (-n - 1)
image = sp.expand(sp.simplify((x * (x + 1) * (x - 8) * sp.diff(term, x, 2) + (3 * x**2 - 14 * x - 8) * sp.diff(term, x)
                               + (x - 2) * term) / term))
up, same, down = (sp.factor(image.coeff(x, k)) for k in (1, 0, -1))
print("contributions of c_n to x^(-n), x^(-n-1), x^(-n-2):", up, ",", same, ",", down)
print("recurrence:", sp.expand(up.subs(n, n + 1) - (n + 1) ** 2) == 0, sp.expand(same + 7 * n**2 + 7 * n + 2) == 0,
      sp.expand(down.subs(n, n - 1) + 8 * n**2) == 0)
