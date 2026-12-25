"""Exact proof of the two polynomial inequalities used for the lemma "A triangle with slack".
Run: uv run --no-project --with sympy==1.14.0 python triangle_check.py      (about a second; the output must equal triangle_check.txt)

Notation: z = 1-b, w = 1-beta, and H(b,beta) = 1 - theta(1-b,1-beta), one of two rational functions in each chart.

J  For 0 < b <= 1/2, 0 <= rho <= beta <= 1/2, rho z <= b w and c = rho z/(b w + rho z):
      H(b,beta) - b/(1+2bc) - rho/(1+rho) - (beta-rho)/3 >= 0,
   with equality only if rho = beta = 0, or rho = beta = b, or rho = beta and b = 1/2, or rho = 0 and beta = b = 1/2.
K  For 0 < b <= 1/2, 0 <= beta <= 1/2 and rho = min(beta, b w/(5z)):
      H(b,beta) - b/(1+4b/5) - rho/(1+rho) - 2(beta-rho)/5 > 0.

Method. Charts from the unit cube (J: x,y,t) or square (K: x,y) cover the domain. In each chart the left side is a monomial times
p/q with polynomials p, q. All coefficients of p and q in the Bernstein basis are computed as fractions and found to be >= 0. Such a
polynomial is >= 0 on the cube and vanishes exactly on the faces on which all its coefficients vanish. For q there is no such face.
For p the faces are listed, and each is compared with the cases of equality above; b = 0 is outside the domain.
Trusted: the expansion of rational functions by sympy. As a test, p/q is compared with the left side at 125 rational points.
"""
import itertools
from fractions import Fraction as Q
from math import comb
import sympy as sp

V = sp.symbols('x y t')
CUBE = [(Q(0), Q(1))] * 3


def F(s):
    return 2 * s / (1 + s)


def quotient(function):
    """The function of x, y, t as monomial * p / q: exponents of the monomial, p, q as dictionaries {exponents: coefficient}."""
    n, d = (sp.Poly(part, *V) for part in sp.fraction(sp.factor(sp.together(function(*V)))))
    if d.eval(dict(zip(V, (sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(2, 7))))) < 0:
        n, d = -n, -d
    m = tuple(min(e[i] for e in n.monoms()) for i in range(3))
    p = {tuple(a - b for a, b in zip(e, m)): Q(int(c.p), int(c.q)) for e, c in n.terms()}
    q = {e: Q(int(c.p), int(c.q)) for e, c in d.terms()}
    value = lambda f, point: sum(c * point[0]**e[0] * point[1]**e[1] * point[2]**e[2] for e, c in f.items())
    for point in itertools.product([Q(i, 6) for i in range(1, 6)], repeat=3):
        assert value({m: 1}, point) * value(p, point) == value(q, point) * function(*point)
    return m, p, q


def zero_faces(p):
    """Checks that all Bernstein coefficients of p on the cube are >= 0. Returns the faces on which they all vanish."""
    deg = [max(e[i] for e in p) for i in range(3)]
    B = {i: sum((c * Q(comb(i[0], e[0]) * comb(i[1], e[1]) * comb(i[2], e[2]),
                       comb(deg[0], e[0]) * comb(deg[1], e[1]) * comb(deg[2], e[2]))
                 for e, c in p.items() if all(a <= b for a, b in zip(e, i))), Q(0))
         for i in itertools.product(*(range(d + 1) for d in deg))}
    assert min(B.values()) >= 0, 'a negative Bernstein coefficient'
    return [face for face in itertools.product((None, 0, 1), repeat=3)
            if all(v == 0 for i, v in B.items() if all(g is None or i[k] == g * deg[k] for k, g in enumerate(face)))]


def charts():
    """Name, chart (x,y,t) -> (b, beta, rho), and H in this chart."""
    def a(x, y, t):
        b = x / 2
        beta = b * y / (2 * (1 - b))
        return b, beta, t * beta
    def b(x, y, t):
        b = x / 2
        beta = b * (y + (1 - y) / (2 * (1 - b)))
        return b, beta, t * beta
    def c(x, y, t):
        beta = x / 2
        b = beta * (y + (1 - y) / (2 * (1 - beta)))
        return b, beta, t * b * (1 - beta) / (1 - b)
    def d(x, y, t):
        beta = x / 2
        b = beta * y / (2 * (1 - beta))
        return b, beta, t * b * (1 - beta) / (1 - b)
    first = lambda b, beta: 1 - (1 - b) / (1 + 2 * (1 - b) * beta)
    last = lambda b, beta: 1 - (1 - beta) / (1 + 2 * (1 - beta) * b)
    return [('beta <= b, 2(1-b)beta <= b', a, first), ('beta <= b <= 2(1-b)beta', b, lambda b, beta: F(b)),
            ('b <= beta <= 2(1-beta)b', c, lambda b, beta: F(beta)), ('b <= beta, 2(1-beta)b <= beta', d, last)]


def left_J(b, beta, rho, H):
    z, w = 1 - b, 1 - beta
    c = rho * z / (b * w + rho * z)
    return H(b, beta) - b / (1 + 2 * b * c) - rho / (1 + rho) - (beta - rho) / 3


def left_K(b, beta, rho, H):
    return H(b, beta) - b / (1 + 4 * b / 5) - rho / (1 + rho) - 2 * (beta - rho) / 5


def equality_J(b, beta, rho):
    zero = lambda f: sp.simplify(f) == 0
    half = sp.Rational(1, 2)
    return zero(b) or (zero(beta) and zero(rho)) or (zero(rho - beta) and (zero(beta - b) or zero(b - half))) \
        or (zero(rho) and zero(beta - half) and zero(b - half))


def report(name, function, allowed):
    m, p, q = quotient(function)
    assert not zero_faces(q), 'the denominator has a zero'
    faces = zero_faces(p)
    for face in faces:
        assert allowed(face), f'unexpected zero on the face {face}'
    text = lambda face: '(' + ','.join('*' if g is None else str(g) for g in face) + ')'
    print(f'{name}: factor x^{m[0]} y^{m[1]} t^{m[2]}, all coefficients of p and q >= 0, zeros of p:', ' '.join(map(text, faces)) or 'none')


def main():
    for name, chart, H in charts():
        def allowed(face):
            b, beta, rho = (sp.sympify(f).subs({v: g for v, g in zip(V, face) if g is not None}) for f in chart(*V))
            return equality_J(b, beta, rho)
        report('J, ' + name, lambda x, y, t: left_J(*chart(x, y, t), H), allowed)

    bound = lambda b, beta: b * (1 - beta) / (5 * (1 - b))      # rho in K, unless beta is smaller
    edge = lambda b: b / (5 * (1 - b) + b)                      # beta <= edge(b) iff beta <= bound(b, beta)
    first = charts()[0][2]
    def small(x, y, t):
        b = x / 2
        return left_K(b, y * edge(b), y * edge(b), first)
    def middle(x, y, t):
        b = x / 2
        beta = edge(b) + y * (b / (2 * (1 - b)) - edge(b))
        return left_K(b, beta, bound(b, beta), first)
    pieces = [('beta <= bw/(5z)', small), ('bw/(5z) <= beta, 2(1-b)beta <= b', middle)]
    for name, chart, H in charts()[1:]:
        def rest(x, y, t, chart=chart, H=H):
            b, beta, _ = chart(x, y, t)
            return left_K(b, beta, bound(b, beta), H)
        pieces.append((name, rest))
    for name, function in pieces:
        # Only b = 0 is allowed: x = 0 in the first three charts, x = 0 or y = 0 in the last one, where no zero occurs.
        report('K, ' + name, function, lambda face: face[0] == 0)
    print('all inequalities proved')


if __name__ == '__main__':
    main()
