"""Exact symbolic checks for the two models with four coplanar null lines. No proof uses them: the text compares one minor by hand.
For G_5 and G_6 it expands the equations, all maximal minors of DG against the complementary minors of the gradients (factor +-2 with
one common sign pattern), solves for the null lines and tests the rank of DG there.
Run: see README.md."""
from itertools import combinations

import sympy as sp

X = x1, x2, x3, w = sp.symbols('x1 x2 x3 w')
a1, a2, a3, b, p1, p2 = sp.symbols('a1 a2 a3 b p1 p2')
c1, c2 = x1**2 - x3**2, x2**2 - x3**2
models = {
    'G_5': ((w*x1, w*x2, w*x3, c1, c2), (a1, a2, a3, p1, p2), ((a1**2 - a3**2)*p2 - (a2**2 - a3**2)*p1,), 5),
    'G_6': ((w*x1, w*x2, w*x3, w**2, c1, c2), (a1, a2, a3, b, p1, p2), (b*p1 - a1**2 + a3**2, b*p2 - a2**2 + a3**2), 4)}
coplanar = [(1, s, t, 0) for s in (1, -1) for t in (1, -1)]
for name, (G, z, f, lines) in models.items():
    at = dict(zip(z, G))
    assert all(sp.expand(g.subs(at, simultaneous=True)) == 0 for g in f)
    D = sp.Matrix([[sp.diff(g, v) for v in X] for g in G])
    grad = sp.Matrix([[sp.diff(h, v).subs(at, simultaneous=True) for v in z] for h in f])
    n, factors = len(z), set()
    for rows in combinations(range(n), 4):
        rest = [r for r in range(n) if r not in rows]
        left = sp.expand(D.extract(list(rows), range(4)).det() * (-1)**sum(rows))
        right = sp.expand(grad.extract(range(len(f)), rest).det())
        if right == 0:
            assert left == 0
        else:
            q = sp.cancel(left/right)
            factors.add(q)
    assert len(factors) == 1 and abs(factors.copy().pop()) == 2
    pts = coplanar + ([(0, 0, 0, 1)] if name == 'G_5' else [])
    assert len(pts) == lines
    for p in pts:
        s = dict(zip(X, p))
        assert all(g.subs(s) == 0 for g in G) and D.subs(s).rank() == 3
    # all null lines: charts w = 1, then w = 0 with x1 = 1, then w = x1 = 0
    found = len(sp.solve([g.subs(w, 1) for g in G], [x1, x2, x3], dict=True)) if name == 'G_5' else 0
    found += len(sp.solve([g.subs({w: 0, x1: 1}) for g in G if g.subs({w: 0, x1: 1}) != 0], [x2, x3], dict=True))
    assert sp.solve([g.subs({w: 0, x1: 0}) for g in G if g.subs({w: 0, x1: 0}) != 0], [x2, x3], dict=True) == [{x2: 0, x3: 0}]
    assert found == lines
    print(name, ': equations hold; all minors have the common factor', *factors, ';', lines, 'null lines, all nondegenerate')
print('all checks passed')
