"""Exact elimination for the theorem on constant squared holonomy (the statement marked with evidence in the text).

Setting, with the notation of the proof: 0 < t < 1, s = 1 - t = 2m^2 + m^3, theta = 1 - m^2/2, -1 < m < 0 or 0 < m < (sqrt5 - 1)/2.
Y is sqrt(t) times the determinant of w_1, w_2, w_3, where w_k = v_{0k}.

A  The ten signs r_{jkl}/rho on Z/5 are determined by the linear system in the text.
B  In both cases (theta_5 = theta, and theta_5 different) the values of xi satisfy the equation for each of the fifteen pairs.
C  The closure condition sum_l v_{1l} = 0, multiplied by w_1, ..., w_4. Each product is printed as a factorised polynomial in m and Y,
   up to a denominator that has no zero in the range. The two equations printed in the text for each case are among the factors, and
   the other factors have no zero in the range.
D  The last elimination in the text.

Run: uv run --no-project --with sympy==1.14.0 python -B check_holonomy.py   (a few seconds)
"""
import itertools as it

import sympy as sp

m, Y = sp.symbols('m Y')
s = 2*m**2 + m**3
t = 1 - s
theta = 1 - m**2/2
zero = lambda e: sp.cancel(sp.together(e)) == 0
eps = lambda j, k: 1 if (j - k) % 5 in (1, 4) else -1
upper = (sp.sqrt(5) - 1)/2


def in_range(root):
    return bool(root > -1) and bool(root < upper) and root != 0


def no_zero_in_range(factor):
    return not any(in_range(r) for r in sp.Poly(factor, m).real_roots())


# A
triples = list(it.combinations(range(5), 3))
solutions = 0
for signs in it.product((1, -1), repeat=10):
    r = dict(zip(map(frozenset, triples), signs))
    if all(eps(j, k) + sum(r[frozenset((j, k, l))] for l in range(5) if l not in (j, k)) == 0 for j, k in it.combinations(range(5), 2)):
        solutions += 1
        assert all(r[frozenset(c)] == eps(c[0], c[1])*eps(c[1], c[2])*eps(c[0], c[2]) for c in triples)
assert solutions == 1
inclusion = sp.Matrix(10, 10, lambda a, b: int(set(list(it.combinations(range(5), 2))[a]) <= set(triples[b])))
assert inclusion.det() != 0
print('A one solution for the signs; determinant of the inclusion matrix', inclusion.det())

# Synthemes as sets of three pairs of the points 0, ..., 4 and 5, where 5 stands for the point infinity.
pairs = [frozenset(p) for p in it.combinations(range(6), 2)]
synthemes = [frozenset(c) for c in it.combinations(pairs, 3) if len(frozenset().union(*c)) == 6]
totals = [frozenset(c) for c in it.combinations(synthemes, 5) if len(frozenset().union(*c)) == 15]
assert (len(synthemes), len(totals)) == (15, 6)
total0 = frozenset(frozenset(map(frozenset, ((5, a), ((a + 1) % 5, (a - 1) % 5), ((a + 2) % 5, (a - 2) % 5)))) for a in range(5))
assert total0 in totals
special = next(T for T in totals if T != total0 and frozenset(map(frozenset, ((5, 0), (1, 4), (2, 3)))) in T)

printed = {
    'five equal': [2*Y - m**3*(m + 1)*(2*m + 1), Y - 2*m**3*(m + 1)*(3*m + 4)],
    'four equal': [2*(m + 2)*Y - m**3*(2*m + 1)*(m**2 - 2),
                   (2*m**3 + 13*m**2 + 24*m + 14)*Y - 2*m**3*(6*m**5 + 29*m**4 + 49*m**3 + 28*m**2 - 6*m - 8)],
}
for name, A in (('five equal', 2*m**2), ('four equal', m**2*(2 + m)**2/(2 - m**2))):
    assert zero((m**2 - 2)*A**2 + (4*s - m**4)*A - 2*s**2)
    theta0 = A - theta
    theta5 = 2*m**2 - theta0
    assert zero(theta0 + 4*theta + theta5 - 4)
    value = {total0: theta0, special: theta5}
    xi = {g: sp.cancel(1 - sum(value.get(T, theta) for T in totals if g in T)) for g in synthemes}
    # B
    for p in pairs:
        through = [g for g in synthemes if p in g]
        assert zero(sum(xi[g] for g in through) + 1)
        first = next(g for g in through if g in total0)
        x1 = t - xi[first]
        x2, x3 = (t + xi[g] for g in through if g != first)
        assert zero((x1 + s)*x2*x3 - x1*((2 - s)*x1 - s**2))

    def syntheme(j, k, l):
        rest = [x for x in range(5) if x not in (j, k, l)]
        return frozenset(map(frozenset, ((5, j), (k, l), rest)))

    def inner(j, k, l):
        """Inner product of v_{jk} and v_{jl}."""
        return s if k == l else sp.cancel(xi[syntheme(j, k, l)] - t*eps(j, k)*eps(j, l))

    # C. The vectors w_1, w_2, w_3 are a basis and w_4 = -(w_1 + w_2 + w_3).
    gram = sp.Matrix(3, 3, lambda i, j: inner(0, i + 1, j + 1))
    assert zero(gram.det() - 4*m**6*(1 + m))
    w = {1: sp.Matrix([1, 0, 0]), 2: sp.Matrix([0, 1, 0]), 3: sp.Matrix([0, 0, 1]), 4: sp.Matrix([-1, -1, -1])}
    assert all(zero((w[k].T*gram*w[l])[0] - inner(0, k, l)) for k in w for l in w)
    volume = lambda a, b, c: sp.Matrix.hstack(a, b, c).det()
    found = []
    k = 1
    for h in w:
        total = -inner(0, k, h)                     # v_{k0} = -w_k
        for l in w:
            if l == k:
                continue
            g = inner(0, k, l)
            delta = sp.factor(s**2 - g**2)
            assert no_zero_in_range(sp.numer(sp.together(delta)))
            right = (-inner(k, l, 0), inner(l, k, 0))   # v_{kl}.w_k and v_{kl}.w_l
            alpha = (s*right[0] - g*right[1])/delta
            beta = (s*right[1] - g*right[0])/delta
            rest = frozenset(x for x in range(1, 5) if x not in (k, l))
            x1 = t - xi[next(z for z in total0 if rest in z)]
            eta = -2*x1*eps(0, k)*eps(k, l)*eps(l, 0)/delta   # v_{kl}.(w_k x w_l) = -2 rho x1 (signs)
            total += alpha*inner(0, k, h) + beta*inner(0, l, h) + eta*volume(w[k], w[l], w[h])*Y
        number, denominator = sp.fraction(sp.cancel(sp.together(total)))
        assert no_zero_in_range(denominator)
        constant, factors = sp.factor_list(number, m, Y)
        found.append(factors)
        print('C', name, f'k = 1, times w_{h}:', sp.factor(number) if number != 0 else 0)
    seen = {sp.expand(f*sign) for factors in found for f, _ in factors for sign in (1, -1)}
    for equation in printed[name]:
        assert sp.expand(equation) in seen
        source = next(factors for factors in found if any(sp.expand(f - equation) == 0 or sp.expand(f + equation) == 0 for f, _ in factors))
        other = [f for f, _ in source if f.free_symbols and sp.expand(f - equation) != 0 and sp.expand(f + equation) != 0]
        kept = [f for f in other if not no_zero_in_range(f)]
        print('C', name, 'printed:', sp.sstr(equation), '= 0; other factors', other, '; with a zero in the range', kept)

# D
print('D five equal, m not -1/2: 4(3m+4) = 2m+1 gives m =', sp.solve(4*(3*m + 4) - (2*m + 1), m)[0])
q1 = 10*m**5 + 53*m**4 + 108*m**3 + 92*m**2 + 16*m - 12
q2 = 10*m**5 + 43*m**4 + 72*m**3 + 36*m**2 - 24*m - 20
Y4 = m**3*(2*m + 1)*(m**2 - 2)/(2*(m + 2))
assert zero(2*m**3*(6*m**5 + 29*m**4 + 49*m**3 + 28*m**2 - 6*m - 8) - (2*m**3 + 13*m**2 + 24*m + 14)*Y4 - m**3*(2*m + 3)*q1/(2*(m + 2)))
assert zero(Y4**2 - 4*m**6*(1 + m)*t - m**6*(2*m + 3)*q2/(4*(m + 2)**2))
print('D four equal: real zeros of q1 in [-1, 0]:', sp.Poly(q1, m).count_roots(-1, 0), '; q1 - q2 =', sp.expand(q1 - q2))
print('all ok')
