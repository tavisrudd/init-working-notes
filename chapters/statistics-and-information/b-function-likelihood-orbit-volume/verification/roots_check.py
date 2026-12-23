"""Exact check of the arithmetic behind the table of roots and the examples.

Standard library only, rational arithmetic (item 7: floating point), about a second.
  python3 roots_check.py           prints the results
  python3 roots_check.py --check   compares them with the stored output runs/roots.out

1. Each row of the table, with n = dim V, d = deg f and roots a_1 <= ... <= a_d: there are d roots, their sum is
   (n+d)/2, a -> n/d+1-a permutes them, and i/d <= a_i <= (n+i-1)/d. Rows with parameters are tested in a range.
2. The same after castling steps, with the added roots (l+j)/e for m < l <= k-m, 0 <= j < e.
3. The moments of order 1, 2, 4, ..., 12 of the three-tangle against the published values (arXiv:1506.04788, Table 2).
4. The volumes of the examples, as r * pi^k with r rational, from Gamma values at half integers and Gamma(5/6)Gamma(7/6) = pi/3.
5. |A|^2 from the roots of the irreducible invariants: (n^2-1)/4 for d = 3, and the values quoted for the examples.
6. The degrees of the subadjoint varieties: the Gamma product of the roots against the degree from Weyl's dimension formula.
7. The classical volumes of U(m), U(m)/O(m) and U(2m)/Sp(m), built from volumes of spheres, against the formula, in floating point.
The roots are typed from Kimura (1982), Section 12, and for row 11 from Yano and Ozeki (1997). The program does not derive them.
"""
import math
import sys
from fractions import Fraction as F


def roots(text):
    out = []
    for item in text.split():
        value, _, power = item.partition('^')
        out += [F(value)] * int(power or 1)
    return out


FIXED = [
    ('4', 4, '5/6 1^2 7/6'), ('5', 20, '1 5/2 7/2 5'), ('6', 35, '1 2 5/2 3 7/2 4 5'),
    ('7', 56, '1 3/2^2 11/6 2^3 13/6 7/3 5/2^3 8/3 3^2 7/2'), ('8', 12, '3/4^2 5/6^2 1^4 7/6^2 5/4^2'),
    ('9', 30, '5/6 1^2 7/6 3/2^2 2^2 7/3 5/2^2 8/3'), ('10', 30, '1^3 5/4 4/3^2 3/2^3 5/3^2 7/4 2^3'),
    ('11', 40, '2/3^4 7/10^2 3/4^4 5/6^4 9/10^2 1^8 11/10^2 7/6^4 5/4^4 13/10^2 4/3^4'),
    ('12', 18, '5/6 1^4 7/6 4/3 3/2^4 5/3'), ('14', 14, '1 2 5/2 7/2'), ('16', 8, '1 4'), ('17', 16, '1 3/2 7/2 4'),
    ('18', 24, '1 3/2 2 3 7/2 4'), ('19', 16, '1 8'), ('20', 32, '1 4 5 8'),
    ('21', 48, '1 3/2 5/3 2^2 7/3 8/3 3^2 10/3 7/2 4'), ('22,23', 32, '1 7/2 11/2 8'),
    ('24', 64, '1 5/2 7/2 4 5 11/2 13/2 8'), ('25', 7, '1 7/2'), ('26', 14, '1 3/2 3 7/2'), ('27', 27, '1 5 9'),
    ('28', 54, '5/6 1^2 7/6 5/2^2 3^2 13/3 9/2^2 14/3'), ('29', 56, '1 11/2 19/2 14')]


def families():
    for m in range(1, 13):
        yield '1', m * m, [F(i) for i in range(1, m + 1)]
        if m >= 2:
            yield '2', m * (m + 1) // 2, [F(i + 1, 2) for i in range(1, m + 1)]
        if m >= 3:
            yield '3', m * (2 * m - 1), [F(2 * i - 1) for i in range(1, m + 1)]
        for l in range(2 * m, 2 * m + 9):
            yield '13', 4 * l * m, [F(2 * i - 1) for i in range(1, m + 1)] + [F(2 * l - 2 * i) for i in range(m)]
            if l >= 3:
                yield '15', l * m, [F(i + 1, 2) for i in range(1, m + 1)] + [F(l - i, 2) for i in range(m)]


def good(n, a):
    a, d = sorted(a), len(a)
    return (sum(a) == F(n + d, 2) and a == sorted(F(n, d) + 1 - x for x in a)
            and all(F(i, d) <= x <= F(n + i - 1, d) for i, x in enumerate(a, 1)))


def castle(k, m, a):
    e, rest = divmod(len(a), m)
    assert rest == 0 and k - m >= m
    return a + [F(l + j, e) for l in range(m + 1, k - m + 1) for j in range(e)]


def rising(a, s):
    out = F(1)
    for i in range(s):
        out *= a + i
    return out


def moment(n, a, s):
    out = F(1)
    for i, x in enumerate(a):
        out *= rising(x, s) / rising(F(n + i, len(a)), s)
    return out


def volume(n, a):
    """(r, k) with volume r * pi^k; the roots are halves of integers, apart from one pair 5/6, 7/6."""
    a, d = list(a), len(a)
    r, k = F(1), F(sum(a))
    r *= F(2) ** int(sum(a)) / F(d) ** (n // 2)
    assert sum(a).denominator == 1 and n % 2 == 0
    if F(5, 6) in a:
        a.remove(F(5, 6)), a.remove(F(7, 6))
        r, k = r * 3, k - 1
    for x in a:
        whole = x.denominator == 1
        assert whole or x.denominator == 2
        r /= rising(F(1) if whole else F(1, 2), int(x - (1 if whole else F(1, 2))))
        k -= 0 if whole else F(1, 2)
    return r, k


def curvature(n, a):
    d = len(a)
    return F(3, 2) * (n * n - 2 * n + F(4, 3) + d * n + F(2, 3) * d * d) - 3 * d * sum(x * x for x in a)


def gamma_degree(n, a):
    """Gamma(q)/(4 pi^(q+1)) d^(1-q) prod (2 pi)^a/Gamma(a) with n = 2q, from volume() = d^(-q) prod (2 pi)^a/Gamma(a)."""
    q, (r, k) = n // 2, volume(n, a)
    assert k == q + 1
    for i in range(1, q):
        r *= i
    return r * len(a) / 4


def positive_roots(edges, rank, short=()):
    """Positive coroots as coefficient vectors, by reflections. edges: (i, j, a_ij, a_ji) of the Cartan matrix a_ij = <alpha_i, alpha_j^v>."""
    a = [[2 if i == j else 0 for j in range(rank)] for i in range(rank)]
    for i, j, x, y in edges:
        a[i][j], a[j][i] = x, y
    # simple reflection s_i on a coroot c = sum c_j alpha_j^v: c - <alpha_i, c> alpha_i^v
    found = {tuple(int(i == j) for j in range(rank)) for i in range(rank)}
    todo = list(found)
    while todo:
        c = todo.pop()
        for i in range(rank):
            e = list(c)
            e[i] -= sum(a[i][j] * c[j] for j in range(rank))
            e = tuple(e)
            if min(e) >= 0 and e not in found:
                found.add(e)
                todo.append(e)
    return found


def weyl_degree(factors):
    """(degree, dimension) of the closed orbit for the highest weight given on each factor: m! prod (weight, c)/(rho, c) over coroots c."""
    degree, dim = F(1), 0
    for coroots, weight in factors:
        for c in coroots:
            top = sum(x * w for x, w in zip(c, weight))
            if top:
                degree *= F(top, sum(c))
                dim += 1
    for i in range(1, dim + 1):
        degree *= i
    return degree, dim


def simply_laced(rank, branch=None):
    if branch is None:
        return positive_roots([(i, i + 1, -1, -1) for i in range(rank - 1)], rank)
    return positive_roots([(i, i + 1, -1, -1) for i in range(rank - 2)] + [(branch, rank - 1, -1, -1)], rank)


def degree_table():
    a1 = simply_laced(1)
    # C_3 with nodes 0 - 1 <= 2 (node 2 long): <alpha_1, alpha_2^v> = -1, <alpha_2, alpha_1^v> = -2
    c3 = positive_roots([(0, 1, -1, -1), (1, 2, -1, -2)], 3)
    d6, e7 = simply_laced(6, 3), simply_laced(7, 3)
    assert (len(c3), len(d6), len(e7)) == (9, 30, 63)
    yield 'twisted cubic', 4, '5/6 1^2 7/6', [(a1, (3,))]
    yield 'P1xP1xP1', 8, '1 3/2^2 2', [(a1, (1,))] * 3
    yield 'LG(3,6)', 14, '1 2 5/2 7/2', [(c3, (0, 0, 1))]
    yield 'Gr(3,6)', 20, '1 5/2 7/2 5', [(simply_laced(5), (0, 0, 1, 0, 0))]
    yield 'spinor variety', 32, '1 7/2 11/2 8', [(d6, (0, 0, 0, 0, 0, 1))]
    yield 'E7 variety', 56, '1 11/2 19/2 14', [(e7, (1, 0, 0, 0, 0, 0, 0))]


def classical_defect(size):
    """Largest relative difference for m <= size. Metric tr X*X; each group is a product of spheres, with the stretched directions counted."""
    def sphere(k):
        return 2 * math.pi ** ((k + 1) / 2) / math.gamma((k + 1) / 2)

    def formula(n, a):
        return len(a) ** (-n / 2) * math.prod((2 * math.pi) ** x / math.gamma(x) for x in a)

    def unitary(m):
        return math.prod(2 ** (k - 1) * sphere(2 * k - 1) for k in range(1, m + 1))

    worst = 0
    for m in range(1, size + 1):
        orthogonal = 2 * math.prod(2 ** ((k - 1) / 2) * sphere(k - 1) for k in range(2, m + 1))
        symplectic = math.prod(2 ** 1.5 * 2 ** (4 * k - 4) * sphere(4 * k - 1) for k in range(1, m + 1))
        n, p = m * (m + 1) // 2, m * (2 * m - 1)
        for left, right in ((unitary(m) * m ** (-m * m / 2), formula(m * m, range(1, m + 1))),
                            (2 ** n * unitary(m) / orthogonal * m ** (-n / 2), formula(n, [(i + 1) / 2 for i in range(1, m + 1)])),
                            (2 ** p * unitary(2 * m) / symplectic * (2 * m) ** (-p / 2), formula(p, range(1, 2 * m, 2)))):
            worst = max(worst, abs(left / right - 1))
    return worst


def report():
    lines, rows = [], [(name, n, roots(text)) for name, n, text in FIXED]
    for name, n, a in rows:
        assert good(n, a), name
    lines.append(f'1. rows {", ".join(name for name, _, _ in rows)}: all conditions hold')
    seen = [name for name, n, a in families() if good(n, a) or sys.exit('family ' + name)]
    lines.append(f'   rows 1, 2, 3, 13, 15: all conditions hold in {len(seen)} cases with m <= 12')
    table = {name: (n, a) for name, n, a in rows}
    steps = 0
    for name, k, m in (('4', 4, 1), ('8', 6, 2), ('9', 15, 2), ('10', 10, 3), ('11', 10, 4), ('12', 9, 2), ('12', 6, 3), ('28', 27, 2)):
        n, a = table[name]
        assert n == k * m and good(k * (k - m), castle(k, m, a)), name
        steps += 1
    dims, a = [2, 2, 1], roots('1 2')
    for _ in range(5):
        dims.sort()
        m, k = dims[0], dims[1] * dims[2]
        a = castle(k, m, a)
        dims[0] = k - m
        assert good(k * (k - m), a), dims
        steps += 1
        if steps == 9:
            assert sorted(a) == roots('1^2 3/2^2 2^2') and dims == [3, 2, 2]
    lines.append(f'2. {steps} castling steps: all conditions hold; 2x2x3 arrays have the roots 1, 1, 3/2, 3/2, 2, 2')
    tangle = roots('1 3/2^2 2')
    published = [F(8, 55), F(128, 3003), F(7168, 415701), F(98304, 11685817), F(262144, 56497545), F(4194304, 1502700975)]
    assert [moment(8, tangle, s) for s in range(1, 7)] == published
    # order 1: with h = 1/2, (1)_h (3/2)_h^2 / ((9/4)_h (5/2)_h (11/4)_h) = [G(5/2)/G(3/2)] / [G(3) G(13/4)/G(9/4)] = (3/2) / (2 * 9/4)
    assert F(3, 2) / (F(9, 4) * 2) == F(1, 3)
    lines.append('3. three-tangle: the moments of order 2, 4, 6, 8, 10, 12 equal the published fractions; the mean is 1/3')
    for label, n, a in (('2x2 unitary matrices over sqrt 2', 4, roots('1 2')), ('three qubits', 8, tangle),
                        ('binary cubics', 4, roots('5/6 1^2 7/6'))):
        r, k = volume(n, a)
        lines.append(f'{"4. volumes: " if n == 4 and a[0] == 1 else "   "}{label}: {r} * pi^{k}')
    cubics = [(n, a) for name, n, a in list(families()) + rows if len(a) == 3]
    assert len(cubics) >= 4 and all(curvature(n, a) == F(n * n - 1, 4) for n, a in cubics)
    values = [curvature(n, roots(t)) for n, t in ((9, '1 2 3'), (8, '1 3/2^2 2'), (4, '5/6 1^2 7/6'))]
    assert values == [20, 24, F(16, 3)]
    assert all(curvature(n, [F(1), F(n, 2)]) == 0 for n in range(3, 60))
    lines.append(f'5. |A|^2 = (n^2-1)/4 for the cubics with n = {", ".join(str(n) for n, _ in sorted(cubics))}; 0 for quadrics; 20, 24, 16/3 for det 3x3, three qubits, binary cubics')
    found = []
    for name, n, text, factors in degree_table():
        degree, dim = weyl_degree(factors)
        assert dim == n // 2 - 1 and degree == gamma_degree(n, roots(text)), (name, degree, dim, gamma_degree(n, roots(text)))
        found.append(f'{name} {degree}')
    for l in range(3, 60):
        assert gamma_degree(2 * l, [F(1), F(3, 2), F(l - 1, 2), F(l, 2)]) == 2 * (l - 1), l
    lines.append('6. degrees: ' + ', '.join(found) + '; P1xQ^(l-2) 2(l-1) for l < 60')
    assert classical_defect(8) < 1e-12
    lines.append('7. U(m), U(m)/O(m), U(2m)/Sp(m) for m <= 8: classical volume and formula agree within 1e-12 (floating point)')
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    text = report()
    if sys.argv[1:] == ['--check']:
        if open('runs/roots.out').read() != text:
            sys.exit('the stored output differs')
        print('stored output reproduced; all conditions hold')
    else:
        print(text, end='')
