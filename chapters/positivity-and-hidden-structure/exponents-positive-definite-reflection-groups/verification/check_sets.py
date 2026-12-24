"""Checks from the stored lists flats_weyl.txt and flats_h.txt, in rational arithmetic, standard library only.

1. For E6, E7, E8, F4, G2, H3, H4 three sets of t agree: all restricted characteristic polynomials are >= 0; the rule by irreducible
   parabolic subgroups; the tests by the characters sgn and V(x)sgn of these subgroups. All sign changes are at integers, so the integers and
   one point in each interval between them suffice.
2. E6 at t = 8: the coefficients chi(8)/[N:W_X] are >= 0 with common denominator 4, and their sum is the multiplicity of the trivial character.
3. The symmetric group on three letters and the dihedral group of order 8: the multiplicities of all irreducible characters, by summing
   over the classes, against the factorised forms in the text, at more points than the degree.
Usage: python3 check_sets.py"""
import re
from fractions import Fraction as F
from math import lcm

EXP = {'E6': [1, 4, 5, 7, 8, 11], 'E7': [1, 5, 7, 9, 11, 13, 17], 'E8': [1, 7, 11, 13, 17, 19, 23, 29], 'F4': [1, 5, 7, 11],
       'G2': [1, 5], 'H3': [1, 5, 9], 'H4': [1, 11, 19, 29], 'I2(5)': [1, 4]}


def exponents(name):
    if name in EXP:
        return EXP[name]
    letter, n = name[0].upper(), int(re.sub(r'\D', '', name))
    if letter == 'A':
        return list(range(1, n + 1))
    if letter in 'BC':
        return list(range(1, 2 * n, 2))
    if letter == 'D':
        return sorted(list(range(1, 2 * n - 2, 2)) + [n - 1])
    raise ValueError(name)


def product(roots, t):
    x = F(1)
    for b in roots:
        x *= t - b
    return x


lists = {}
for name in ('flats_weyl.txt', 'flats_h.txt'):
    for line in open(name):
        if line.startswith('## '):
            current = lists.setdefault(line.split()[1], [])
        elif '|' in line:
            p = [x.strip() for x in line.split('|')]
            current.append((p[0], int(p[3]), [int(x) for x in re.findall(r'\d+', p[4])]))

SUBGROUPS = {'H3': ['A1', 'A2', 'I2(5)', 'H3'], 'H4': ['A1', 'A2', 'A3', 'I2(5)', 'H3', 'H4']}
points = [F(k, 2) for k in range(1, 80)]
for W, rows in lists.items():
    types = SUBGROUPS.get(W) or sorted({c for name, _, _ in rows for c in name.split() if c != '1'})
    flats = {t for t in points if all(product(r, t) >= 0 for _, _, r in rows)}
    rule = {t for t in points if all(t >= max(exponents(T)) or t in exponents(T) for T in types)}
    tests = {t for t in points if all(product(exponents(T), t) >= 0 and product(exponents(T)[:-1], t) >= 0 for T in types)}
    top = max(b for _, _, r in rows for b in r)
    assert flats == rule == tests and top == EXP[W][-1]
    print(W, 'allowed below', top, ':', *[t for t in sorted(flats) if t < top], '; the three sets agree')

c = [(name, product(r, 8) / index) for name, index, r in lists['E6']]
assert all(x >= 0 for _, x in c)
print('E6 at t = 8:', ', '.join(f'{name}: {x}' for name, x in c if x))
print('common denominator', lcm(*[x.denominator for _, x in c]), ', multiplicity of the trivial character', sum(x for _, x in c))

# classes as (size, dimension of the fixed space, values of the irreducible characters)
S3 = [(1, 2, (1, 1, 2)), (3, 1, (1, -1, 0)), (2, 0, (1, 1, -1))]
S3_FORMS = [lambda t: (t + 1) * (t + 2) / 6, lambda t: (t - 1) * (t - 2) / 6, lambda t: (t * t - 1) / 3]
D8 = [(1, 2, (1, 1, 1, 1, 2)), (1, 0, (1, 1, 1, 1, -2)), (2, 0, (1, 1, -1, -1, 0)), (2, 1, (1, -1, 1, -1, 0)), (2, 1, (1, -1, -1, 1, 0))]
D8_FORMS = [lambda t: (t + 1) * (t + 3) / 8, lambda t: (t - 1) * (t - 3) / 8] + 2 * [lambda t: (t * t - 1) / 8] + [lambda t: (t * t - 1) / 4]
for name, classes, forms in (('S3', S3, S3_FORMS), ('dihedral of order 8', D8, D8_FORMS)):
    order = sum(size for size, _, _ in classes)
    for i, form in enumerate(forms):
        for t in map(F, range(6)):
            assert sum(size * t ** d * chi[i] for size, d, chi in classes) / order == form(t)
    print(name, ': all multiplicities as in the text')
