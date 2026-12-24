"""Exact checks for the section on random flats of other lattices. Standard library only. No proof uses them.

Each lattice is given by its flats as sets of points. The matrix (t^-r(X v Y)) over all flats is tested by rational elimination at points
inside and outside the stated set A(L), and the characteristic polynomials are computed from the Moebius function and compared.
Affine planes of order 2, 3, 4, 5; projective planes of order 2, 3; two lines with a common point; partitions of 4 and 5 elements;
uniform matroids. Exit code 1 if a check fails."""
import itertools
import sys
from fractions import Fraction as Q

failures = 0


def claim(text, ok):
    global failures
    failures += not ok
    print('ok ' if ok else 'BAD', text, flush=True)


def psd(M):
    """Symmetric elimination over Q: is M positive semidefinite?"""
    M = [r[:] for r in M]
    while M:
        r = M[0]
        d = r[0]
        if d < 0 or (d == 0 and any(r)):
            return False
        if d == 0:
            M = [x[1:] for x in M[1:]]
        else:
            M = [[a - x[0] * b / d if b else a for a, b in zip(x[1:], r[1:])] if x[0] else x[1:] for x in M[1:]]
    return True


def rank_three(points, lines):
    """flats of a rank 3 geometry from its lines with at least three points; the other pairs become lines"""
    lines = {frozenset(l) for l in lines}
    lines |= {frozenset(p) for p in itertools.combinations(points, 2) if not any(set(p) <= l for l in lines)}
    r = {frozenset(): 0, frozenset(points): 3}
    r.update({frozenset([p]): 1 for p in points})
    r.update({l: 2 for l in lines})
    return r


def uniform(n, m):
    r = {frozenset(c): k for k in range(n) for c in itertools.combinations(range(m), k)}
    r[frozenset(range(m))] = n
    return r


def partitions(n):
    """set partitions of n points as sets of the pairs that they join"""
    def rec(i, blocks):
        if i == n:
            yield frozenset(p for b in blocks for p in itertools.combinations(b, 2)), n - len(blocks)
            return
        for k in range(len(blocks)):
            yield from rec(i + 1, blocks[:k] + [blocks[k] + [i]] + blocks[k + 1:])
        yield from rec(i + 1, blocks + [[i]])
    return dict(rec(0, []))


def field(q):
    if q == 4:                                  # 0, 1, w, w+1 as 0..3 with w^2 = w + 1
        def mul(a, b):
            c = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
            return c ^ 7 if c & 4 else c
        return (lambda a, b: a ^ b), mul
    return (lambda a, b: (a + b) % q), (lambda a, b: a * b % q)


def affine(q):
    add, mul = field(q)
    pts = list(itertools.product(range(q), repeat=2))
    lines = [[(x, add(mul(m, x), c)) for x in range(q)] for m in range(q) for c in range(q)] + [[(c, y) for y in range(q)] for c in range(q)]
    return pts, lines, q


def projective(q):
    pts, lines, _ = affine(q)
    k = q * q                                   # lines come in parallel classes of q
    lines = [l + [('inf', i // q)] for i, l in enumerate(lines)] + [[('inf', i) for i in range(q + 1)]]
    return pts + [('inf', i) for i in range(q + 1)], lines


def test(name, r, inside, outside, poly):
    n = max(r.values())
    L = sorted(r, key=lambda f: r[f])
    top = {}
    for i, X in enumerate(L):
        for Y in L[i:]:
            top[X, Y] = top[Y, X] = next(r[Z] for Z in L if X <= Z and Y <= Z)
    mu = {}
    for Z in L:
        mu[Z] = 1 if r[Z] == 0 else -sum(v for W, v in mu.items() if W < Z)
    ok = all(sum(v * t ** (n - r[Z]) for Z, v in mu.items()) == poly(t) for t in map(Q, range(-1, n + 2)))
    res = []
    for t, want in [(Q(t), 1) for t in inside] + [(Q(t), 0) for t in outside]:
        power = [t ** -k for k in range(n + 1)]
        got = psd([[power[top[X, Y]] for Y in L] for X in L])
        ok &= got == bool(want)
        res.append(f'{t}:{int(got)}')
    claim(f'{name}: {len(L)} flats, polynomial; ' + ' '.join(res), ok)


def prod(t, roots):
    out = Q(1)
    for a in roots:
        out *= t - a
    return out


for q in (2, 3, 4, 5):
    pts, lines, _ = affine(q)
    quad = lambda t, q=q: (t - 1) * (t * t - (q * q - 1) * t + (q - 1) ** 2 * (q + 1))
    # rational points on both sides of alpha and beta: 4.1458.., 10.8541.. and 5.0717.., 18.9282..
    near = {2: ([Q(5, 2), 3], []), 3: ([Q(7, 2), 4, 5], []), 4: ([Q(414, 100), Q(1086, 100)], [Q(415, 100), 5, Q(1085, 100)]),
            5: ([Q(507, 100), Q(1893, 100)], [Q(508, 100), 6, Q(1892, 100)])}[q]
    test(f'affine plane of order {q}', rank_three(pts, lines), [1, q] + near[0], [Q(1, 2), Q(3, 2), q - Q(1, 100)] + near[1], quad)
for q in (2, 3):
    pts, lines = projective(q)
    test(f'projective plane of order {q}', rank_three(pts, lines), [1, q, q * q, q * q + 1], [Q(1, 2), Q(3, 2), q + Q(1, 2), q * q - Q(1, 10)],
         lambda t, q=q: prod(t, (1, q, q * q)))
for a, b in ((2, 3), (3, 4)):
    test(f'two lines with {a} and {b} points besides the common one', rank_three(range(a + b + 1), [range(a + 1), [0, *range(a + 1, a + b + 1)]]),
         [1, b, b + 1], [Q(1, 2), Q(3, 2), a, b - Q(1, 10)], lambda t, a=a, b=b: prod(t, (1, a, b)))
for n in (3, 4):
    test(f'partitions of {n + 1} elements', partitions(n + 1), list(range(1, n + 2)), [Q(1, 2)] + [k + Q(1, 2) for k in range(1, n)],
         lambda t, n=n: prod(t, range(1, n + 1)))
for n, m in ((2, 5), (3, 6), (4, 7), (4, 6)):
    e = m - n + 1

    def binom(x, k):
        out = 1
        for i in range(k):
            out = out * (x - i) // (i + 1)
        return out
    test(f'uniform, rank {n} on {m} elements', uniform(n, m), [1, e, e + Q(1, 2)], [Q(1, 2), Q(3, 2), e - Q(1, 10)],
         lambda t, n=n, m=m: (t - 1) * sum((-1) ** k * binom(m - 1, k) * t ** (n - 1 - k) for k in range(n)))
print('failures', failures)
sys.exit(failures > 0)
