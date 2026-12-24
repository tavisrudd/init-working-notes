"""Exact checks of the statements on wreath products and Dowling lattices in small cases. Standard library only.

flats      Q_n(Gamma) enumerated as fixed-point sets, Moebius function against the product formula, elimination on (t^-r(XvY))
groups     elimination on the group matrix (t^c(u^-1 v)) for wreath products and for G(m,p,n), against the stated sets
a_five     A_5^2:S_2: characters built from permutations, multiplicities summed over all 7200 elements, thresholds 21 and 61
shifts     G(m,p,n): signs of all shift sums of the multiplicity formula against the stated sets, and the three polynomials for G(m,m,3)

Exit code 1 if a check fails."""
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


# ---- small groups: elements 0..g-1, identity 0, multiplication table
def cyclic(m):
    return [[(a + b) % m for b in range(m)] for a in range(m)]


def permutation_group(els):
    els = sorted(els)                       # the identity is the least tuple
    pos = {p: i for i, p in enumerate(els)}
    return [[pos[tuple(p[x] for x in q)] for q in els] for p in els]


def even(p):
    return sum(p[i] > p[j] for i, j in itertools.combinations(range(len(p)), 2)) % 2 == 0


def cycles(a, s, mul):
    """number of cycles of s with trivial cycle product for w = (a, s), (wx)_{s(i)} = a_{s(i)} x_i"""
    seen, c = set(), 0
    for i in range(len(s)):
        if i not in seen:
            z, j = 0, i
            while j not in seen:
                seen.add(j)
                j = s[j]
                z = mul[a[j]][z]
            c += z == 0
    return c


def wreath(mul, n, keep=lambda a: True):
    return [(a, s) for s in itertools.permutations(range(n)) for a in itertools.product(range(len(mul)), repeat=n) if keep(a)]


def group_matrix(G, mul, n):
    inv = [r.index(0) for r in mul]
    out = []
    for a, s in G:
        # u^-1 = (b, s^-1) with b_i = a_{s(i)}^-1
        back = [s.index(i) for i in range(n)]
        row = []
        for b, r in G:
            # (u^-1 v)_i = a_{s(i)}^-1 b_{s(i)}, permutation s^-1 r
            row.append(cycles([mul[inv[a[s[i]]]][b[s[i]]] for i in range(n)], [back[r[i]] for i in range(n)], mul))
        out.append(row)
    return out


def dowling_set(t, g, n):
    k = (t - 1) / g
    return k >= n - 1 or (k >= 0 and k.denominator == 1)


# ---- flats
def flats(mul, n):
    """flats of Q_n as sets of the pairs/points they fix, from the partitions of points of T_n^n by their equations"""
    g = len(mul)
    T = [None] + [(a, c) for c in range(n) for a in range(g)]
    act = lambda a, x: None if x is None else (mul[a][x[0]], x[1])
    eqs = [(i,) for i in range(n)] + [(i, j, a) for i, j in itertools.combinations(range(n), 2) for a in range(g)]
    out = {}
    for x in itertools.product(T, repeat=n):
        f = frozenset(e for e in eqs if (x[e[0]] is None if len(e) == 1 else x[e[0]] == act(e[2], x[e[1]])))
        out[f] = n - len({y[1] for y in x if y is not None})
    return out


def check_flats():
    for name, mul, n in (('Z_2', cyclic(2), 2), ('Z_2', cyclic(2), 3), ('Z_3', cyclic(3), 3), ('S_3', permutation_group(itertools.permutations(range(3))), 2)):
        g, r = len(mul), flats(mul, n)
        L = sorted(r, key=lambda f: r[f])
        ok = True
        for X in L:
            mu = {}
            for Z in L:
                if X <= Z:
                    mu[Z] = 1 if Z == X else -sum(v for W, v in mu.items() if W < Z)
            for t in (Q(2), Q(-3), Q(5, 2), Q(7)):
                want = Q(1)
                for i in range(n - r[X]):
                    want *= t - 1 - i * g
                ok &= sum(v * t ** (n - r[Z]) for Z, v in mu.items()) == want
        J = [[r[min((Z for Z in L if X | Y <= Z), key=lambda Z: r[Z])] for Y in L] for X in L]
        pts = [Q(1, 2)] + [1 + Q(i * g, 2) for i in range(2 * n)] + [1 + (n - 1) * g - Q(1, 10)]
        ok2 = all(psd([[t ** -e for e in row] for row in J]) == dowling_set(t, g, n) for t in pts)
        claim(f'Q_{n}({name}): {len(L)} flats, characteristic polynomials; join matrix at {len(pts)} points', ok and ok2)


# ---- group matrices
def in_gmm3(t, m):
    left = t >= Q(m - 1, 2) and (2 * t - m + 1) ** 2 >= m * m - 2 * m + 9
    return t == 1 or (left and t <= m + 1) or t >= 2 * m - 2


def check_groups():
    s3 = permutation_group(itertools.permutations(range(3)))
    cases = [('Z_2^2:S_2', cyclic(2), 2, 1), ('Z_2^3:S_3', cyclic(2), 3, 1), ('S_3^2:S_2', s3, 2, 1), ('Z_3^3:S_3', cyclic(3), 3, 1),
             ('G(4,2,3)', cyclic(4), 3, 2), ('G(4,2,2)', cyclic(4), 2, 2), ('G(3,3,3)', cyclic(3), 3, 3), ('G(4,4,3)', cyclic(4), 3, 4)]
    for name, mul, n, p in cases:
        g = len(mul)
        G = wreath(mul, n, (lambda a: True) if p == 1 else (lambda a: sum(a) % p == 0))
        J = group_matrix(G, mul, n)
        if p == g:
            want = lambda t: in_gmm3(t, g)
            pts = [Q(1), Q(2), {3: Q(273, 100), 4: Q(356, 100)}[g], {3: Q(274, 100), 4: Q(357, 100)}[g], Q(g), Q(g + 1), Q(2 * g - 2) - Q(1, 2), Q(2 * g - 2)]
        else:
            want = lambda t: dowling_set(t, g, n)
            pts = [Q(1, 2), Q(1)] + [1 + g * i + d for i in range(n) for d in (-Q(1, 5), Q(0), Q(1, 2)) if 1 + g * i + d > 1]
        got = [psd([[t ** e for e in row] for row in J]) for t in pts]
        claim(f'{name}, order {len(G)}: ' + ' '.join(f'{t}:{int(v)}' for t, v in zip(pts, got)), got == [want(t) for t in pts])


# ---- A_5
def check_a_five():
    els = sorted(p for p in itertools.permutations(range(5)) if even(p))
    mul = permutation_group(els)
    inv = [r.index(0) for r in mul]
    five = [a for a in range(60) if a and mul[a][mul[a][mul[a][mul[a][a]]]] == 0]
    one_class = {mul[mul[x][five[0]]][inv[x]] for x in range(60)}
    fix = [sum(p[i] == i for i in range(5)) for p in els]
    add = lambda x, y: (x[0] + y[0], x[1] + y[1])                    # a + b sqrt5
    tim = lambda x, y: (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    h = Q(1, 2)

    def three(a, s):
        if a == 0:
            return (Q(3), Q(0))
        if a in five:
            return (h, h * s if a in one_class else -h * s)
        return (Q(0), Q(0)) if fix[a] == 2 else (Q(-1), Q(0))
    irr = [[(Q(1), Q(0))] * 60, [three(a, 1) for a in range(60)], [three(a, -1) for a in range(60)], [(Q(f - 1), Q(0)) for f in fix]]
    square = [tim(irr[3][a], irr[3][a]) for a in range(60)]          # 16 = 1 + 3 + 3' + 4 + 5
    irr.append([(square[a][0] - sum(c[a][0] for c in irr), Q(0)) for a in range(60)])

    def total(vals):
        s = (Q(0), Q(0))
        for v in vals:
            s = add(s, v)
        return s
    gram = all(total(tim(x[a], y[a]) for a in range(60)) == (60 * (i == j), 0) for i, x in enumerate(irr) for j, y in enumerate(irr))
    claim(f'A_5: five orthonormal characters of degrees {[int(c[0][0]) for c in irr]}', gram)
    # coefficient of t^k in <f_t, chi>, by summation over the elements (a, b) and (a, b) with exchange
    mults = []
    for i, j in itertools.combinations_with_replacement(range(5), 2):
        x, y = irr[i], irr[j]
        flat = [(Q(0), Q(0))] * 3
        for a in range(60):
            for b in range(60):
                v = tim(x[a], y[b])
                if i != j:
                    v = add(v, tim(y[a], x[b]))
                k = (a == 0) + (b == 0)
                flat[k] = add(flat[k], v)
        if i != j:
            mults.append(flat)
            continue
        swap = [(Q(0), Q(0))] * 3
        for a in range(60):
            for b in range(60):
                k = int(mul[a][b] == 0)
                swap[k] = add(swap[k], x[mul[a][b]])
        mults += [[add(u, v) for u, v in zip(flat, swap)], [add(u, (-v[0], -v[1])) for u, v in zip(flat, swap)]]
    ok = all(c[1] == 0 for m in mults for c in m)
    value = lambda t: min(sum(c[0] * t ** k for k, c in enumerate(m)) for m in mults) / 7200
    pts = [Q(1, 2), Q(1), Q(2), Q(20), Q(209, 10), Q(21), Q(22), Q(40), Q(61), Q(100)]
    claim(f'A_5^2:S_2: least of {len(mults)} multiplicities at ' + ', '.join(f'{t}: {value(t)}' for t in pts),
          ok and all((value(t) >= 0) == (t == 1 or t >= 21) for t in pts))
    # weight of the least flat, times t^2, from the point count
    claim('A_5^2:S_2: weight of the least flat t^2 - (2 + 60)(t - 1) - 1 = (t - 1)(t - 61)',
          all(t * t - 62 * (t - 1) - 1 == (t - 1) * (t - 61) for t in pts))


# ---- shift sums
def partitions(n, top=None):
    if n == 0:
        yield ()
        return
    for k in range(min(n, top or n), 0, -1):
        for r in partitions(n - k, k):
            yield (k,) + r


def s(nu, x):
    out = Q(1)
    for i, r in enumerate(nu):
        for j in range(r):
            out *= (x + j - i) / Q(r - j + sum(q > j for q in nu[i + 1:]))
    return out


def families(m, n):
    if m == 0:
        if n == 0:
            yield ()
        return
    for k in range(n + 1):
        for nu in partitions(k):
            for rest in families(m - 1, n - k):
                yield (nu,) + rest


def shift_sum(lam, k, m, p):
    total = Q(0)
    for j in range(p):
        e = j * (m // p)
        term = Q(1)
        for i in range(m):
            term *= s(lam[(i - e) % m], k + (i == 0))
        total += term
    return total


def check_shifts():
    for m, p, n in ((4, 2, 3), (4, 2, 4), (6, 3, 3), (6, 2, 3), (3, 1, 4)):
        fams = list(families(m, n))
        pts = [Q(1)] + [1 + m * (i + d) for i in range(n) for d in (Q(1, 7), Q(1, 2), Q(6, 7), Q(1))]
        claim(f'G({m},{p},{n}): signs of the shift sums of {len(fams)} families at {len(pts)} points',
              all((min(shift_sum(l, (t - 1) / m, m, p) for l in fams) >= 0) == dowling_set(t, m, n) for t in pts))
    for m in (3, 4, 5, 6, 7):
        fams = list(families(m, 3))
        E = ((),) * (m - 1)
        ok = True
        for k in (Q(0), Q(1), Q(2), Q(3), Q(1, 3), Q(5, 2)):          # more points than the degree 3 needs
            for j in range(1, m):
                lam = [()] * m
                lam[0], lam[j] = (1, 1), (1,)
                ok &= shift_sum(lam, k, m, m) == k / 2 * (m * k * k + (3 - m) * k - 1)
            ok &= shift_sum(((2, 1),) + E, k, m, m) == k * (k + 1) / 3 * (m * k + 3 - m)
            ok &= shift_sum(((1, 1, 1),) + E, k, m, m) == k * (k - 1) / 6 * (m * k - 2 * m + 3)
        pts = [Q(1)] + [Q(i, 7) for i in range(8, 7 * (2 * m + 1), 3)]
        ok &= all((min(shift_sum(l, (t - 1) / m, m, m) for l in fams) >= 0) == in_gmm3(t, m) for t in pts)
        claim(f'G({m},{m},3): three polynomials, and signs of the shift sums of {len(fams)} families at {len(pts)} points', ok)


check_flats()
check_groups()
check_a_five()
check_shifts()
print('failures', failures)
sys.exit(failures > 0)
