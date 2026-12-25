"""Exact certificates for "Extra and Negative Patients" (Python 3.9 or later, standard library, fractions only).

check:  python3 -B extra_and_negative.py check        reads certificates.json, prints extra_and_negative.txt, about a second
build:  python3 -B extra_and_negative.py build        writes certificates.json; needs numpy and scipy; not needed for the check

1. Six arms and five arms with three treatments: the least size M of a population that contains the data, and the least negative mass N.
   A measure is stored as a mass q(y) for each outcome function y and, for each arm, the mass f(y,x) of the people with the function y
   who take the treatment x there. Given y the treatments in different arms may be taken independently, so this is a measure on types.
   The check computes the images in all arms. This shows that M and N are at most the stated numbers.
   Weights on the points (x,b), one table for each arm, show that they are at least these numbers. The weights of all types are at most 1,
   and nonnegative for N. The largest and the least weight of a type with the function y are sums over the arms, since the treatments in
   the arms can be chosen freely. All outcome functions are tested. For M the weights themselves are nonnegative.
2. The data with one arm for each outcome function, for small numbers of treatments and outcomes: the measures and the weights
   in the proof of the theorem on the sharp factor.
3. The correcting measure with random injections, for 2 <= k <= K <= 6: its images.
"""
import json
import sys
from fractions import Fraction as F
from itertools import permutations, product

FILE = 'certificates.json'


def six_arms():
    """treatments 0,1,2 = A,B,C. One arm for each pair a != b: 2/5 at (A,a), 2/5 at (B,b), 1/5 at (C,1) if a < b and at (C,0) if a > b."""
    return 3, [{(0, a): F(2, 5), (1, b): F(2, 5), (2, int(a < b)): F(1, 5)} for a, b in permutations(range(3), 2)]


FIVE = ['2000 1000 0001', '0011 0000 2000', '0010 0200 0100', '0100 0000 2010', '0000 1002 0010']


def five_arms():
    """for each arm the shares in quarters: one word for each treatment, one digit for each of the outcomes 0,1,2,3"""
    return 4, [{(x, b): F(int(c), 4) for x, word in enumerate(row.split()) for b, c in enumerate(word) if c != '0'} for row in FIVE]


CASES = {'six arms, three treatments, three outcomes': six_arms, 'five arms, three treatments, four outcomes': five_arms}


def image(measure, functions, K, exact):
    """images in the arms; exact: everybody takes a treatment that is stored; otherwise some people may be left out of the count"""
    q = {functions[int(i)]: F(v) for i, v in measure['q'].items()}
    assert all(v > 0 for v in q.values())
    images = []
    for z in range(K):
        used, im = {}, {}
        for key, v in measure['f'][z].items():
            i, x = map(int, key.split(','))
            y, v = functions[i], F(v)
            assert v > 0
            used[y] = used.get(y, 0) + v
            im[x, y[x]] = im.get((x, y[x]), 0) + v
        assert all(v <= q[y] for y, v in used.items()) and (not exact or used == q)
        images.append(im)
    return sum(q.values()), images


def certify(m, p, c):
    K, points, functions = len(p), list(product(range(3), range(m))), list(product(range(m), repeat=3))
    assert all(sum(a.values()) == 1 for a in p)
    M, im = image(c['M'], functions, K, False)
    assert all(im[z].get(o, 0) == p[z].get(o, 0) for z in range(K) for o in points)
    plus, ip = image(c['plus'], functions, K, True)
    N, iq = image(c['minus'], functions, K, True)
    assert all(ip[z].get(o, 0) - iq[z].get(o, 0) == p[z].get(o, 0) for z in range(K) for o in points)
    v, w = ([dict(zip(points, map(F, row))) for row in c[name]] for name in ('v', 'w'))
    for y in functions:
        for u in (v, w):
            table = [[u[z][x, y[x]] for x in range(3)] for z in range(K)]
            assert sum(map(max, table)) <= 1
            assert min(map(min, table)) >= 0 if u is v else sum(map(min, table)) >= 0
    value = lambda u: sum(s * u[z][o] for z in range(K) for o, s in p[z].items())
    assert value(v) == M and value(w) == plus == 1 + N
    return M - 1, N


def factor(k, m):
    functions = list(product(range(m), repeat=k))
    n, D = len(functions), (m - 1) ** k
    beta, gamma = F(n - 1, n - 1 - D), F(D, n - 1 - D)
    assert beta == 1 + gamma
    for u in functions:                                     # the correcting measure: uniform law on the graph of u
        im = {}
        for y in functions:
            on, off = [x for x in range(k) if y[x] == u[x]], [x for x in range(k) if y[x] != u[x]]
            for mass, xs in ((beta / n, on or off), (-gamma / n, off or on)):
                for x in xs: im[x, y[x]] = im.get((x, y[x]), 0) + mass / len(xs)
        assert all(v == (F(1, k) if u[x] == b else 0) for (x, b), v in im.items())
    N = F(1, n - 1 - D)
    a0 = F(n - D, n * (n - D - 1)); a1 = 1 - a0 * (n - 1)   # weights off the graph and on it
    for y in functions:
        low = high = size = 0
        for u in functions:
            w = [a1 if s == t else a0 for s, t in zip(y, u)]
            low += min(w); high += max(w); size += F(int(y != u), n - 1)
        assert low == 0 and high == 1 and size == 1
    assert n * a0 == 1 + N and N == beta * F(1, n - 1)
    for u in functions[:1]:                                 # the population of size n/(n-1), one arm by symmetry
        im = {}
        for y in functions:
            off = [x for x in range(k) if y[x] != u[x]]
            for x in off: im[x, y[x]] = im.get((x, y[x]), 0) + F(1, n - 1) / len(off)
        assert set(im.values()) == {F(1, k * (m - 1))} and sum(im.values()) == 1
    return n, F(1, n - 1), N, beta


def injections(K, k):
    all_s = list(permutations(range(K), k))
    for z in range(K):
        im = {}                                             # indexed by the treatment and the arm whose function is copied there
        for s in all_s:
            pos, neg = [s.index(z)] if z in s else range(k), [x for x in range(k) if s[x] != z]
            for mass, xs in ((F(K, k), pos), (1 - F(K, k), neg)):
                for x in xs: im[x, s[x]] = im.get((x, s[x]), 0) + mass / len(all_s) / len(xs)
        assert all(v == (F(1, k) if i == z else 0) for (x, i), v in im.items())


def check():
    stored = json.load(open(FILE))
    for name, data in CASES.items():
        extra, negative = certify(*data(), stored[name])
        print(f'{name}: M-1 = {extra}, N = {negative}')
    for k, m in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)):
        n, extra, negative, beta = factor(k, m)
        print(f'k = {k}, m = {m}, {n} arms: M-1 = {extra}, N = {negative}, factor {beta}')
    for K in range(2, 7):
        for k in range(2, K + 1): injections(K, k)
    print('correcting measure with injections: images right for 2 <= k <= K <= 6')


def build():
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import bmat, coo_matrix
    out = {}
    for name, data in CASES.items():
        m, p = data(); k, K = 3, len(p); Y = list(product(range(m), repeat=k)); n, P, nf = len(Y), k * m, K * len(Y) * k
        idx = [(z, i, x) for z in range(K) for i in range(n) for x in range(k)]
        S = coo_matrix((np.ones(nf), ([z * n + i for z, i, x in idx], range(nf))), (K * n, nf))
        Q = coo_matrix((np.ones(K * n), (range(K * n), [i for z in range(K) for i in range(n)])), (K * n, n))
        A = coo_matrix((np.ones(nf), ([z * P + x * m + Y[i][x] for z, i, x in idx], range(nf))), (K * P, nf))
        O = coo_matrix((K * P, n)); b = np.array([float(a.get((x, c), 0)) for a in p for x in range(k) for c in range(m)])
        one = np.r_[np.ones(n), np.zeros(nf)]
        r = linprog(one, A_ub=bmat([[-Q, S]]), b_ub=np.zeros(K * n), A_eq=bmat([[O, A]]), b_eq=b, method='highs-ds')
        t = linprog(np.r_[0 * one, one], A_eq=bmat([[-Q, S, None, None], [None, None, -Q, S], [O, A, O, -A]]),
                    b_eq=np.r_[np.zeros(2 * K * n), b], method='highs-ds')
        R = lambda v: F(float(v)).limit_denominator(5000)
        measure = lambda v: {'q': {str(i): str(R(v[i])) for i in range(n) if v[i] > 1e-9},
                             'f': [{f'{i},{x}': str(R(v[n + (z * n + i) * k + x])) for i in range(n) for x in range(k)
                                    if v[n + (z * n + i) * k + x] > 1e-9} for z in range(K)]}
        out[name] = {'M': measure(r.x), 'plus': measure(t.x[:n + nf]), 'minus': measure(t.x[n + nf:]),
                     'v': [[str(max(F(0), R(r.eqlin.marginals[z * P + o]))) for o in range(P)] for z in range(K)],
                     'w': [[str(R(t.eqlin.marginals[2 * K * n + z * P + o]) + (z == 0)) for o in range(P)] for z in range(K)]}
    with open(FILE, 'w') as f: json.dump(out, f, separators=(',', ':')); f.write('\n')


if __name__ == '__main__':
    {'check': check, 'build': build}[sys.argv[1]]()
