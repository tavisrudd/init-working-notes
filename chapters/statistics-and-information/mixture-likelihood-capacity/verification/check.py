"""Proves the numerical claims of the chapter from certificate.json, in interval arithmetic on integers.

Standard library only. Every real number is an interval [lo, hi] of integers in units of 2^-240; every operation rounds outwards.
Claims checked, for normal mixtures with variance 1, means in [-1,1], data in [-3,3], N = 10^6, delta = 1/100:
 1 enclosure of the capacity C from the arithmetic-geometric mean;
 2 theorem (ii) with 17 nodes and theorem (i) with 33 nodes give error at most delta;
 3 the stored clusters need the stated number of original observations, and of free points;
 4 the two stored rules for one data set have error at most delta, by the Hardy space bound.
Run: python check.py       expected output: runs/check.txt
"""
import json
from math import isqrt

BITS = 240
ONE = 1 << BITS


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, o): return I(self.lo + o.lo, self.hi + o.hi)
    def __sub__(self, o): return I(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        p = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return I(min(p) >> BITS, -(-max(p) >> BITS))

    def __truediv__(self, o):
        assert o.lo > 0
        q = [(a << BITS, b) for a in (self.lo, self.hi) for b in (o.lo, o.hi)]
        return I(min(a // b for a, b in q), max(-(-a // b) for a, b in q))

    def times(self, k):
        return I(self.lo*k, self.hi*k) if k >= 0 else I(self.hi*k, self.lo*k)

    def sqrt(self):
        assert self.lo >= 0
        return I(isqrt(self.lo << BITS), isqrt(self.hi << BITS) + 1)

    def show(self, digits=8):
        """Decimal text common to both ends, otherwise both ends."""
        a, b = (f'{(v * 10**digits) // ONE / 10**digits:.{digits}f}' for v in (self.lo, self.hi))
        return a if a == b else f'[{a}, {b}]'


def above(v, digits=6):
    """Decimal text of an upper bound for the interval v, rounded up."""
    k = -(-(v.hi * 10**digits) // ONE)
    return f'{k // 10**digits}.{k % 10**digits:0{digits}d}'


def num(p, q=1): return I((p << BITS) // q, -((-p << BITS) // q))


def exp(p, q=1):
    """exp(p/q): Taylor series at p/(q 2^k) <= 1/2 with geometric remainder, then k squarings."""
    if p < 0:
        return num(1) / exp(-p, q)
    k = 0
    while 2*p > q << k:
        k += 1
    x, term, total = num(p, q << k), num(1), num(1)
    for n in range(1, 80):
        term = term * x / num(n)
        total = total + term
    total = I(total.lo, total.hi + term.hi)      # the terms after this one sum to less than it
    for _ in range(k):
        total = total * total
    return total


def exp_i(x):
    """exp of a nonnegative interval below 2^12, by the same series on both ends."""
    def end(v): return exp(v, ONE)
    return I(end(x.lo).lo, end(x.hi).hi)


def atan_inverse(n):
    total = I(0, 0)
    for j in range(200):
        t = num(1, (2*j + 1) * n**(2*j + 1))
        total = total - t if j % 2 else total + t
    return I(total.lo - 1, total.hi + 1)          # alternating series, first omitted term below one unit


PI = atan_inverse(5).times(16) - atan_inverse(239).times(4)


def tanh_half(p, q=1):
    """tanh(p/(2q)) = 1 - 2/(exp(p/q) + 1)."""
    if p < 0:
        t = tanh_half(-p, q)
        return I(-t.hi, -t.lo)
    return num(1) - num(2) / (exp(p, q) + num(1))


def agm(a, b):
    for _ in range(12):                           # the mean lies between the geometric and arithmetic means
        a, b = (a + b) / num(2), (a * b).sqrt()
    return I(min(a.lo, b.lo), max(a.hi, b.hi))


def yes(text, truth):
    print(text, 'PROVED' if truth else 'FAILED')
    assert truth


cert = json.load(open('certificate.json'))
N = cert['observations']
assert N == 10**6 and cert['error'] == '0.01'
delta = num(1, 100)

e3 = exp(3)
r = (e3 - num(1)/e3) / (e3 + num(1)/e3)           # tanh 3
rc = num(2) / (e3 + num(1)/e3)                    # sech 3
C = agm(num(1), r) / agm(num(1), rc) * num(2) / PI
print('capacity C =', C.show(12))
astar = PI / num(2).sqrt() * (exp(3, 2) + exp(-3, 2)) / num(2)
print('A* = (pi/sqrt 2) cosh(3/2) =', astar.show(8))
e = astar.times(8*N) / exp_i(num(34) / C)
yes(f'17 free points suffice for any data: error at most {above(e)}.', e.hi <= delta.lo)
e = astar.times(4*N) / exp_i(num(33) / C)
yes(f'33 original observations suffice for any data: error at most {above(e)}.', e.hi <= delta.lo)


def cluster(name):
    d = cert[name]
    k, n = d['points'], d['counts']
    assert d['unit'] == '0.01' and len(k) == len(n) and sum(n) == N and min(n) >= 1
    assert all(a < b for a, b in zip(k, k[1:])) and -300 <= k[0] and k[-1] <= 300
    B = []
    for a in k:
        v = num(1)
        for b in k:
            if a != b:
                v = v * tanh_half(abs(a - b), 100)
        B.append(v)
    return n, B


n, B = cluster('needs_original')
m = len(n) - 1
need = (num(2*m) / PI + num(4)) * delta
least = min(b.times(c).lo for b, c in zip(B, n))
yes(f'stored data with {m+1} distinct values need all {m+1} of them: margin factor at least {(I(least, least) / need).show(4)}.', least > need.hi)
n, B = cluster('needs_free')
m = len(n) - 1
s = I(0, 0)
for b, c in zip(B, n):
    s = s + num(1) / (b * b).times(c)
v = (num(4*m) / PI + num(4)) * delta * s
yes(f'stored data with {m+1} distinct values need at least {m+1} free points: quotient at most {above(v, 4)}, below 1.', v.hi < ONE)

d = cert['data']
assert d['first'] == -300 and d['unit'] == '0.01' and len(d['counts']) == 601 and sum(d['counts']) == N and min(d['counts']) >= 1
SCALE = {'0.01': 100, '1e-3': 10**3, '1e-6': 10**6, '1e-8': 10**8}


def rule(name):
    q = cert[name]
    ns, ws = SCALE[q['node_unit']], SCALE[q['weight_unit']]
    assert len(q['nodes']) == len(q['weights']) and min(q['weights']) > 0 and sum(q['weights']) == N*ws
    assert all(-3*ns <= a <= 3*ns for a in q['nodes']) and len(set(q['nodes'])) == len(q['nodes'])
    points = [(tanh_half(j - 300, 100), c*ws) for j, c in enumerate(d['counts'])]
    if name == 'original':
        assert ns == 100
    points += [(tanh_half(a, ns), -w) for a, w in zip(q['nodes'], q['weights'])]
    total = I(0, 0)
    for i, (a, u) in enumerate(points):
        for b, w in points[:i]:
            total = total + (num(1) / (num(1) - a*b)).times(2*u*w)
        total = total + (num(1) / (num(1) - a*a)).times(u*u)
    total = I(max(total.lo, 0), total.hi)
    err = PI / num(2).sqrt() * total.sqrt() / num(ws)
    yes(f'{name} rule with {len(q["nodes"])} points for the stored data: error at most {above(err)}.', err.hi <= delta.lo)


rule('free')
rule('original')
print('all claims proved')
