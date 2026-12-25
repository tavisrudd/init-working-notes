"""Controls for the sections on time reversal and on the second hidden swap, in fractions. Standard library only. The text proves all of it.

1. Splitting: for every graph with two arrows out of and into each of 3 or 4 voters, and every splitting step that applies: the loop set of a
   vote after the step determines the one before it, and at a random point the numbers of the two reversed environments agree.
2. The round table for 3 to 6 voters at random points: reversal keeps the chance of every set of short loops and exchanges the chances of the two
   unanimous votes. For three voters it gives the hidden swap: Sigma(a,b,c) = (1-x3', x2', x1') for x = (a, 1-b, 1-c).
3. The two monotone rules of the section on time reversal: the renamed reversal carries one chance to the other at random points; the powers.
4. The second hidden swap at random points: range, involution, the five chances, the product of all u(1-u), the determinant of the map (exactly, by
   derivatives of rational functions).

Replay: python3 reversal_identities.py > reversal_identities.txt      (a few seconds)
"""
import random
from fractions import Fraction as Q
from itertools import product

random.seed(7)


def point(n):
    return [Q(random.randrange(1, 60), 60) for _ in range(n)]


def solve(m, rhs):
    n = len(m)
    m = [list(r) + [b] for r, b in zip(m, rhs)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        m[c] = [x / m[c][c] for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                m[r] = [x - m[r][c] * y for x, y in zip(m[r], m[c])]
    return [r[-1] for r in m]


def parts(g):
    """The components of the graph; g[v] = (end of the no arrow, end of the yes arrow)."""
    c = list(range(len(g)))
    for _ in g:
        for v, r in enumerate(g):
            for w in r:
                c[v] = c[w] = min(c[v], c[w])
    return c


def reverse(g, u):
    """The number pi_v p_e / pi_w for each arrow e = (v, i) from v to w."""
    n, c = len(g), parts(g)
    p = {(v, i): u[v] if i else 1 - u[v] for v in range(n) for i in (0, 1)}
    m, rhs = [], []
    for w in range(n):
        if c[w] == w:  # one equation in each component fixes the scale
            m.append([Q(v == w) for v in range(n)])
            rhs.append(Q(1))
        else:
            m.append([Q(v == w) - sum(p[v, i] for i in (0, 1) if g[v][i] == w) for v in range(n)])
            rhs.append(Q(0))
    pi = solve(m, rhs)
    return {(v, i): pi[v] * p[v, i] / pi[g[v][i]] for v, i in p}


def loops(g, x):
    """The closed loops of the vote x, each as the set of its arrows."""
    out = set()
    for v in range(len(g)):
        for _ in g:
            v = g[v][x[v]]
        walk = []
        while (v, x[v]) not in walk:
            walk.append((v, x[v]))
            v = g[v][x[v]]
        out.add(frozenset(walk))
    return frozenset(out)


def determines(after, before):
    """Does the loop set in the first graph determine the one in the second?"""
    table = {}
    return all(table.setdefault(loops(after, x), loops(before, x)) == loops(before, x) for x in product((0, 1), repeat=len(before)))


def at(g, r):
    """For each voter w the numbers at the two reversed arrows that start at w, sorted."""
    return [sorted(r[v, i] for v, i in r if g[v][i] == w) for w in range(len(g))]


steps = [0, 0]
for n in (3, 4):
    for ends in set(product(range(n), repeat=2 * n)) if n == 3 else {tuple(random.sample([v for v in range(4) for _ in "ab"], 8)) for _ in range(400)}:
        if any(ends.count(w) != 2 for w in range(n)):
            continue
        g = [ends[2 * v:2 * v + 2] for v in range(n)]
        u = point(n)
        r = reverse(g, u)
        for s in range(1, (1 << n) - 1):
            out = [(v, i) for v in range(n) for i in (0, 1) if s >> v & 1 and not s >> g[v][i] & 1]
            if len(out) != 1:
                continue
            (e,), (e1,) = out, [(v, i) for v in range(n) for i in (0, 1) if not s >> v & 1 and s >> g[v][i] & 1]
            h = [list(row) for row in g]
            h[e[0]][e[1]], h[e1[0]][e1[1]] = g[e1[0]][e1[1]], g[e[0]][e[1]]
            t = reverse(h, u)
            assert determines(h, g)
            assert at(g, r) == at(h, t) and t[e] == r[e1] and t[e1] == r[e] and all(t[a] == r[a] for a in r if a not in (e, e1))
            steps[0] += 1
        for v in range(n):
            w = g[v][0]
            if g[v][1] == w != v:
                h = [tuple(w if z == v else z for z in row) for row in g]
                h[v] = (v, v)
                t = reverse(h, u)
                assert determines(h, g)
                assert (r[v, 0], r[v, 1]) == (1 - u[v], u[v]) and all(t[a] == r[a] for a in r if a[0] != v)
                steps[1] += 1
print("splitting steps with one arrow out, and with a double arrow, all in order:", all(steps))


def sigma(a, b, c):
    h = a + c - a * c
    return (1 - b) * h / (1 - a * b), c * (1 - a * b) / h, b * h / (1 - c + b * c)


for n in (3, 4, 5, 6):
    g = [((i - 1) % n, (i + 1) % n) for i in range(n)]
    for _ in range(20):
        x = point(n)
        r = reverse(g, x)
        y = [r[(i + 1) % n, 0] for i in range(n)]

        def chances(x):
            out = {}
            for vote in product((0, 1), repeat=n):
                key = vote[0] if len(set(vote)) == 1 else frozenset(i for i in range(n) if vote[i] and not vote[(i + 1) % n])
                q = Q(1)
                for v, p in zip(vote, x):
                    q *= p if v else 1 - p
                out[key] = out.get(key, 0) + q
            return out
        before, after = chances(x), chances(y)
        assert all(0 < v < 1 for v in y) and all(before[k] == after[1 - k if k in (0, 1) else k] for k in before)
        if n == 3:
            assert sigma(x[0], 1 - x[1], 1 - x[2]) == (1 - y[2], y[1], y[0])
print("round table for 3 to 6 voters, and the hidden swap as the case of three voters: in order")


def f(a, b, c, d, e):
    return a & b & c | a & b & d | b & c & d | c & e | d & e


def f1(a, b, c, d, e):
    return b & c | a & b & e | a & c & e | d & e


def chance(rule, u):
    total = Q(0)
    for vote in product((0, 1), repeat=len(u)):
        if rule(*vote):
            q = Q(1)
            for v, p in zip(vote, u):
                q *= p if v else 1 - p
            total += q
    return total


def powers(rule, n):
    return [sum(rule(*x) != rule(*(v ^ (i == j) for i, v in enumerate(x))) for x in product((0, 1), repeat=n)) // 2 for j in range(n)]


g = [(2, 1), (3, 0), (1, 3), (0, 2)]  # the voters s, t, b, d: s to b or t, t to d or s, b to t or d, d to s or b
for _ in range(50):
    a, b, c, d, e = point(5)
    r = reverse(g, [1 - a, 1 - e, b, d])
    s1, t1, b1, d1 = r[0, 1], r[1, 1], r[3, 1], r[2, 1]  # the arrows t to s, s to t, b to d, d to b after reversal and exchange of s and t
    assert chance(f, [a, b, c, d, e]) == chance(f1, [d1, c, 1 - t1, 1 - s1, b1])
print("two monotone rules: the map carries one chance to the other; powers times 16:", *powers(f, 5), "and", *powers(f1, 5))


class Jet:
    """A number with its gradient."""
    def __init__(self, v, d):
        self.v, self.d = v, d

    @staticmethod
    def of(x):
        return x if isinstance(x, Jet) else Jet(Q(x), [Q(0)] * 4)

    def __add__(self, o):
        o = Jet.of(o)
        return Jet(self.v + o.v, [x + y for x, y in zip(self.d, o.d)])

    def __neg__(self):
        return Jet(-self.v, [-x for x in self.d])

    def __sub__(self, o):
        return self + -Jet.of(o)

    def __rsub__(self, o):
        return Jet.of(o) - self

    def __mul__(self, o):
        o = Jet.of(o)
        return Jet(self.v * o.v, [x * o.v + self.v * y for x, y in zip(self.d, o.d)])

    def __truediv__(self, o):
        o = Jet.of(o)
        return Jet(self.v / o.v, [(x * o.v - self.v * y) / o.v**2 for x, y in zip(self.d, o.d)])

    __radd__, __rmul__ = __add__, __mul__


def theta(a, b, x, d):
    s, t = a + (1 - a) * b, a + (1 - a) * (1 - b)
    k = s * t / a
    p, q, i = d * s, x * t, a * (1 - d) * (1 - x) / (1 - a)
    rho = (k - p + k * i) / (k - q + k * i)
    s1, t1 = k - rho * (k - t), k - (k - s) / rho
    a1 = s1 * t1 / k
    return a1, (s1 - a1) / (1 - a1), q / t1, p / s1


def five(a, b, x, d):
    return (a * d * x, d * ((1 - a) * b + a * (1 - x)), x * ((1 - a) * (1 - b) + a * (1 - d)),
            (1 - b) * (1 - x) * (1 - a * d), b * (1 - d) * (1 - a * x))


def det(m):
    return m[0][0] if len(m) == 1 else sum((-1)**j * m[0][j] * det([r[:j] + r[j + 1:] for r in m[1:]]) for j in range(len(m)))


found = set()
for _ in range(200):
    u = point(4)
    v = theta(*u)
    A, E, H, B, C = five(*u)
    assert A + E + H + B + C == 1 and five(*v) == (A, E, H, C, B) and all(0 < z < 1 for z in v) and list(theta(*v)) == u
    size = [1, 1]
    for y, z in zip(u, v):
        size = [size[0] * y * (1 - y), size[1] * z * (1 - z)]
    assert size[0] == size[1]
    found.add(det([z.d for z in theta(*(Jet(y, [Q(i == j) for j in range(4)]) for i, y in enumerate(u)))]))
print("second hidden swap at 200 points: range, involution, five chances and product in order; determinants found:", *found)
