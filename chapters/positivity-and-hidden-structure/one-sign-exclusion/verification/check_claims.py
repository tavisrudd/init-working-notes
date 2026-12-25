"""Exact checks for the open asymmetric exclusion process.  Standard library only, a few seconds.  Usage: python3 -B check_claims.py

Particles on sites 1..N: 10 -> 01 at rate 1, 01 -> 10 at rate q; entry at site 1 at rate al, exit at site N at rate be.
Check 5 also has exit at site 1 at rate ga and entry at site N at rate de.  Stationary laws come from the balance equations alone.
"""
from fractions import Fraction as F
from itertools import combinations, product


def stationary(N, q, al, be, ga=F(0), de=F(0)):
    """Exact solution of the balance equations, normalised to total mass 1."""
    states = list(product((0, 1), repeat=N))
    index = {s: k for k, s in enumerate(states)}
    n = len(states)
    M = [[F(0)] * (n + 1) for _ in range(n)]

    def move(s, t, rate):
        M[index[t]][index[s]] += rate
        M[index[s]][index[s]] -= rate

    for s in states:
        move(s, (1 - s[0],) + s[1:], ga if s[0] else al)
        move(s, s[:-1] + (1 - s[-1],), be if s[-1] else de)
        for k in range(N - 1):
            if s[k] != s[k + 1]:
                move(s, s[:k] + (s[k + 1], s[k]) + s[k + 2:], F(1) if s[k] else q)
    M[-1] = [F(1)] * (n + 1)
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c])
        M[c], M[p] = M[p], M[c]
        pivot = M[c][c]
        M[c] = [x / pivot for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                m = M[r][c]
                M[r] = [x - m * y for x, y in zip(M[r], M[c])]
    return {s: M[k][n] for s, k in index.items()}


def table(f, i, j, context):
    """Weights of (w_i, w_j).  context maps every other site to a pair: weight of a hole, weight of a particle."""
    Z = {(s, t): F(0) for s in (0, 1) for t in (0, 1)}
    for w, value in f.items():
        for k, pair in context.items():
            value *= pair[w[k]]
        Z[w[i], w[j]] += value
    return Z


def delta(Z):
    return Z[1, 1] * Z[0, 0] - Z[1, 0] * Z[0, 1]


def sign(x):
    return (x > 0) - (x < 0)


def increasing_events(n):
    points = list(product((0, 1), repeat=n))
    events = []
    for mask in range(1, 2 ** len(points) - 1):
        U = {p for k, p in enumerate(points) if mask >> k & 1}
        if all(p[:k] + (1,) + p[k + 1:] in U for p in U for k in range(n)):
            events.append(U)
    return events


# Check 1: sign law in all contexts, the explicit pattern, and the current.
PATTERNS = ((F(1), F(0)), (F(0), F(1)), (F(1), F(1)), (F(1), F(1, 7)), (F(1), F(9)))
RATES = (F(1, 4), F(1, 2), F(1), F(3))
count = {-1: 0, 0: 0, 1: 0}
contexts = 0
for N in (2, 3, 4):
    for q in (F(0), F(1, 2), F(4, 5)):
        points = list(product(RATES, repeat=2)) + [((1 - q) / 3, 2 * (1 - q) / 3), ((1 - q) / 5, (1 - q) / 3)]
        if N == 4:
            points = points[::3] + points[-2:]
        for al, be in points:
            f = stationary(N, q, al, be)
            a, b = (1 - q) / al - 1, (1 - q) / be - 1
            expected = sign(1 - q - al - be)
            assert min(f.values()) > 0 and expected == sign(a * b - 1)
            count[expected] += 1
            scale = (1 + a) ** N / f[(0,) * N]          # the weight f of the text has f(0,...,0) = (1+a)^N
            for i, j in combinations(range(N), 2):
                others = [k for k in range(N) if k not in (i, j)]
                for choice in product(PATTERNS, repeat=N - 2):
                    assert sign(delta(table(f, i, j, dict(zip(others, choice))))) == expected
                    contexts += 1
                Z = table(f, i, j, {k: PATTERNS[0] if k < i else PATTERNS[1] for k in others})
                I, J = i + 1, j + 1                     # sites are numbered from 1 in the text
                assert delta(Z) * scale ** 2 == (1 - q) * (a * b - 1) * (1 + a) ** (2 * I - 1) \
                    * (1 + b) ** (2 * N - I - J) * (1 + q * b) ** (J - I - 1)
            rho = [sum(v for w, v in f.items() if w[k]) for k in range(N)]
            current = al * (1 - rho[0])
            for k in range(N - 1):
                cov = sum(v for w, v in f.items() if w[k] and w[k + 1]) - rho[k] * rho[k + 1]
                mean_field = rho[k] * (1 - rho[k + 1]) - q * rho[k + 1] * (1 - rho[k])
                assert mean_field - current == (1 - q) * cov
print(f'1. sign law, N = 2, 3, 4: {contexts} contexts; rate points with sign -, 0, +: {count[-1]}, {count[0]}, {count[1]}; '
      'explicit pattern and current agree')


# Check 2: negative association for al, be >= 1 - q, N = 3, all increasing events on complementary sets.
EVENTS = {n: increasing_events(n) for n in (1, 2)}
pairs = 0
for q, al, be in ((F(0), F(1), F(1)), (F(1, 2), F(1), F(1)), (F(9, 10), F(1), F(1)), (F(1, 2), F(1, 2), F(3)), (F(1, 5), F(4, 5), F(4, 5))):
    f = stationary(3, q, al, be)
    for fields in ((1, 1, 1), (F(1, 7), 9, 2)):
        g = {w: v * F(fields[0]) ** w[0] * F(fields[1]) ** w[1] * F(fields[2]) ** w[2] for w, v in f.items()}
        total = sum(g.values())
        for k in range(3):
            rest = [m for m in range(3) if m != k]
            for U, U2 in product(EVENTS[1], EVENTS[2]):
                in_U = {w for w in g if (w[k],) in U}
                in_U2 = {w for w in g if tuple(w[m] for m in rest) in U2}
                both = sum(g[w] for w in in_U & in_U2)
                assert both * total <= sum(g[w] for w in in_U) * sum(g[w] for w in in_U2)
                pairs += 1
print(f'2. negative association, N = 3: {pairs} pairs of increasing events')


# Check 3: TASEP weights as polynomials in x, y, and the positive quotient, for patterns and field 1 on the other sites.
def add(p, r, factor=1):
    out = dict(p)
    for key, value in r.items():
        out[key] = out.get(key, 0) + factor * value
    return {key: value for key, value in out.items() if value}


def times(p, r):
    out = {}
    for (i, j), u in p.items():
        for (k, l), v in r.items():
            out[i + k, j + l] = out.get((i + k, j + l), 0) + u * v
    return out


def tasep_weight(w):
    """Normal ordering with de = 1: a word is a sum of e^m d^n, whose value is x^m y^n."""
    ordered = {(0, 0): 1}
    for bit in w:
        new = dict(ordered)
        for (m, n), v in ordered.items():
            key = (m, n + 1) if bit else ((m, n - 1) if n else (m + 1, 0))
            new[key] = new.get(key, 0) + v
        ordered = new
    return ordered


quotients = 0
for N in (2, 3, 4, 5):
    f = {w: tasep_weight(w) for w in product((0, 1), repeat=N)}
    if N <= 3:
        al, be = F(2, 7), F(3, 5)
        law, x, y = stationary(N, F(0), al, be), 1 / al - 1, 1 / be - 1
        value = {w: sum(v * x ** m * y ** n for (m, n), v in p.items()) for w, p in f.items()}
        assert all(law[w] * sum(value.values()) == value[w] for w in f)
    for i, j in combinations(range(N), 2):
        others = [k for k in range(N) if k not in (i, j)]
        for choice in product((0, 1, None), repeat=N - 2):
            Z = {(s, t): {} for s in (0, 1) for t in (0, 1)}
            for w, p in f.items():
                if all(c is None or w[k] == c for k, c in zip(others, choice)):
                    Z[w[i], w[j]] = add(Z[w[i], w[j]], p)
            rest = add(times(Z[1, 0], Z[0, 1]), times(Z[1, 1], Z[0, 0]), -1)      # -Delta, to be divided by 1 - xy
            degree = max(m + n for m, n in rest)
            Q = {}
            for m, n in sorted((key for key in product(range(degree + 1), repeat=2)), key=sum):
                c = rest.get((m, n), 0) + Q.get((m - 1, n - 1), 0)
                if c:
                    Q[m, n] = c
            assert add(Q, times(Q, {(1, 1): 1}), -1) == rest and min(Q.values()) > 0 and Q[0, 0] > 0
            quotients += 1
print(f'3. positive quotient, N = 2, ..., 5: {quotients} contexts')


# Check 4: the two-row law for q = 0, al = be = 1, and the polynomial of the example for N = 10.
def two_row(N, choices):
    """Sum over (w_1, eta_1, w_2, ...) with every partial sum up to a pair k at least k and total N.
    choices[position] lists the allowed (bit, degree in t).  Returns {degree: number}."""
    state = {(0, 0): 1}
    for position, allowed in enumerate(choices):
        new = {}
        for (total, degree), v in state.items():
            for bit, t in allowed:
                key = (total + bit, degree + t)
                new[key] = new.get(key, 0) + v
        k = (position + 1) // 2
        state = new if position % 2 == 0 else {key: v for key, v in new.items() if key[0] >= k}
    return {degree: v for (total, degree), v in state.items() if total == N}


free, marked, present, absent = ((0, 0), (1, 0)), ((0, 0), (1, 1)), ((1, 0),), ((0, 0),)
for N, catalan in ((3, 14), (4, 42)):
    law = stationary(N, F(0), F(1), F(1))
    number = {w: two_row(N, [c for bit in w for c in (((bit, 0),), free)])[0] for w in law}
    assert sum(number.values()) == catalan and all(law[w] == F(number[w], catalan) for w in law)
word = {'w1': present, 'e1': present, 'w2': marked, 'e2': marked, 'w3': marked, 'e3': marked, 'w4': absent, 'e4': marked, 'w5': absent,
        'e5': marked, 'w6': present, 'e6': present, 'w9': absent, 'w10': absent}
p = two_row(10, [word.get(f'{row}{k}', free) for k in range(1, 11) for row in 'we'])
assert p == {6: 1, 5: 36, 4: 225, 3: 400}
b2, c2, d2 = 36, 225, 400
disc = b2 ** 2 * c2 ** 2 - 4 * c2 ** 3 - 4 * b2 ** 3 * d2 - 27 * d2 ** 2 + 18 * b2 * c2 * d2
assert disc == -602100
print('4. two-row law: 14 and 42 configurations for N = 3, 4, first row stationary; N = 10: '
      't^6 + 36t^5 + 225t^4 + 400t^3, discriminant of the cubic', disc)


# Check 5: exit at site 1 and entry at site N as well.
f = stationary(2, F(9, 10), F(1, 3), F(1, 3), F(3, 5), F(3, 5))
unit = f[1, 1] / 573
weights = {w: v / unit for w, v in f.items()}
assert weights == {(1, 1): 573, (0, 0): 573, (1, 0): 478, (0, 1): 744}
assert all(10 * z * z - 11 * z - 18 == 0 for z in (F(2), F(-9, 10)))
print('5. four boundary rates, a = b = 2: weights 573, 573, 478, 744, Delta =', delta(weights))
print('all checks passed')
