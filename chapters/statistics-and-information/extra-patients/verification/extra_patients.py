"""Exact certificates for the numbers M (size of a population that contains the data) and N (negative mass).

  python3 -B extra_patients.py     prints extra_patients.txt, in under a minute.  Standard library, integers only.

A type is (x(1), ..., x(K); y) with a treatment x(z) for each arm z and a function y: treatments -> outcomes.  Arm z shows (x(z), y(x(z))).
All laws of one data set are scaled to integers of one total S.  Every value is certified on both sides:
  M from above:  a list of types with masses >= 0, total M, whose image in each arm is at least the data;
  N from above:  two such lists, plus and minus, whose images differ by the data exactly; N is at most the total of minus;
  M from below:  functions g_z >= 0 on the points (x, b) with sum_z g_z(x(z), y(x(z))) <= 1 for every type; M >= sum_z <g_z, p_z>;
  N from below:  functions f_z with -1 <= sum_z f_z(x(z), y(x(z))) <= 0 for every type; N >= sum_z <f_z, p_z>.
For at most three arms the functions g_z, less a constant, serve as f_z.
The treatments x(z) are free, so the extreme values over types are found for each y by a maximum or minimum in each arm.
A value is reported only if the two sides agree; otherwise an assertion fails.
"""
import itertools as it
import math
import random


def types_from(rows):
    """rows: for each y a list over the arms of {x: mass}, all of one total.  Returns types with masses and exactly these marginals."""
    out = []
    for y, arms in rows:
        cuts = []
        for d in arms:
            t, c = 0, []
            for x, m in d.items():
                if m:
                    t += m
                    c.append((t, x))
            cuts.append(c)
        assert len({c[-1][0] if c else 0 for c in cuts}) == 1
        at, pos = 0, [0] * len(arms)
        while cuts[0] and pos[0] < len(cuts[0]):
            t = min(c[i][0] for c, i in zip(cuts, pos))
            out.append((tuple(c[i][1] for c, i in zip(cuts, pos)), y, t - at))
            at, pos = t, [i + (c[i][0] == t) for c, i in zip(cuts, pos)]
    return out


def image(types, K, k, m):
    r = [[[0] * m for _ in range(k)] for _ in range(K)]
    for xs, y, w in types:
        assert w > 0
        for z, x in enumerate(xs):
            r[z][x][y[x]] += w
    return r


def max_flow(edges, source, sink):
    """Integer maximum flow by shortest augmenting paths.  edges: {(a, b): capacity}.  Returns the value and the flow on each edge."""
    left, near = dict(edges), {}
    for a, b in edges:
        left.setdefault((b, a), 0)
        near.setdefault(a, []).append(b)
        near.setdefault(b, []).append(a)
    value = 0
    while True:
        prev, todo = {source: None}, [source]
        for a in todo:
            for b in near[a]:
                if b not in prev and left[a, b]:
                    prev[b] = a
                    todo.append(b)
        if sink not in prev:
            return value, {e: c - left[e] for e, c in edges.items()}
        path, b = [], sink
        while prev[b] is not None:
            path.append((prev[b], b))
            b = prev[b]
        step = min(left[e] for e in path)
        for a, b in path:
            left[a, b] -= step
            left[b, a] += step
        value += step


def spread(q, p, k, m):
    """phi_z(y, x) for one arm: each point (x, b) gets the mass p[x][b] from functions y with y(x) = b."""
    pts = [(x, b) for x in range(k) for b in range(m) if p[x][b]]
    e = {('s', ('y', y)): w for y, w in q.items()}
    e.update({(('y', y), ('p', x, b)): w for y, w in q.items() for x, b in pts if y[x] == b})
    e.update({(('p', x, b), 't'): p[x][b] for x, b in pts})
    value, f = max_flow(e, 's', 't')
    assert value == sum(p[x][b] for x, b in pts)
    out = {y: {x: 0 for x in range(k)} for y in q}
    for (a, c), w in f.items():
        if a[0] == 'y' and c != 't':
            out[a[1]][c[1]] += w
    return out


def check_M(p, q, g, one, k, m):
    """q: masses of the functions y.  g[z][x][b] with bound `one` for every type.  Returns the total of q after both checks."""
    K, total = len(p), sum(q.values())
    rows = []
    for y in q:
        arms = []
        for z in range(K):
            d = dict(spread_cache[z][y])
            d[0] += q[y] - sum(d.values())
            arms.append(d)
        rows.append((y, arms))
    r = image(types_from(rows), K, k, m)
    assert all(r[z][x][b] >= p[z][x][b] for z in range(K) for x in range(k) for b in range(m))
    assert all(v >= 0 for a in g for c in a for v in c)
    assert all(sum(max(g[z][x][y[x]] for x in range(k)) for z in range(K)) <= one for y in it.product(range(m), repeat=k))
    assert sum(g[z][x][b] * p[z][x][b] for z in range(K) for x in range(k) for b in range(m)) == one * total
    return total


Y2 = list(it.product((0, 1), repeat=2))


def forms(p):
    """The eight numbers of the theorem for k = m = 2, times 6: name, weight, and for each term an arm and the points read there."""
    K = range(len(p))
    P = {(x, b): max(K, key=lambda z: p[z][x][b]) for x in (0, 1) for b in (0, 1)}
    T = {(b, c): max(K, key=lambda z: p[z][0][b] + p[z][1][c]) for b in (0, 1) for c in (0, 1)}
    A = lambda x, b: (P[x, b], [(x, b)])
    B = lambda b, c: (T[b, c], [(0, b), (1, c)])
    yield 'one', 6, [(0, [(0, 0), (0, 1), (1, 0), (1, 1)])]
    for x in (0, 1):
        yield 'pearl', 6, [A(x, 0), A(x, 1)]
    for b in (0, 1):
        yield 'bonet', 3, [A(0, b), B(1 - b, 0), B(1 - b, 1)]
        yield 'bonet', 3, [A(1, b), B(0, 1 - b), B(1, 1 - b)]
    yield 'last', 2, [B(b, c) for b, c in Y2]


def formula(p):
    best = {}
    for name, w, terms in forms(p):
        v = w * sum(p[z][x][b] for z, pts in terms for x, b in pts)
        if name not in best or v > best[name][0]:
            best[name] = (v, w, terms)
    return best


def one_data_set(p, S):
    """Certifies the formula for M and, for at most three arms, N = M - 1.  The laws in p have the total S; everything is scaled by 6."""
    global spread_cache
    K, best = len(p), formula(p)
    name = max(best, key=lambda n: best[n][0])
    M6, w, terms = best[name]
    others = max(v[0] for n, v in best.items() if n != name)
    p6 = [[[6 * v for v in r] for r in a] for a in p]
    # q: a flow of value M from the values y(0) to the values y(1), with the capacities of the proof
    pmax = [[max(a[x][b] for a in p6) for b in (0, 1)] for x in (0, 1)]
    tmax = {(b, c): max(a[0][b] + a[1][c] for a in p6) for b, c in Y2}
    cap = {y: M6 - tmax[1 - y[0], 1 - y[1]] for y in Y2}
    row, col = [M6 - pmax[0][1 - b] for b in (0, 1)], [M6 - pmax[1][1 - c] for c in (0, 1)]
    e = {('s', ('r', b)): row[b] for b in (0, 1)}
    e.update({(('c', c), 't'): col[c] for c in (0, 1)})
    e.update({(('r', b), ('c', c)): cap[b, c] for b, c in Y2})
    e['S', 's'] = M6
    value, f = max_flow(e, 'S', 't')
    q = {(b, c): f[('r', b), ('c', c)] for b, c in Y2}
    assert value == M6 == sum(q.values()) and min(cap.values()) >= 0
    spread_cache = [spread(q, a, 2, 2) for a in p6]
    g = [[[0, 0], [0, 0]] for _ in p]
    for z, pts in terms:
        for x, b in pts:
            g[z][x][b] += w
    assert check_M(p6, q, g, 6, 2, 2) == M6
    if K <= 3:
        signed(p6, q, M6 - 6 * S)      # N <= M - 1; the weights g, less a constant, prove N >= M - 1
    return M6, name if M6 > others else None


def signed(p, q, e):
    """The signed law of the proof for few arms: negative mass e = M - 1."""
    K = len(p)
    if e == 0:
        return
    u = [{y: q[y] - sum(spread_cache[z][y].values()) for y in q} for z in range(K)]
    assert all(sum(a.values()) == e for a in u)
    minus, add = [], [{y: {0: 0, 1: 0} for y in q} for _ in range(K)]
    for ys, _, w in types_from([(None, u)]):
        v, xi = next((v, xi) for v in Y2 for xi in it.product((0, 1), repeat=K) if all(v[a] == y[a] for a, y in zip(xi, ys)))
        minus.append((xi, v, w))
        for z in range(K):
            add[z][ys[z]][xi[z]] += w
    plus = types_from([(y, [{x: spread_cache[z][y][x] + add[z][y][x] for x in (0, 1)} for z in range(K)]) for y in q])
    a, b = image(plus, K, 2, 2), image(minus, K, 2, 2)
    assert all(a[z][x][c] - b[z][x][c] == p[z][x][c] for z in range(K) for x in (0, 1) for c in (0, 1))
    assert sum(w for *_, w in minus) == e


def laws(d):
    return [((a, b), (c, d - a - b - c)) for a in range(d + 1) for b in range(d + 1 - a) for c in range(d + 1 - a - b)]


def family(label, data, d):
    n = fit = 0
    lead = {'pearl': 0, 'bonet': 0, 'last': 0}
    for p in data:
        M6, name = one_data_set(p, d)
        n, fit = n + 1, fit + (M6 == 6 * d)
        if name in lead:
            lead[name] += 1
    print(f"{label:<44}{n:>7}{fit:>8}{lead['pearl']:>8}{lead['bonet']:>8}{lead['last']:>8}")


def many_arms(k):
    """One arm for each function u: treatments -> {0, 1}, uniform on the points (x, u(x)).  Scale: S = k (Q-1)(Q-2)."""
    global spread_cache
    F = list(it.product((0, 1), repeat=k))
    Q = len(F)
    S = k * (Q - 1) * (Q - 2)
    p = [[[S // k * (u[x] == b) for b in (0, 1)] for x in range(k)] for u in F]
    q = {y: S // (Q - 1) for y in F}
    spread_cache = [spread(q, a, k, 2) for a in p]
    g = [[[int(u[x] == b) for b in (0, 1)] for x in range(k)] for u in F]
    M = check_M(p, q, g, Q - 1, k, 2)
    # N from above: the signed law of the proof, scaled so that every division is exact
    s, plus, minus = math.factorial(k) * k * (Q - 1), [], []        # the data have the total s Q (Q - 2) here
    for sign, w, out in ((1, s * (Q - 1), plus), (-1, s, minus)):
        rows = []
        for y in F:
            arms = []
            for u in F:
                pts = [x for x in range(k) if (y[x] == u[x]) == (sign == 1)] or list(range(k))
                assert w % len(pts) == 0
                arms.append({x: w // len(pts) for x in pts})
            rows.append((y, arms))
        out += types_from(rows)
    a, b = image(plus, Q, k, 2), image(minus, Q, k, 2)
    D = s * Q * (Q - 2)
    assert all((a[z][x][c] - b[z][x][c]) * k == D * (u[x] == c) for z, u in enumerate(F) for x in range(k) for c in (0, 1))
    N = sum(w for *_, w in minus)
    # N from below: f = 1 on the points of u, 1 - Q on the others, divided by Q (Q - 2)
    f = [[[1 if u[x] == b else 1 - Q for b in (0, 1)] for x in range(k)] for u in F]
    for y in F:
        assert sum(max(a[x][y[x]] for x in range(k)) for a in f) <= 0
        assert sum(min(a[x][y[x]] for x in range(k)) for a in f) >= -Q * (Q - 2)
    assert Q * D == N * Q * (Q - 2)               # each p_u gives f the mean 1
    assert (M - S) * (Q - 1) == S and N * (Q - 2) == D
    print(f"{k} treatments, {Q} arms: M - 1 = 1/{Q - 1}, N = 1/{Q - 2}")


def table():
    """The data of the introduction: 100 people in each of two arms; 110 people contain them; 10 negative people."""
    p = [[[20, 60], [10, 10]], [[50, 5], [15, 30]]]
    plus = [((0, 0), (1, 1), 5), ((0, 1), (1, 1), 40), ((0, 1), (1, 0), 15),
            ((0, 0), (0, 1), 15), ((1, 0), (0, 1), 10), ((0, 0), (0, 0), 15), ((1, 0), (0, 0), 10)]
    a = image(plus, 2, 2, 2)
    minus = [((0, 1), (0, 1), 10)]
    b = image(minus, 2, 2, 2)
    assert all(a[z][x][c] >= p[z][x][c] for z in (0, 1) for x in (0, 1) for c in (0, 1))
    assert all(a[z][x][c] - b[z][x][c] == p[z][x][c] for z in (0, 1) for x in (0, 1) for c in (0, 1))
    assert one_data_set(p, 100) == (660, 'pearl')
    print('table of the introduction: population', sum(w for *_, w in plus), 'negative', sum(w for *_, w in minus), 'per 100')


if __name__ == '__main__':
    table()
    three = [((0, 1), (0, 1)), ((1, 0), (1, 0)), ((0, 1), (1, 0))]
    assert one_data_set(three, 2) == (15, 'bonet')
    print('three arms, example: M = 15/12 = 5/4, N = 1/4')
    for k in (2, 3, 4):
        many_arms(k)
    print()
    print('Two treatments, two outcomes.  M certified by a population and by weights; N = M - 1 by a signed law for up to 3 arms.')
    print('Last three columns: how often this sum alone is the largest number in the formula.')
    print(f"{'data':<44}{'number':>7}{'M = 1':>8}{'Pearl':>8}{'Bonet':>8}{'last':>8}")
    for d, arms in ((2, (1, 2, 3, 4)), (3, (1, 2, 3, 4)), (4, (1, 2, 3))):
        for K in arms:
            family(f'all data, arms: {K}, multiples of 1/{d}', it.combinations_with_replacement(laws(d), K), d)
    rng = random.Random(1)      # random data from laws with at least one empty point
    few = [l for l in laws(12) if any(v == 0 for r in l for v in r)]
    for K in (4, 5, 6):
        family(f'random, arms: {K}, multiples of 1/12', [[rng.choice(few) for _ in range(K)] for _ in range(2000)], 12)
    print('all certificates verified')
