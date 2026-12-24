"""Tests for the section on the shortest path between two laws. Standard library only, fixed seed. Used by no proof.

  1. The double sum for the mean number of changes on the geodesic, against direct integration of half the mean difference
     of the scores, for random laws on 6 points; the bounds; the pairs on two points, where it is the total variation distance.
  2. The algorithm for normal laws at distance d: number of proposals against 8(1+2D)/(1+D), D the total variation distance,
     number of changes against the bounds, and a check that 20 times more proposals never change the path.
  3. The race on the mixture path: half the double sum of |p q' - q p'|.
  4. The transport identity for the scores, on a law with 5 values.
  5. A random local search for pairs of laws on 8 points with many changes. It gives a lower bound for the largest value only.
Replay: python3 check_geodesic.py     (about two seconds)
"""
import math
import random

R = random.Random(20261224)
ok = True


def say(good, text):
    global ok
    ok &= bool(good)
    print('ok ' if good else 'BAD', text)


def angle(p, q):
    return math.acos(min(1.0, sum(math.sqrt(a * b) for a, b in zip(p, q))))


def closed(p, q):
    th = angle(p, q)
    c, s = math.cos(th), math.sin(th)
    k = range(len(p))
    A = B = 0.0
    for i in k:
        for j in k:
            x, y = math.sqrt(p[i] * q[j]), math.sqrt(q[i] * p[j])
            A += abs(x * x - y * y)
            B += abs(x - y) * (math.sqrt(p[i] * p[j]) + math.sqrt(q[i] * q[j]))
    return ((th - s * c) * B + (s - th * c) * A) / (2 * s**3), A / 2


def direct(p, q, path, M=2000):
    n, tot, low = len(p), 0.0, 0.0
    for m in range(M):
        t, h = (m + .5) / M, 1e-6
        f, g = path(p, q, t - h), path(p, q, t + h)
        d = [(b - a) / (2 * h) for a, b in zip(f, g)]
        f = path(p, q, t)
        tot += sum(abs(d[i] * f[j] - d[j] * f[i]) for i in range(n) for j in range(n)) / 2 / M
        low += sum(map(abs, d)) / 2 / M
    return tot, low


def geo(p, q, t):
    th = angle(p, q)
    a, b = math.sin((1 - t) * th) / math.sin(th), math.sin(t * th) / math.sin(th)
    return [(a * math.sqrt(x) + b * math.sqrt(y))**2 for x, y in zip(p, q)]


def mix(p, q, t):
    return [(1 - t) * x + t * y for x, y in zip(p, q)]


def least(p, q):
    c = math.cos(angle(p, q))
    out = 0.0
    for x, y in zip(p, q):
        a, b = math.sqrt(x), math.sqrt(y)
        out += (x + y - 2 * c * a * b) * 2 / (1 - c * c) - x - y if a > c * b and b > c * a else abs(x - y)
    return out / 2


G = lambda th: 2 + th * math.cos(th) / math.sin(th)**3 - 1 / math.sin(th)**2


def law(n):
    z = [R.expovariate(1)**2 for _ in range(n)]
    return [x / sum(z) for x in z]


worst = 0.0
for _ in range(12):
    p, q = law(6), law(6)
    e, m = closed(p, q)
    d, low = direct(p, q, geo)
    dm, _ = direct(p, q, mix, 50)
    tv = sum(abs(x - y) for x, y in zip(p, q)) / 2
    th = angle(p, q)
    bound = min(2 * th / math.sqrt(3), G(th))
    if not (abs(d - e) < 1e-4 and abs(low - least(p, q)) < 1e-3 and abs(dm - m) < 1e-5 and tv - 1e-9 <= least(p, q) <= e + 1e-9 <= bound + 2e-9 and tv - 1e-9 <= m <= 2 * tv):
        say(False, f'p={p} q={q}: {e} {d} {low} {least(p, q)} {bound}')
    worst = max(worst, abs(d - e))
say(worst < 1e-4, 'laws on 6 points: double sum, least count, mixture path and all bounds agree with direct integration')
for a, th in ((0.0, 0.7), (0.2, 0.7), (0.4, 0.9)):
    p, q = [math.cos(a)**2, math.sin(a)**2], [math.cos(a + th)**2, math.sin(a + th)**2]
    say(abs(closed(p, q)[0] - abs(p[0] - q[0])) < 1e-12, f'two points, angle {th}: {closed(p, q)[0]:.6f} = total variation distance = sin(angle) sin({2 * a + th:.1f})')
say(max(min(2 * t / math.sqrt(3), G(t)) for t in (i * math.pi / 2e5 for i in range(1, 100001))) < 1.386, 'min(2 theta/sqrt 3, G(theta)) stays below 1.386')

for d in (0.1, 1.0, 3.0, 8.0):
    th = math.acos(math.exp(-d * d / 8))
    tv = math.erf(d / 2 / math.sqrt(2))
    runs, props, changes, wrong = 3000, 0, 0, 0
    for run in range(runs):
        w, V, pts, extra = 0.0, [math.inf, math.inf], [], []
        stop = None
        while True:
            w += R.expovariate(1)
            if stop is None and w >= 8 * max(V):
                stop = w
                if run >= 200:
                    break
            if stop is not None and w > 20 * stop:
                break
            x = R.gauss(0, 1) + (d if R.random() < .5 else 0)
            lp, lq = -x * x / 2, -(x - d)**2 / 2
            ly = math.log(w / 2) + max(lp, lq) + math.log1p(math.exp(-abs(lp - lq)))
            pt = (math.exp((lp - ly) / 2), math.exp((lq - ly) / 2))     # square roots of p/y and q/y
            if stop is None:
                props += 1
                pts.append(pt)
                V = [min(V[0], pt[0]**-2 if pt[0] > 0 else math.inf), min(V[1], pt[1]**-2 if pt[1] > 0 else math.inf)]
            else:
                extra.append(pt)
        # upper envelope of a + r b for r from 0 to infinity
        def walk(P):
            cur, r, n = max(P, key=lambda z: (z[0], z[1])), 0.0, 0
            order = [cur]
            while True:
                nxt = min((((cur[0] - z[0]) / (z[1] - cur[1]), -z[1], z) for z in P if z[1] > cur[1]), default=None)
                if nxt is None:
                    return order
                cur = nxt[2]
                order.append(cur)
        o = walk(pts)
        changes += len(o) - 1
        if extra and walk(pts + extra) != o:
            wrong += 1
    want = 8 * (1 + 2 * tv) / (1 + tv)
    mean = changes / runs
    say(abs(props / runs - want) < 0.7 and wrong == 0 and tv - .05 < mean < min(2 * th / math.sqrt(3), G(th)) + .05,
        f'normal laws at distance {d}: {props / runs:.2f} proposals, formula {want:.2f}; {mean:.3f} changes, between {tv:.3f} and {min(2 * th / math.sqrt(3), G(th)):.3f}; paths changed by further proposals: {wrong}')

xs, ps = [-3.0, -1.0, 0.5, 1.0, 4.0], [.2, .25, .25, .2, .1]
mu = sum(x * a for x, a in zip(xs, ps))
xs = [x - mu for x in xs]
sd = math.sqrt(sum(a * x * x for x, a in zip(xs, ps)))
h, u, W = math.sqrt(3) * sd, 0.0, 0.0
for x, a in zip(xs, ps):
    W += ((h * (2 * (u + a) - 1) - x)**3 - (h * (2 * u - 1) - x)**3) / (6 * h)
    u += a
lhs = sum(a * b * abs(x - y) for x, a in zip(xs, ps) for y, b in zip(xs, ps)) / 2
say(abs(lhs - (sd / math.sqrt(3) - W / (2 * math.sqrt(3) * sd))) < 1e-12, 'transport identity on five points')
best = 0.0
for start in range(6):
    z = [R.random() for _ in range(16)]
    val, step = 0.0, 0.3
    for it in range(5000):
        y = [abs(v + step * R.gauss(0, 1) * (R.random() < .3)) for v in z]
        p, q = [v * v for v in y[:8]], [v * v for v in y[8:]]
        p, q = [v / sum(p) for v in p], [v / sum(q) for v in q]
        if (new := closed(p, q)[0]) > val:
            z, val = y, new
        elif it % 200 == 199:
            step *= .8
    if val > best:
        best = val
say(1 < best < 1.386, f'largest mean number of changes found on 8 points: {best:.4f}')
print('all in order' if ok else 'BAD')
raise SystemExit(not ok)
