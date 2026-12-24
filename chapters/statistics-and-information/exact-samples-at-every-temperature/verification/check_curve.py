"""Simulations for the sections on the Fisher length and on the whole evidence curve. Standard library only, fixed seed.
They test the statements and are used by no proof.

  1. Race for shifted logistic densities: changes per unit of n, against 1/3 = length/sqrt(3).
  2. Race for K = x^2 on [0,1] with Lebesgue measure, where Z(n) is an error function and every law is sampled exactly.
     k independent runs; largest |log(estimate/Z)| over all t in [0,n], for the estimate k / (sum of first arrivals).
  3. Changes per unit of length for Gibbs laws in the limit, 1/(sqrt(lambda) B(lambda,1/2)), against 1/sqrt(pi) and 1/sqrt(3).
Replay: python3 check_curve.py     (about ten seconds)
"""
import math
import random

R = random.Random(20261223)
ok = True


def logistic(T, runs):
    # candidates: points (x,y) with y <= top * max_n p_n(x); the least value of y/p_n is below top at every n, or the run is repeated
    pad, top, count = 30.0, 18.0, 0
    p = lambda z: math.exp(-abs(z)) / (1 + math.exp(-abs(z)))**2
    steps = 400
    for _ in range(runs):
        pts = []
        # intensity dx dy on y <= top/4 for x in [-pad, T+pad]; thin to the region that can matter
        y = 0.0
        while True:
            y += R.expovariate(T + 2 * pad)
            if y > top / 4:
                break
            x = -pad + R.random() * (T + 2 * pad)
            if y <= top * p(x - min(max(x, 0), T)):
                pts.append((x, math.log(y)))
        def best(n):
            return min(range(len(pts)), key=lambda i: pts[i][1] + abs(pts[i][0] - n) + 2 * math.log1p(math.exp(-abs(pts[i][0] - n))))
        prev = best(0.0)
        for j in range(1, steps + 1):
            count += (cur := best(T * j / steps)) != prev
            prev = cur
    return count / runs / T


def Z(t):
    return 1.0 if t == 0 else math.sqrt(math.pi / t) * math.erf(math.sqrt(t)) / 2


def path(levels):
    """points (log y, x^2) that contain the minimiser for every t in [0, 2^levels]"""
    lev = [0.0] + [2.0**i for i in range(levels + 1)]
    pts, done = [], []
    for n, nn in zip(lev, lev[1:]):
        best = min((a + nn * k for a, k in pts), default=math.inf)
        u, z = 0.0, Z(n)
        while True:
            u += R.expovariate(z)
            if math.log(u) >= best:
                break
            while True:
                x = R.random() if n == 0 else abs(R.gauss(0, 1)) / math.sqrt(2 * n)
                if x <= 1:
                    break
            k, a = x * x, math.log(u) - n * x * x
            if any(a + m * k <= v for m, v in done):
                continue
            pts.append((a, k))
            best = min(best, a + nn * k)
        done.append((n, best))
    return pts


def worst(levels, k):
    """largest |log error| at 1 + levels, for all smaller n too, on a grid of 24 values of t per doubling"""
    runs = [path(levels) for _ in range(k)]
    out, w = [], 0.0
    grid = [0.0] + [2.0**(i / 24) / 1024 for i in range(24 * (10 + levels) + 1)]
    marks = {2.0**m for m in (8, 16, 32)}
    for t in grid:
        s = sum(math.exp(min(a + t * q for a, q in pts)) for pts in runs)
        w = max(w, abs(math.log(k / s / Z(t))))
        if any(abs(t / m - 1) < 1e-9 for m in marks):
            out.append(w)
    return out


rate = logistic(10.0, 1500)
good = abs(rate - 1 / 3) < 0.02
ok &= good
print(f'logistic race: {rate:.4f} changes per unit of n, expected 0.3333', 'ok' if good else 'BAD')

eps, delta = 1.0, 0.1
print('K = x^2 on [0,1]: median and 90 percent point of the largest |log error| over t <= n')
for k in (4, 16, 64):
    cols = [sorted(c) for c in zip(*[worst(32, k) for _ in range(60)])]
    print(f'  k = {k:3d}: ' + ', '.join(f'n = 2^{m}: {c[29]:.3f} {c[53]:.3f}' for m, c in zip((8, 16, 32), cols)))
need = math.ceil(12 / eps**2 * math.log(2 / delta * (2 + 2 * math.log(Z(0) / Z(2.0**32)) / eps)))
bad = sum(worst(32, need)[-1] > eps for _ in range(20))
good = bad <= 2
ok &= good
print(f'accuracy e^(+-1) with probability 0.9 up to n = 2^32: the theorem asks for {need} runs; failures in 20 trials: {bad}', 'ok' if good else 'BAD')

prev = 0.0
for lam in (0.125, 0.5, 1.0, 1.5, 5.0, 50.0):
    r = math.exp(math.lgamma(lam + .5) - math.lgamma(lam)) / math.sqrt(math.pi * lam)
    good = prev < r < 1 / math.sqrt(math.pi)
    ok &= good
    prev = r
    print(f'lambda = {lam:6.3f}: changes per unit of length {r:.4f}', 'ok' if good else 'BAD')
print(f'1/sqrt(pi) = {1 / math.sqrt(math.pi):.4f}, 1/sqrt(3) = {1 / math.sqrt(3):.4f}')
print('all in order' if ok else 'BAD')
raise SystemExit(not ok)
