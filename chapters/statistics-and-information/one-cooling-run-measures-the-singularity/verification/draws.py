"""Three estimates of the exponent from the same N draws of the reference law. Floating-point simulation with a fixed seed.

usage: uv run --no-project --with numpy==2.2.6 python draws.py > runs/draws.txt     about a minute
       python3 -B draws.py --check                                                  reads runs/draws.txt, standard library only

Printed is the median absolute error, the exponent being 1:
  path        the maximum likelihood estimate from one path up to t, cut at sqrt(log t), with m known, where 1/Z(t) = N/5
  two levels  the counts at a and a^(sqrt2-1), where a is the k-th smallest loss, k = floor((log N)^(5/2)), with m known
  root        the logarithm of the largest real zero of the polynomial in the counts at a, ea, ..., e^m a, k = floor(1.5 N^(2/3))
Losses: m = 1: density proportional to 1+x on (0,1), K = x, so F(a) = (2a+a^2)/3; m = 2: K = x1 x2 on the unit square, F(a) = a(1+log(1/a)).
1000 runs for N = 10^4 and 10^5, 200 runs for N = 10^6. A simulation proves nothing. The check asks only that in every line
both direct estimates have a smaller median error than the path.
"""
from pathlib import Path
import re
import sys

if '--check' in sys.argv:
    lines = (Path(__file__).resolve().parent / 'runs/draws.txt').read_text().splitlines()
    bad = len(lines) != 6
    for line in lines:
        path, two_levels, zero = map(float, re.search(r'path ([\d.]+), two levels ([\d.]+), root ([\d.]+)', line).groups())
        ok = max(two_levels, zero) < path
        bad += not ok
        print('ok ' if ok else 'BAD', line)
    print('all in order' if not bad else f'{bad} faults')
    sys.exit(bool(bad))

import numpy as np  # noqa: E402


def path_estimate(K, y, t, m):
    """The estimate of the section on one path, from the race with losses K and heights y on 1 <= n <= t."""
    order = np.argsort(K)
    k, ly = K[order], np.log(y[order])
    keep = np.r_[True, ly[1:] < np.minimum.accumulate(ly)[:-1]]
    k, ly = k[keep][::-1], ly[keep][::-1]          # k decreasing, height increasing
    hull = []
    for p in zip(k, ly):                             # lower envelope of ly + n k; the winner moves to smaller k
        while len(hull) > 1 and (p[1] - hull[-1][1]) * (hull[-2][0] - hull[-1][0]) <= (hull[-1][1] - hull[-2][1]) * (hull[-1][0] - p[0]):
            hull.pop()
        hull.append(p)
    k, ly = map(np.array, zip(*hull))
    change = (ly[1:] - ly[:-1]) / (k[:-1] - k[1:])
    lo, hi = np.r_[0, change], np.r_[change, np.inf]
    win = (hi > 1) & (lo < t)
    ns = np.r_[1, change[(change > 1) & (change < t)], t]
    lv = np.array([np.min(ly + n * k) for n in ns])
    T = np.log(t)
    s = np.linspace(np.sqrt(T), T + 12, 1500)
    ystar = np.max(lv[:, None] - ns[:, None] * np.exp(-s)[None], axis=0)
    w = np.log(1 / k[win])
    w = w[w >= np.sqrt(T)]
    if not len(w):
        return np.nan
    a, b = .02, 20.
    for _ in range(40):                              # the mean of s under the weight decreases with l
        l = (a + b) / 2
        g = ystar - l * s + (m - 1) * np.log(s)
        g = np.exp(g - g.max())
        a, b = (l, b) if (g @ s) / g.sum() > w.mean() else (a, l)
    return (a + b) / 2


def two(K, m):
    N = len(K)
    k = int(np.log(N) ** 2.5)
    s1 = -np.log(np.partition(K, k - 1)[k - 1])
    s2 = s1 * (2 ** .5 - 1)
    return (np.log(np.sum(K <= np.exp(-s2)) / np.sum(K <= np.exp(-s1))) + (m - 1) * np.log(s1 / s2)) / (s1 - s2)


def root(K, m):
    N = len(K)
    k = int(N ** (2 / 3) * 1.5)                      # l = beta = 1; a is the lowest level
    a = np.partition(K, k - 1)[k - 1]
    f = [np.sum(K <= a * np.exp(m - i)) for i in range(m + 1)]
    q = [f[0], -f[1]] if m == 1 else [f[0], -2 * f[1], f[2]]
    r = np.roots(q[::-1])
    r = r[abs(r.imag) < 1e-9].real
    return np.log(r.max()) if len(r) else np.nan


def compare():
    rng = np.random.default_rng(2)
    for m in (1, 2):
        for N, reps in ((10 ** 4, 1000), (10 ** 5, 1000), (10 ** 6, 200)):
            err = []
            u = (np.arange(400000) + .5) / 400000 * 60   # grid in s = log 1/K for Z
            dens = np.exp(-u) * (1 + np.exp(-u)) / 1.5 if m == 1 else np.exp(-u) * u
            t = 1.
            while (dens * np.exp(-t * np.exp(-u))).sum() * 60 / 400000 > 5 / N:
                t *= 1.02
            for _ in range(reps):
                if m == 1:
                    K = np.sqrt(1 + 3 * rng.random(N)) - 1
                else:
                    K = rng.random(N) * rng.random(N)
                y = np.cumsum(rng.exponential(size=N))
                err.append([path_estimate(K, y, t, m) - 1, two(K, m) - 1, root(K, m) - 1])
            e = np.abs(np.where(np.isnan(err), np.inf, err))
            q = np.median(e, axis=0)
            print(f'm={m} N={N} log t={np.log(t):.2f}: median error path {q[0]:.4f}, two levels {q[1]:.4f}, root {q[2]:.4f}; '
                  f'path by its limit law {0.6745 * np.sqrt(24 / np.log(t) ** 3):.4f}')


compare()
