"""Simulated rejection rates at level 0.05: all assignments against balanced re-draws.

Normal outcomes with variance 1 and a constant shift in the treated arm, absolute difference in
means, 1999 random re-draws, 4000 repetitions, fixed seed. "corrected" rejects when the balanced
p-value is so small that the better of the two bounds of the chapter is at most 0.05.
An illustration with one model and one statistic. No proof uses it. Needs numpy.
"""
import numpy as np

LEVEL, REPETITIONS, DRAWS = 0.05, 4000, 1999


def bound(n, a):
    lo, hi = 0.0, 3.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if 4 * (n - 2) ** 2 * mid ** 3 <= 27 * (a + 2 * mid / 3) else (lo, mid)
    return min(2 * a * (n - 2) / (n - 1) + 1 / (n - 1), a + lo)


def threshold(n):
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if bound(n, mid) <= LEVEL else (lo, mid)
    return lo


rng = np.random.default_rng(1)
for n, shift in ((24, 0), (24, 1.2), (40, 0), (40, 0.9), (100, 0), (100, 0.57)):
    k, cut, rate = n // 2, threshold(n), np.zeros(3)
    for _ in range(REPETITIONS):
        y = rng.standard_normal(n)
        y[:k] += shift
        t = abs(y[:k].sum() - y[k:].sum()) - 1e-12
        full = rng.permuted(np.tile(y, (DRAWS, 1)), axis=1)[:, :k].sum(1)
        half = sum(rng.permuted(np.tile(part, (DRAWS, 1)), axis=1)[:, :k // 2].sum(1) for part in (y[:k], y[k:]))
        p, q = ((1 + (abs(2 * s - y.sum()) >= t).sum()) / (DRAWS + 1) for s in (full, half))
        rate += p <= LEVEL, q <= LEVEL, q <= cut
    print(f"n={n} shift={shift}: all {rate[0] / REPETITIONS:.3f}, balanced {rate[1] / REPETITIONS:.3f}, corrected {rate[2] / REPETITIONS:.3f}")
