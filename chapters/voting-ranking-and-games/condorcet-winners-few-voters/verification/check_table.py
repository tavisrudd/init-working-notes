#!/usr/bin/env python3
"""The probability C(m,n) of a Condorcet winner in the impartial culture: the table of the introduction, and the limit law at log m = n.

Three candidates, three voters: enumeration of the 216 profiles.
n = 3: the integral of the chapter, by quadrature; the table uses these values and not the simulated ones.
n = infinity: C(m,oo) = m int phi(x) Phi(x/sqrt 2)^(m-1) dx, by quadrature.
Other entries: simulation with a fixed seed.  With C(m,n) = m E (1-R(x))^(m-1), x uniform on (0,1)^n, write x = Phi_theta(t) with sum t = n/2.
Given t, theta has density proportional to Pi_theta(t)^2, so the mean of (1-R)^(m-1) over theta is a one-dimensional integral, done by the
trapezoid rule; only t is simulated.  Standard errors are printed.  There is no certificate.
usage: check_table.py samples seed
"""
import itertools
import math
import sys
import numpy as np

SAMPLES, SEED = int(sys.argv[1]), int(sys.argv[2])


def tilted_mean(n, logm, samples, rng):
    """Estimate of C(m,n) = m E (1-R)^(m-1), with its relative standard error."""
    y = rng.logistic(size=(samples, n))
    lo, hi = np.full(samples, -80.), np.full(samples, 80.)
    for _ in range(70):
        mid = (lo + hi) / 2
        low = (1 / (1 + np.exp(-(y + mid[:, None])))).sum(1) < n / 2
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    y += lo[:, None]
    lt, lu = -np.logaddexp(0, -y), -np.logaddexp(0, y)            # log t, log(1-t)
    q = np.zeros((samples, n + 1)); q[:, 0] = 1                    # law of the sum of the Bernoulli variables
    for i in range(n):
        t, u = np.exp(lt[:, i:i+1]), np.exp(lu[:, i:i+1])
        new = q * u; new[:, 1:] += q[:, :-1] * t; q = new
    p = np.log(np.maximum(q[:, (n + 1) // 2:], 1e-300))
    k = np.arange((n + 1) // 2) + .5
    T = 10 + 60 / n
    num, den = np.zeros(samples), np.zeros(samples)
    for th in np.linspace(-T, T, 801):
        lp = -np.logaddexp(lt - th / 2, lu + th / 2).sum(1)
        e = p - th * k
        top = e.max(1)
        lr = np.minimum(lp + top + np.log(np.exp(e - top[:, None]).sum(1)), -1e-15)       # log R
        w = np.exp(2 * lp)
        num += w * np.exp(np.expm1(logm) * np.log1p(-np.exp(lr)))
        den += w
    z = num / den
    return z.mean() * math.exp(logm), z.std(ddof=1) / math.sqrt(samples) / z.mean()


def three_voters(m):
    """C(m,3) by the trapezoid rule in the log-odds of the three coordinates."""
    step = .1
    y = np.arange(-45, 45 + step / 2, step)
    x = 1 / (1 + np.exp(-y)); w = x / (1 + np.exp(y)) * step
    X, Y, W = x[:, None], x[None, :], w[:, None] * w[None, :]
    return m * sum(wz * (W * np.exp((m - 1) * np.log1p(-np.minimum(X * Y + z * (X + Y - 2 * X * Y), 1 - 1e-16)))).sum() for z, wz in zip(x, w))


def infinite(m):
    s, step = 0., .001
    for i in range(-12000, 12001):
        x = i * step
        s += math.exp(-x * x / 2 + (m - 1) * math.log(max(.5 * math.erfc(-x / 2), 1e-300)))
    return m * s * step / math.sqrt(2 * math.pi)


def h(xi):
    lo, hi = 1e-9, 400.
    for _ in range(200):
        a = (lo + hi) / 2
        lo, hi = (a, hi) if a / math.tanh(a) - 1 < 1 / xi else (lo, a)
    return 4 / 9 * math.sqrt(6 * math.pi * xi) * math.sinh(a)**4 / (math.sinh(a) * math.cosh(a) - a)


def winner(profile):
    return any(all(sum(r.index(a) < r.index(b) for r in profile) * 2 > len(profile) for b in range(3) if b != a) for a in range(3))


rankings = list(itertools.permutations(range(3)))
none = [p for p in itertools.product(rankings, repeat=3) if not winner(p)]
print('three candidates, three voters:', len(none), 'of', 6**3, 'profiles have no Condorcet winner; each has three different rankings:',
      all(len(set(p)) == 3 for p in none))
rng = np.random.default_rng(SEED)
ns = {3: 40, 5: 16, 7: 8, 13: 3, 21: 2, 41: 1, 101: 1}              # n: multiple of the number of samples
print('C(m,n): value, relative standard error in per cent')
print('        m  log m ', *(f'{f"n={n}":>18s}' for n in ns), '     n=infinity')
for m in (3, 10, 100, 1000, 10**6):
    row = [tilted_mean(n, math.log(m), SAMPLES * f, rng) for n, f in ns.items()]
    print(f'{m:10d} {math.log(m):5.1f} ', *(f'{v:11.4g} {100*e:5.2f}%' for v, e in row), f'{infinite(m):13.5g}', flush=True)
print('n = 3 by quadrature:', ', '.join(f'C({m},3) = {three_voters(m):.6g}' for m in (3, 10, 100, 1000, 10**6)))
print('h(xi):', ', '.join(f'h({x:g}) = {h(x):.4g}' for x in (.5, 1, 2, 5, 10, 100)), f'; 2 sqrt(2 pi) = {2*math.sqrt(2*math.pi):.4g}')
print('limit law sqrt(log m) h(1)/m divided by C(m,n), at n = log m:')
for n, f in ((11, 4), (41, 2), (161, 1)):
    v, e = tilted_mean(n, float(n), SAMPLES * f, rng)
    print(f'  n = log m = {n}: {math.sqrt(n) * h(1) * math.exp(-n) / v:.3f} (relative standard error {100*e:.2f}%)', flush=True)
