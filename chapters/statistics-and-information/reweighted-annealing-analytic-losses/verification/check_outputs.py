"""Checks the numbers in the section on computed values against the stored outputs, in seconds. Simulates nothing.

1. Second moments and hitting probabilities: recomputed by the adjoint recursion s <- g^2 P s (from level n down to n_0)
   on another grid, with the stored forward values as reference. Shares: by the midpoint rule on 2^20 points.
2. Pilots in B(3.5) at n = 10^10: a bound for the failure probability that uses no simulation. Let U be Wbar_J on runs that end
   outside T and 0 on the others. A group of N0 runs has a mean below 1/2 if no run ends in T and the mean of U is below 1/2. By
   Chebyshev's inequality this fails with probability at most N0 p + Var(U) / (N0 (1/2 - E U)^2). A pilot fails if at least
   5 of its 9 groups have a mean below 1/2.
3. The quoted counts are read from the outputs of the seeded simulations. For those there is no certificate.
Floating point, no error bounds.
"""
import math, re
import numpy as np
from scipy.linalg import solve_banded

ETA = {'A': None, 'B(2)': 2., 'B(3.5)': 3.5}


def loss(eta, x):
    if eta is None: return np.sin(x)**2
    return np.sin(x / 2)**8 * np.cos(x / 2)**2 * np.exp(3 * np.cos(x))


def top(eta):
    y = np.linspace(0, np.pi, (1 << 20) + 1); v = loss(eta, y); return v.max(), y[v.argmax()]


def share(eta, t):
    x = np.pi * (np.arange(1 << 20) + .5) / (1 << 20); m, xm = top(eta)
    w = np.exp(-(eta or 0) * np.cos(x) - t * loss(eta, x) / m); return w[x < xm].sum() / w.sum()


def adjoint(eta, ratio, J, m=900, tau=1.):
    """E[Wbar^2], P(end in T), E[Wbar; not T], E[Wbar^2; not T] from the last level backwards."""
    s = np.linspace(-12, 12, m + 1); e = 1 / (1 + np.exp(-s)); e = np.pi * (e - e[0]) / (e[-1] - e[0])   # logistic grid
    x = (e[1:] + e[:-1]) / 2; mx, xm = top(eta); K = loss(eta, x) / mx; lr = -(eta or 0) * np.cos(x); vol = np.diff(e); dx = np.diff(x)
    lw = lambda t: lr - np.minimum(t * K, 200)
    def mass(t): w = vol * np.exp(lw(t)); return w / w.sum()
    T = (x < xm).astype(float); F = np.stack([np.ones(m), T, 1 - T, 1 - T], 1); t = ratio**np.arange(J + 1)
    b = mass(t[J])
    for j in range(J - 1, -1, -1):
        l = lw(t[j + 1]); w = vol * np.exp(l); u, v = l[1:], l[:-1]; d = u - v; near = np.abs(d) < 1e-8
        c = tau / 4 * np.where(near, np.exp((u + v) / 2), (np.exp(u) - np.exp(v)) / np.where(near, 1, d)) / dx
        A = np.zeros((3, m)); A[1] = w; A[1, :-1] += c; A[1, 1:] += c; A[0, 1:] = -c; A[2, :-1] = -c
        for _ in range(4): F = solve_banded((1, 1), A, w[:, None] * F, check_finite=False)
        a = mass(t[j]); g = b / a; b = a; F = F * np.stack([g * g, np.ones(m), g, g * g], 1)
    return b @ F


out = open('annealing_weights.txt').read(); worst = 0.
rows = re.findall(r'^(A|B\(\S+\)) +(\d+) +(\d+) +([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+)$', out, re.M); assert len(rows) == 15
for name, k, J, e2, p, a, low in rows:
    k, J, e2, p, a, low = int(k), int(J), float(e2), float(p), float(a), float(low)
    assert J == math.ceil((k * math.log(10))**2)
    f = adjoint(ETA[name], 10**(k / J), J); worst = max(worst, abs(f[0] / e2 - 1))
    assert abs(f[0] / e2 - 1) < .01 and abs(f[1] - p) < 2e-4 + .01 * p and abs(share(ETA[name], 10.**k) - a) < 2e-4 + .01 * a, (name, k, f, share(ETA[name], 10.**k))
    assert low <= e2 and abs(a * a / p - low) < 1e-3 + .03 * low
    if (name, k) == ('B(3.5)', 10): last = f
print(f'1. {len(rows)} second moments, hitting probabilities and shares agree; largest relative difference of a second moment {worst:.4f}')
fixed = [(int(j), float(e)) for j, e in re.findall(r'^ +(\d+) +([\d.]+)(?: +[\d.]+)?$', out, re.M)]; assert len(fixed) == 5
for j, e in fixed: assert abs(adjoint(None, 2., j)[0] / e - 1) < .01
g = (fixed[-1][1] / fixed[-2][1])**.25; assert abs(g - (4 / 3)**.5) < 1e-3
print(f'   fixed ratio 2: five second moments agree; growth per level {g:.4f}, perfect mixing {(4 / 3)**.5:.4f}')
_, p, m1, m2 = last; bad = 32 * p + (m2 - m1 * m1) / (32 * (.5 - m1)**2)
pilot = sum(math.comb(9, i) * (1 - bad)**i * bad**(9 - i) for i in range(5, 10))
assert pilot > .998
print(f'2. B(3.5), n = 10^10, groups of 32: p = {p:.4f}, E U = {m1:.3f}, Var U = {m2 - m1 * m1:.3f}; a pilot of 9 groups fails with probability at least {pilot:.4f}')
sim = re.findall(r'^(\S+) +n = 1e(\d+) .*?: (\d+) of (\d+) pilots fail.*?: ([\d.]+); runs ending in T: ([\d.]+); mean weight of all runs: ([\d.]+)', out, re.M)
assert [(s[0], int(s[2]), int(s[3])) for s in sim] == [('A', 0, 50), ('B(2)', 10, 50), ('B(3.5)', 50, 50)] and sim[2][4:] == ('0.248', '0.0035', '1.122')
for f, want in (('b35-n1e10-groups32', (50, 50)), ('b2-n1e8-groups32', (100, 18)), ('b35-n1e10-groups1024', (4, 0))):
    s = open(f'random-walk-{f}.txt').read(); assert tuple(map(int, re.search(r'pilots=(\d+) failed=(\d+)', s).groups())) == want
print('3. counts of failed pilots as quoted. All checks passed')
