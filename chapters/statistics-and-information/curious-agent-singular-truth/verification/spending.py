"""Floating-point numbers of the chapter: the table of examples, the points of the figure, and the mean for a^3.

Run: uv run --no-project --with numpy==2.5.5 --with scipy==1.18.1 python -B spending.py
No theorem uses these numbers, and none of them has a proved error bound.

One mean parameter: V(x) is half the variance under the density proportional to
(c+ on u > 0, c- on u < 0) |u|^(2 lambda - 1) exp(-(u - x)^2/2). It is computed by quadrature after u = w^(1/(2 lambda)).

The mean for a^3, E tau with tau = inf{t : V(B_t/sqrt t) <= t}: |B| is followed on a time grid t = lambda + s^2.
On each interval both ends of the region where the agent stays are replaced by chords, shifted by the largest
deviation found at 41 points, so that the region is too small (value too low) or too large (value too high). For a
line the crossing probability of a Brownian bridge is exact, exp(-2 (x - l0)(y - l1)/h), and with two lines
1 - p1 - p2 <= P(no crossing) <= min(1 - p1, 1 - p2). Not bounded: rounding, the quadrature, the deviations between
the 41 points.
"""
import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import hyp1f1

NODES, WEIGHTS = np.polynomial.legendre.leggauss(4000)


def moments(alpha, plus, minus, x):
    """Mean and half the variance at x; alpha = 2 lambda."""
    top = (abs(x) + 9) ** alpha
    u = ((NODES + 1) / 2 * top) ** (1 / alpha)
    r = [0.0, 0.0, 0.0]
    for c, sign in ((plus, 1), (minus, -1)):
        f = c * WEIGHTS * np.exp(-(sign * u - x) ** 2 / 2)
        for j in range(3):
            r[j] += (f * (sign * u) ** j).sum()
    mean = r[1] / r[0]
    return mean, (r[2] / r[0] - mean * mean) / 2


def table():
    z, zw = np.polynomial.hermite_e.hermegauss(80)
    zw = zw / zw.sum()
    cases = [('a^3', 1 / 3, 1, 1), ('a^2', 1 / 2, 1, 0), ('b^2-a^3', 5 / 6, math.sqrt(3), 1), ('density a^2', 3, 1, 1)]
    grid = np.linspace(-9, 9, 1801)
    for name, alpha, plus, minus in cases:
        both = np.array([moments(alpha, plus, minus, x) for x in grid])
        b, v = both.T
        assert np.abs(v - alpha / 2 - b * (grid - b) / 2).max() < 1e-8
        at = np.array([moments(alpha, plus, minus, x) for x in z])
        print(f'{name:12s} lambda {alpha / 2:.4f}  V(0) {v[900]:.4f}  least and largest V on [-9,9] {v.min():.4f} {v.max():.4f}'
              f'  nu {zw @ at[:, 1]:.4f}  mean of b^2 {zw @ at[:, 0] ** 2:.4f}')
    for name, alpha, plus, minus in cases[:3]:
        print('figure', name, ' '.join(f'({x:.1f},{moments(alpha, plus, minus, x)[1]:.3f})' for x in np.arange(-6, 6.01, .4)))


AL = 1 / 3
LAM = AL / 2


def V(x):
    z = x * x / 2
    b = AL * x * hyp1f1(LAM + 1, 1.5, z) / hyp1f1(LAM, .5, z)
    return LAM + b * (x - b) / 2


def bracket(steps=200, nodes=1200, far=7.0):
    peak = minimize_scalar(lambda x: -V(x), bounds=(1, 5), method='bounded', options={'xatol': 1e-12}).x
    top = V(peak)
    g = np.linspace(0, 7, 14001)[1:]
    d = np.diff(V(g))
    assert (d[g[1:] < peak - .01] > 0).all() and (d[g[:-1] > peak + .01] < 0).all()

    def inner(t):
        return 0. if t <= LAM else peak if t >= top else brentq(lambda x: V(x) - t, 0, peak, xtol=1e-13)

    def outer(t):
        return far if t <= V(far) else peak if t >= top else brentq(lambda x: V(x) - t, peak, far, xtol=1e-13)

    s = np.linspace(0, math.sqrt(top - LAM), steps + 1)
    times = LAM + s * s
    gx, gw = np.polynomial.legendre.leggauss(12)
    panels = nodes // 12
    ref = np.concatenate([(gx + 1) / 2 / panels + i / panels for i in range(panels)])
    rw = np.tile(gw / 2 / panels, panels)
    ends = []
    for side in (-1, 1):
        y, w = far * math.sqrt(LAM) * ref, far * math.sqrt(LAM) * rw
        q = 2 * np.exp(-y * y / 2 / LAM) / math.sqrt(2 * math.pi * LAM)
        alive = [1.]
        for a, c in zip(times[:-1], times[1:]):
            h = c - a
            r = np.linspace(0, 1, 41)
            low = np.array([inner(t) * math.sqrt(t) for t in a + r * h])
            high = np.array([outer(t) * math.sqrt(t) for t in a + r * h])
            dl, dh = low - low[0] - r * (low[-1] - low[0]), high - high[0] - r * (high[-1] - high[0])
            e1, e2 = (dl.max(), dh.min()) if side < 0 else (dl.min(), dh.max())
            l0, l1, u0, u1 = max(low[0] + e1, 0), max(low[-1] + e1, 0), high[0] + e2, high[-1] + e2
            if u1 <= l1 or u0 <= l0:
                alive.append(0.)
                q = q * 0
                continue
            x, y, w_new = y, l1 + (u1 - l1) * ref, (u1 - l1) * rw
            k = np.exp(-(y[:, None] - x[None, :]) ** 2 / 2 / h) / math.sqrt(2 * math.pi * h)
            p1 = np.exp(-2 * np.clip(x - l0, 0, None)[None, :] * np.clip(y - l1, 0, None)[:, None] / h)
            p2 = 0.
            if u0 < far * math.sqrt(a) * .999:
                p2 = np.exp(-2 * np.clip(u0 - x, 0, None)[None, :] * np.clip(u1 - y, 0, None)[:, None] / h)
            k *= np.clip(1 - p1 - p2, 0, None) if side < 0 else np.minimum(1 - p1, 1 - p2)
            q, w = k @ (q * w), w_new
            alive.append(float(q @ w))
        alive, dt = np.array(alive), np.diff(times)
        ends.append(LAM + ((alive[1:] if side < 0 else alive[:-1]) * dt).sum())
    print(f'a^3: mean of tau between {ends[0]:.4f} and {ends[1]:.4f} (numerical)')


table()
bracket()
