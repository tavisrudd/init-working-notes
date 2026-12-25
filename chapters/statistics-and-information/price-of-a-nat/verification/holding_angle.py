# Section "Holding the signal", the pair with an angle, in floating point. One mode, gamma = G = Var X = 1.
# Given X = x: Y1 ~ N(c x, 1), and beta has the density (1 + eps sin(w x) cos beta)/(2 pi), eps = 1/2.
# For information I = 1/4 and several w the gain c is found by bisection. Then:
#   1. the velocities (lam - 1) delta, v_1, v_beta of the lemma have a divergence-free current (finite differences);
#   2. both heats, computed from the drifts, meet the floors -k^2/4 (strength k = 2 s) and 0 (strength k = s), s^2 = E delta^2.
# Replay: uv run -q --no-project --with numpy python -B holding_angle.py     (a few seconds)
import math
import numpy as np

EPS, TAU = .5, 2 * math.pi
xg = np.linspace(-9, 9, 1201); wx = np.exp(-xg**2 / 2); wx /= wx.sum()
zg, wz = np.polynomial.hermite_e.hermegauss(24); wz = wz / wz.sum()
bg = np.arange(48) * TAU / 48


def velocities(x, y, b, c, w, lam):
    q = 1 + EPS * np.sin(w * x) * np.cos(b)                     # 2 pi p_2
    d2 = EPS * w * np.cos(w * x) * np.cos(b) / q                # d/dx log p_2
    delta = c * (y - c * x) + d2
    A = EPS * w * np.cos(w * x) * np.sin(b); dA = -EPS * w**2 * np.sin(w * x) * np.sin(b)      # times 2 pi
    v1 = (lam - 1) * c * (delta - x)
    vb = (1 - lam) * (dA + A * (c * (y - c * x) - x)) / q
    return delta, v1, vb


def density(x, y, b, c, w):
    return np.exp(-x**2 / 2 - (y - c * x)**2 / 2) * (1 + EPS * np.sin(w * x) * np.cos(b))


def information(c, w):
    # log density of the angle given x, minus that of (Y1, beta) with Y1 ~ N(0, 1 + c^2) and X given Y1 ~ N(c y/(1 + c^2), 1/(1 + c^2))
    u = 1 + c * c; y = np.linspace(-9, 9, 721); py = np.exp(-y**2 / 2); py /= py.sum(); y = y * math.sqrt(u)
    h = lambda a: ((1 + a[:, None] * np.cos(bg)) * np.log(1 + a[:, None] * np.cos(bg))).mean(1)
    return .5 * math.log(u) + (wx * h(EPS * np.sin(w * xg))).sum() - (py * h(EPS * np.exp(-w * w / (2 * u)) * np.sin(w * c * y / u))).sum()


def heats(c, w, k, D):
    X, Z, B = np.meshgrid(xg, zg, bg, indexing='ij'); Y = c * X + Z
    W = wx[:, None, None] * wz[None, :, None] * (1 + EPS * np.sin(w * X) * np.cos(B)) / len(bg)
    s = math.sqrt((W * velocities(X, Y, B, c, w, 1)[0]**2).sum()); lam = k(s) / s
    delta, v1, vb = velocities(X, Y, B, c, w, lam)
    g1, gb = -(Y - c * X), -EPS * np.sin(w * X) * np.sin(B) / (1 + EPS * np.sin(w * X) * np.cos(B))       # gradient of log p in y
    qY = (W * ((v1 + D * g1) * v1 + (vb + D * gb) * vb)).sum() / D
    qX = (W * (-X + lam * delta) * (lam - 1) * delta).sum()
    return s, qY, qX


rng = np.random.default_rng(3); worst = 0
for _ in range(200):
    x, y, b = rng.normal(), rng.normal(), rng.uniform(0, 6.28); c, w, lam, h = .6, 2.3, 1.7, 1e-4
    J = lambda x, y, b: density(x, y, b, c, w) * np.array([(lam - 1) * velocities(x, y, b, c, w, lam)[0], *velocities(x, y, b, c, w, lam)[1:]])
    div = J(x + h, y, b)[0] - J(x - h, y, b)[0] + J(x, y + h, b)[1] - J(x, y - h, b)[1] + J(x, y, b + h)[2] - J(x, y, b - h)[2]
    worst = max(worst, abs(div) / (2 * h))
assert worst < 1e-5
print('the current is free of divergence at 200 random points, within 1e-5')

I = .25; L = math.exp(2 * I) - 1
for w in (0., 2., 4., 6.):
    lo, hi = 0., 5.
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if information(mid, w) < I else (lo, mid)
    s, a, b = heats(lo, w, lambda s: 2 * s, 1e7); _, a1, b1 = heats(lo, w, lambda s: s, 1e7)
    assert s * s > L - 1e-6 and abs(a + s * s) < 1e-4 and abs(b - 2 * s * s) < 1e-6 and abs(a1) < 1e-6 and abs(b1) < 1e-6
    print(f'I = 1/4, w = {w:.0f}: c = {lo:.4f}, s^2 = {s*s:.4f} >= {L:.4f}; strength 2s: tracker {a:.4f}, medium of the signal {b:.4f}; strength s: both 0 within 1e-6')
print('all checks passed')
