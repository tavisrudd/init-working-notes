"""Shares of the solutions in two exact counts, in floating point (numerical evidence, no error bound).

First design: intercept and doses 0, 1, 2, 4 with 8, 2, 8, 8 trials, 13 successes and sum of doses over the successes 25. This is
the balanced value. H = prod_k (2 cos((u + b_k v)/2))^N_k on the torus of angles (u, v). The exact count is the mean of H.
The mean over a chamber of {H != 0} is the contribution of the solution in it. Every point of a shifted 700 x 700 grid is
assigned to a chamber by damped Newton ascent of log|H|, which is concave in the chamber, without crossing a wall.
Prints the exact count from the generating polynomial in integers, the number of critical points found, and for each: its share,
its Laplace leading term divided by the exact count, and H at the point divided by H at the estimate.

Second design: three players who meet in pairs, one or two games for each pair, all scores equal. There H = 8 cos(u/2) cos(v/2) cos((u-v)/2)
is positive in the chamber of the estimate and negative in the two others. Prints the exact count and the two parts.

Run: uv run --with numpy==2.5.5 python shares.py
"""
from math import comb
import numpy as np

b, N = np.array([0, 1, 2, 4]), np.array([8, 2, 8, 8])
A = np.stack([np.ones(4), b], 1)

poly = {(0, 0): 1}
for dose, total in zip(b.tolist(), N.tolist()):
    new = {}
    for (i, t), value in poly.items():
        for k in range(total + 1):
            key = (i + k, t + k * dose)
            new[key] = new.get(key, 0) + value * comb(total, k)
    poly = new
row = {t: value for (i, t), value in poly.items() if i == 13}
exact = row[25]
print("exact count", exact, "of", sum(row.values()), "data sets with 13 successes")


def climb(p, steps):
    for _ in range(steps):
        angle = p @ A.T / 2
        c = np.cos(angle)
        g = -(np.tan(angle) * N) @ A / 2
        w = N / (4 * c**2)
        h00, h01, h11 = w.sum(-1), w @ b, w @ (b * b)
        det = h00 * h11 - h01**2
        step = np.stack([(h11 * g[:, 0] - h01 * g[:, 1]) / det, (h00 * g[:, 1] - h01 * g[:, 0]) / det], -1)
        value, scale = (np.log(np.abs(c)) * N).sum(-1), np.ones(len(p))
        cell = np.floor(angle / np.pi - .5)
        for _ in range(40):
            q = (p + scale[:, None] * step) @ A.T / 2
            bad = (np.floor(q / np.pi - .5) != cell).any(-1) | ((np.log(np.abs(np.cos(q))) * N).sum(-1) < value - 1e-12)
            if not bad.any():
                break
            scale = np.where(bad, scale / 2, scale)
        p = p + np.where(bad, 0, scale)[:, None] * step
    return p


G = 700
g = (np.arange(G) + .3819660113) * 2 * np.pi / G
start = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
H = np.prod((2 * np.cos(start @ A.T / 2)) ** N, -1)
end = climb(start, 40)
z = np.exp(1j * end)
_, label = np.unique(np.round(np.concatenate([z.real, z.imag], -1), 4) + 0.0, axis=0, return_inverse=True)
label = label.ravel()
print("critical points", label.max() + 1, " grid mean / exact count %.12f" % (H.mean() / exact))
rows = []
for i in range(label.max() + 1):
    c = np.cos(end[label == i][0] @ A.T / 2)
    info = (A.T * (N / (4 * c**2))) @ A
    top = np.prod((2 * c) ** N)
    rows.append((H[label == i].sum() / G**2 / exact, top / (2 * np.pi * np.sqrt(np.linalg.det(info))) / exact, top / 2.0**26))
for r in sorted(rows, key=lambda r: -r[0]):
    print("share %.6f  leading term %.6f  H ratio %.6f" % r)

G = 4000
g = (np.arange(G) + .5) * 2 * np.pi / G - np.pi
for games in (1, 2):
    plus = minus = 0.0
    for u in g:
        h = 8 * np.cos(u / 2) * np.cos(g / 2) * np.cos((u - g) / 2)
        plus += (np.where(h > 0, h, 0) ** games).sum() / G**2
        minus += (np.where(h < 0, h, 0) ** games).sum() / G**2
    print("three players, games per pair", games, " exact", sum(comb(games, k) ** 3 for k in range(games + 1)),
          " estimate %.5f  two cyclic solutions %.5f" % (plus, minus))
