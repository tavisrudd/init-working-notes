"""Gains of two rules on SL_2(R) for lopsided noise, by simulation.

Noise: Y in SL_2(R) with density proportional to exp(-alpha tr(D g^T g)), D = diag(e^u, e^-u). The observation is
X = gY. The rules estimate the score of the density of X at X, in the frame X1, X2, U of the chapter. For each
(alpha, u) and three positions g the program prints the sample mean of 2<V, W> - |V|^2, with its standard error, for
the boundary rule (exact value cosh(u)^2) and for the spectral rule (exact value 1).

Y = b k is drawn exactly. The angle sigma has the Poisson kernel as density. Given sigma, y/M22 is inverse Gaussian
and x is normal, with M = k D k^T. The rules read sigma from the last row of X. The score W is computed from the
density of Y by matrix algebra, so nothing in it uses the boundary law. Floating point, fixed seed. No proof uses
these numbers.

Run: uv run --no-project --python 3.14 --with numpy==2.5.5 python sl2_gains.py
Expected output: sl2_gains.txt
"""
import numpy as np

DRAWS, BATCH = 1000000, 100000
X1 = np.array([[0.5, 0.0], [0.0, -0.5]])
X2 = np.array([[0.0, 0.5], [0.5, 0.0]])
U = np.array([[0.0, 0.5], [-0.5, 0.0]])
# A factor in S on the left of g does not change the rules, so the last rows of these matrices differ.
POSITIONS = [np.eye(2), np.array([[1.0, 0.0], [2.0, 1.0]]), np.array([[0.0, -1.0], [1.0, 3.0]])]


def matrix(a, b, c, d):
    return np.stack([np.stack([a, b], -1), np.stack([c, d], -1)], -2)


def draw(rng, alpha, u):
    """Return Y for BATCH independent draws."""
    r = np.tanh(u / 2)
    z = np.exp(2j * np.pi * rng.random(BATCH))
    # The angle k is determined up to sign by sigma, so phi is sigma/2 or sigma/2 + pi.
    phi = np.angle((z + r) / (1 + r * z)) / 2 + np.pi * rng.integers(0, 2, BATCH)
    k = matrix(np.cos(phi), np.sin(phi), -np.sin(phi), np.cos(phi))
    m = k @ np.diag([np.exp(u), np.exp(-u)]) @ np.swapaxes(k, 1, 2)
    y = m[:, 1, 1] * rng.wald(1.0, 2 * alpha, BATCH)
    x = -m[:, 0, 1] * y / m[:, 1, 1] + np.sqrt(y / (2 * alpha * m[:, 1, 1])) * rng.standard_normal(BATCH)
    return matrix(np.sqrt(y), x / np.sqrt(y), np.zeros(BATCH), 1 / np.sqrt(y)) @ k


def score(point, alpha, u):
    """Coordinates of the derivative of -alpha tr(D g^T g) along X1, X2, U."""
    gram = np.swapaxes(point, 1, 2) @ point
    d = np.diag([np.exp(u), np.exp(-u)])
    return np.stack([-2 * alpha * np.einsum('ij,njk,ki->n', d, gram, v) for v in (X1, X2, U)], -1)


def rules(point, u):
    """Coordinates of the boundary rule and of the spectral rule at the observed point."""
    phi = np.arctan2(-point[:, 1, 0], point[:, 1, 1])
    slope = -np.sinh(u) * np.sin(2 * phi) / (np.cosh(u) - np.sinh(u) * np.cos(2 * phi))
    k = matrix(np.cos(phi), np.sin(phi), -np.sin(phi), np.cos(phi))
    out = []
    for ell in (slope, np.zeros(len(phi))):
        v = X1 - ell[:, None, None] * X2 + ell[:, None, None] * U
        v = np.swapaxes(k, 1, 2) @ v @ k
        out.append(np.stack([v[:, 0, 0] - v[:, 1, 1], v[:, 0, 1] + v[:, 1, 0], v[:, 0, 1] - v[:, 1, 0]], -1))
    return out


def main():
    rng = np.random.default_rng(20261223)
    print(f'{DRAWS} draws; mean (standard error)')
    print('alpha    u  position  boundary rule    cosh(u)^2  spectral rule    exact')
    for alpha, u in ((0.5, 0.5), (1.0, 1.0), (2.0, 1.5)):
        gains = [[[] for _ in range(2)] for _ in POSITIONS]
        for _ in range(DRAWS // BATCH):
            noise = draw(rng, alpha, u)
            w = score(noise, alpha, u)
            for i, g in enumerate(POSITIONS):
                for j, v in enumerate(rules(g @ noise, u)):
                    gains[i][j].append((2 * v * w - v * v).sum(1))
        for i, pair in enumerate(gains):
            cells = []
            for values in pair:
                values = np.concatenate(values)
                cells.append(f'{values.mean():6.3f} ({values.std() / DRAWS ** 0.5:.3f})')
            print(f'{alpha:5.1f}  {u:3.1f}  g{i + 1}        {cells[0]}   {np.cosh(u) ** 2:9.3f}  {cells[1]}   1.000')


if __name__ == '__main__':
    main()
