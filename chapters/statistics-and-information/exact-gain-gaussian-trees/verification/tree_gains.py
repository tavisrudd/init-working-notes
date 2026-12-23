"""Gains over maximum likelihood for the precision matrix of a Gaussian tree, by simulation.

Data: nu independent centred Gaussian vectors that are Markov on a tree. S is the sum of z z^T, K(x) the fitted
precision matrix with nu = 1, and Shat its inverse. Loss: tr(((Omega_hat - Omega) Shat)^2). For each tree and rule the
program prints the mean loss of nu K(x), the mean difference of the losses of nu K(x) and of the rule with its
standard error, and the exact gain from the chapter: 8 (p-1)(p-2)/p for the tree rule and p (p-1) for the star rule.

Rule and loss are equivariant under rescaling of the coordinates, so the true variances are 1. Each row has its own
true correlations, listed along the edges in the order of TREES. Rows with nu = 2 or 3 have nu < p. Floating point,
one fixed seed for the whole run. No proof uses these numbers.

Run: uv run --no-project --python 3.14 --with numpy==2.5.5 python tree_gains.py
Expected output: tree_gains.txt
"""
import numpy as np

SAMPLES, BATCH = 2000000, 50000
# Each edge (v, w) attaches the new vertex w to an earlier vertex v. Vertex 0 is the centre of a star.
TREES = {
    'path 3': [(0, 1), (1, 2)],
    'path 4': [(0, 1), (1, 2), (2, 3)],
    'path 5': [(0, 1), (1, 2), (2, 3), (3, 4)],
    'star 4': [(0, 1), (0, 2), (0, 3)],
    'star 5': [(0, 1), (0, 2), (0, 3), (0, 4)],
    'spider 5': [(0, 1), (0, 2), (0, 3), (3, 4)],
}
# Tree, sample size, star rule or tree rule, true correlations.
CASES = [
    ('path 3', 4, False, [0.9, -0.5]),
    ('path 4', 4, False, [0.9, -0.5, 0.3]),
    ('path 4', 10, False, [0.9, -0.5, 0.3]),
    ('path 4', 4, False, [0.5, 0.95, -0.5]),
    ('path 4', 3, False, [0.0, 0.0, 0.0]),
    ('path 4', 2, False, [0.3, 0.8, -0.9]),
    ('path 5', 5, False, [0.9, -0.5, 0.3, 0.7]),
    ('path 5', 5, False, [0.1, 0.9, -0.9, 0.4]),
    ('path 5', 2, False, [0.7, -0.3, 0.6, 0.99]),
    ('spider 5', 5, False, [0.9, -0.5, 0.3, 0.7]),
    ('spider 5', 3, False, [0.0, -0.8, 0.0, 0.9]),
    ('star 5', 5, False, [0.9, -0.5, 0.3, 0.7]),
    ('star 5', 5, True, [0.9, -0.5, 0.3, 0.7]),
    ('star 5', 2, True, [0.0, 0.99, -0.99, 0.5]),
    ('star 4', 4, True, [0.9, -0.5, 0.3]),
]


def fitted_precision(s, edges, degree):
    """Inverse 2x2 blocks over the edges minus (degree - 1)/s_vv on the diagonal."""
    k = np.zeros_like(s)
    for v, w in edges:
        det = s[:, v, v] * s[:, w, w] - s[:, v, w] ** 2
        k[:, v, v] += s[:, w, w] / det
        k[:, w, w] += s[:, v, v] / det
        k[:, v, w] -= s[:, v, w] / det
        k[:, w, v] -= s[:, v, w] / det
    for v, d in enumerate(degree):
        k[:, v, v] -= (d - 1) / s[:, v, v]
    return k


def loss(estimate, omega, shat):
    a = (estimate - omega) @ shat
    return np.einsum('nij,nji->n', a, a)


def simulate(rng, edges, correlations, nu, star):
    p = len(edges) + 1
    degree = np.bincount(np.array(edges).ravel(), minlength=p)
    corr = np.eye(p)
    for (v, w), r in zip(edges, correlations):
        corr[w, :w] = corr[:w, w] = r * corr[v, :w]
    omega = np.linalg.inv(corr)
    base, gain = [], []
    for _ in range(SAMPLES // BATCH):
        z = rng.standard_normal((BATCH, p, nu))
        for (v, w), r in zip(edges, correlations):
            z[:, w] = r * z[:, v] + np.sqrt(1 - r * r) * z[:, w]
        s = z @ np.swapaxes(z, 1, 2)
        k = fitted_precision(s, edges, degree)
        shat = np.linalg.inv(k)
        diagonal = np.einsum('nii->ni', s)
        extra = np.zeros_like(k)
        if star:
            rule = (nu - 1) * k
            extra[:, 0, 0] = p / diagonal[:, 0]
        else:
            rule = (nu - 2 * (1 - 2 / p)) * k
            np.einsum('nii->ni', extra)[:] = 2 * (degree - 1) / diagonal
        reference = loss(nu * k, omega, shat)
        base.append(reference)
        gain.append(reference - loss(rule + extra, omega, shat))
    base, gain = np.concatenate(base), np.concatenate(gain)
    return base.mean(), gain.mean(), gain.std() / SAMPLES ** 0.5


def main():
    rng = np.random.default_rng(20261223)
    print(f'{SAMPLES} samples per row; gain with standard error')
    print('tree      rule  nu  correlations             risk of ML   gain             exact')
    for name, nu, star, correlations in CASES:
        edges = TREES[name]
        p = len(edges) + 1
        base, gain, error = simulate(rng, edges, correlations, nu, star)
        exact = p * (p - 1) if star else 8 * (p - 1) * (p - 2) / p
        print(f'{name:9s} {"star" if star else "tree"}  {nu:2d}  '
              f'{" ".join(f"{r:5.2f}" for r in correlations):23s}  {base:9.2f}   {gain:6.3f} ({error:.3f})   {exact:7.3f}')


if __name__ == '__main__':
    main()
