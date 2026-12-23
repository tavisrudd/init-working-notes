"""Checks for the trees with an exact value of lambda_0. No proof uses this program.

1. Rational arithmetic: for paths on 3 to 8 vertices, numbers y_e with W_T(y)/4 not above the last column of the table
   of bounds. Every y gives an upper bound, so this proves the column, given the theorem on the convex bound.
2. Rational arithmetic: for four trees with d_v + (number of neighbours that are not leaves) = sigma + 2 at every
   vertex of degree at least 2, W_T(y)/4 at y = 1/sigma between two such vertices and y = 1 on the other edges equals
   p - 5/2 + k (sigma-1)(sigma-2)/8.
3. Simulation: the gain over maximum likelihood of the rule nu K(x) - 4 d log psi_T, against 8 lambda_0. One fixed
   seed for the whole run; every row is printed. The true variances are 1, since rule and loss are equivariant.
4. The least eigenvalue of the rule at one point with nu < sigma, where it is not positive definite.

Run: uv run --no-project --python 3.14 --with numpy==2.5.5 python exact_trees.py
Expected output: exact_trees.txt
"""
from fractions import Fraction as Fr
from itertools import combinations

import numpy as np

from tree_gains import fitted_precision, loss


def caterpillar(*leaves):
    """A path of len(leaves) vertices, the i-th with leaves[i] leaves. Each edge attaches a new vertex."""
    edges = [(i, i + 1) for i in range(len(leaves) - 1)]
    for v, a in enumerate(leaves):
        for _ in range(a):
            edges.append((v, len(edges) + 1))
    return edges


def edge_functional(edges, y):
    """Sum of 1/y_e plus, over pairs of edges, the product of y over the edges strictly between them."""
    p = len(edges) + 1
    path = {0: []}
    for i, (v, w) in enumerate(edges):
        path[w] = path[v] + [i]
    total = sum(1 / t for t in y)
    for v, w in combinations(range(p), 2):
        between = set(path[v]) ^ set(path[w])
        if len(between) < 2:
            continue
        for u in (v, w):  # drop the edge at each end
            between -= {i for i in between if u in edges[i]}
        product = Fr(1)
        for i in between:
            product *= y[i]
        total += product
    return total


def rule(s, nu, edges, degree, exponent):
    """nu K(x) - 4 d log psi_T, psi_T = prod_leaf |x|^(1/4) x_v^(-1/2) prod_other (|x|/(x_v x_w))^(sigma_e/4)."""
    out = nu * fitted_precision(s, edges, degree)
    for v, w in edges:
        det = s[:, v, v] * s[:, w, w] - s[:, v, w] ** 2
        leaf = min(degree[v], degree[w]) == 1
        c = 1 if leaf else exponent
        out[:, v, v] -= c * s[:, w, w] / det
        out[:, w, w] -= c * s[:, v, v] / det
        out[:, v, w] += c * s[:, v, w] / det
        out[:, w, v] += c * s[:, v, w] / det
        if leaf:
            u = v if degree[v] > 1 else w
            out[:, u, u] += 2 / s[:, u, u]
        else:
            out[:, v, v] += c / s[:, v, v]
            out[:, w, w] += c / s[:, w, w]
    return out


def covariance(edges, correlations):
    m = np.eye(len(edges) + 1)
    for (v, w), r in zip(edges, correlations):
        m[w, :w] = m[:w, w] = r * m[v, :w]
    return m


# Values on the edges between vertices of degree at least 2, from one end to the other, and the table entry.
PATHS = [
    (3, [], '0.750'),
    (4, ['1'], '1.500'),
    (5, ['3/4', '3/4'], '2.433'),
    (6, ['7/10', '3/5', '7/10'], '3.415'),
    (7, ['7/10', '11/20', '11/20', '7/10'], '4.410'),
    (8, ['7/10', '11/20', '1/2', '11/20', '7/10'], '5.409'),
]
SPIDER = [(0, 1), (0, 2), (0, 3)] + [(1 + i // 4, 4 + i) for i in range(12)]
FAMILY = [
    ('fork 6', caterpillar(2, 2), 2),
    ('fork 7', caterpillar(2, 0, 2), 2),
    ('path core', caterpillar(3, 1, 3), 3),
    ('star core', SPIDER, 4),
]
# Name, edges, sigma, sample size, exact gain, samples.
RUNS = [
    ('fork 6', caterpillar(2, 2), 2, 2, 28.0, 400000),
    ('fork 7', caterpillar(2, 0, 2), 2, 3, 36.0, 400000),
    ('edge 1,2', caterpillar(1, 2), 2 ** 0.5, 2, 14 + 4 * 2 ** 0.5, 400000),
    ('edge 3,3', caterpillar(3, 3), 3, 2, 48.0, 400000),
    ('path core', caterpillar(3, 1, 3), 3, 4, 66.0, 200000),
]


def main():
    print('paths: p, W/4 at the given y, table entry')
    for p, values, entry in PATHS:
        edges = [(i, i + 1) for i in range(p - 1)]
        y = [Fr(1)] + [Fr(v) for v in values] + [Fr(1)] if p > 2 else [Fr(1)]
        bound = edge_functional(edges, y) / 4
        assert bound <= Fr(entry), (p, float(bound))
        print(f'{p}  {float(bound):.6f}  {entry}')
    print('trees with constant degree sum: p, k, sigma, lambda_0')
    for name, edges, sigma in FAMILY:
        degree = np.bincount(np.array(edges).ravel())
        inner = [min(degree[v], degree[w]) > 1 for v, w in edges]
        k = int((degree > 1).sum())
        value = len(edges) + 1 - Fr(5, 2) + Fr(k * (sigma - 1) * (sigma - 2), 8)
        assert edge_functional(edges, [Fr(1, sigma) if i else Fr(1) for i in inner]) / 4 == value
        print(f'{name:10s} {len(edges) + 1:2d} {k} {sigma} {value}')
    print('simulation: tree, nu, gain (standard error), 8 lambda_0')
    rng = np.random.default_rng(20261223)
    pattern = [0.8, -0.5, 0.3, 0.9, -0.6, 0.2, 0.7, -0.9, 0.4]
    for name, edges, sigma, nu, exact, samples in RUNS:
        degree = np.bincount(np.array(edges).ravel())
        cov = covariance(edges, pattern[:len(edges)])
        omega, root, gains = np.linalg.inv(cov), np.linalg.cholesky(cov), []
        for _ in range(samples // 50000):
            x = root @ rng.standard_normal((50000, len(cov), nu))
            s = x @ x.transpose(0, 2, 1)
            fitted = fitted_precision(s, edges, degree)
            shat = np.linalg.inv(fitted)
            gains.append(loss(nu * fitted, omega, shat) - loss(rule(s, nu, edges, degree, sigma), omega, shat))
        g = np.concatenate(gains)
        print(f'{name:10s} {nu}  {g.mean():.3f} ({g.std(ddof=1) / len(g) ** 0.5:.3f})  {exact:.3f}')
    edges = caterpillar(3, 3)
    degree = np.bincount(np.array(edges).ravel())
    point = covariance(edges, [0.9] + [0.0] * 6)[None]
    print('least eigenvalue, edge 3,3, nu = 2, correlation 0.9:', f'{np.linalg.eigvalsh(rule(point, 2, edges, degree, 3))[0, 0]:.6f}')


if __name__ == '__main__':
    main()
