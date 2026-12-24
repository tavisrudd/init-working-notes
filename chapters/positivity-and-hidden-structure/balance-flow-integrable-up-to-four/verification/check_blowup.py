"""Floating-point tests of the statements on the blow-up time. No proof rests on them, and there is no certificate.

A  random positive X, n = 4,5,6: sum p_i dq_i = -n dT on the common kernel of the dI_S; d(I,q) is invertible; the I_S commute
B  n = 5, circulant X with entries a, b: I_S = (9/25) (9/5)^(1/3) (a-b) (a^2+3ab+b^2)^(1/3)
C  n = 4: the blow-up time as an elliptic integral of the three sums of opposite entries
D  complete graph, n = 3..6: the integral of the path formula is T on the flow and smaller on five other paths

The state is followed in the time tau with d tau = |X| dt, by DOP853 with tolerance 1e-13. Derivatives are central differences.
Replay: uv run -q --no-project --with numpy --with scipy python -B check_blowup.py
"""
import numpy as np
from scipy.integrate import quad, solve_ivp


def solve(X0):
    """T, the normalised gauge v at time 0 and the Laplacian K."""
    n = len(X0)

    def field(tau, y):
        Z, B, l = y[:n * n].reshape(n, n), y[n * n:2 * n * n].reshape(n, n), y[-2]
        F = Z @ Z
        np.fill_diagonal(F, 0)
        c = np.sum(F * Z)
        return np.concatenate([(F - c * Z).ravel(), (B @ Z - Z.sum() / n * B).ravel(), [-c, np.exp(l)]])

    size = np.linalg.norm(X0)
    start = np.concatenate([(X0 / size).ravel(), np.eye(n).ravel(), [-np.log(size), 0.]])
    y = solve_ivp(field, (0, 30 * np.sqrt(n * (n - 1)) / (n - 2)), start, method='DOP853', rtol=1e-13, atol=1e-15).y[:, -1]
    Z = y[:n * n].reshape(n, n)
    T = y[-1] + np.exp(y[-2]) / np.sum((Z @ Z) * Z)
    g = y[n * n:2 * n * n].reshape(n, n) @ np.ones(n)
    laplacian = lambda v: np.diag((np.outer(v, v) * X0).sum(1)) - np.outer(v, v) * X0
    c_n = n * ((n - 2) / n)**(n - 1)
    scale = (np.prod(g) / (c_n * np.linalg.det(laplacian(g) + 1 / n) / n))**(1 / (n - 2))
    return T, scale * g, laplacian(scale * g)


def data(X0):
    n = len(X0)
    T, v, K = solve(X0)
    D = np.roll(np.eye(n), 1, 0) - np.eye(n)
    M = D.T @ (np.linalg.inv(K + 1 / n) - 1 / n) @ D
    chords = [(a, b) for a in range(n) for b in range(a + 2, n) if b - a <= n - 2]
    return np.array([-M[c] for c in chords]), np.array([-M[i - 1, i] for i in range(n)]), v**2, T


rng = np.random.default_rng(4)
for n in (4, 5, 6):
    X = np.triu(rng.uniform(.3, 1.5, (n, n)), 1)
    X = X + X.T
    pr = [(i, j) for i in range(n) for j in range(i + 1, n)]
    h, (I, q, p, T), dI, dq, dT = 2e-3, data(X), [], [], []
    for i, j in pr:
        r = []
        for t in (1, -1, 2, -2):
            Y = X.copy()
            Y[i, j] += t * h
            Y[j, i] += t * h
            r.append(data(Y))
        d = lambda k: (8 * (r[0][k] - r[1][k]) - (r[2][k] - r[3][k])) / (12 * h)
        dI.append(d(0)), dq.append(d(1)), dT.append(d(3))
    dI, dq, form = np.array(dI), np.array(dq), np.array(dT) + np.array(dq) @ p / n
    assert np.linalg.norm(form - dI @ np.linalg.lstsq(dI, form, rcond=None)[0]) < 1e-9 < 1e-3 < np.linalg.norm(form)
    assert np.linalg.svd(np.hstack([dI, dq]))[1][-1] > .1
    v = np.array([[((i == k) + (j == k)) * X[i, j] for i, j in pr] for k in range(n)])
    w = np.array([[X[i, k] * X[k, j] for i, j in pr] for k in range(n)])
    assert abs(dI.T @ (v.T @ w - w.T @ v) @ dI).max() < 1e-9
print('A p.dq = -n dT, coordinates, commuting I_S: n = 4, 5, 6, errors below 1e-9')

for a, b in ((1., .4), (.3, 1.1), (1., 0.), (.7, .69)):
    X = np.array([[0 if i == j else a if (i - j) % 5 in (1, 4) else b for j in range(5)] for i in range(5)])
    assert np.allclose(data(X)[0], 9 / 25 * (9 / 5)**(1 / 3) * (a - b) * (a * a + 3 * a * b + b * b)**(1 / 3), rtol=0, atol=1e-10)
print('B circulant matrices for n = 5')

for _ in range(4):
    X = np.triu(rng.uniform(0, 2, (4, 4)), 1)
    X = X + X.T
    s = sorted([X[0, 1] + X[2, 3], X[0, 2] + X[1, 3], X[0, 3] + X[1, 2]])
    # x = s[2] + y^2 makes the integrand smooth at the lower end
    f = lambda y: 2 * y / np.sqrt(((s[2] + y * y)**2 - s[2]**2 + s[1]**2) * ((s[2] + y * y)**2 - s[2]**2 + s[0]**2))
    assert abs(quad(f, 0, np.inf, epsabs=1e-12)[0] - solve(X)[0]) < 1e-8
print('C elliptic integral for n = 4')

for n in (3, 4, 5, 6):
    alpha, c_n = (n - 1) / (n - 2), n * ((n - 2) / n)**(n - 1)
    k = 1 / (n - 2)
    K = k * (n * np.eye(n) - 1)
    kappa = k**(n - 1) * n**(n - 2)

    def length(c, e):
        def f(s):
            path, speed = c * s**e, c * e * s**(e - 1)
            return (c_n * kappa / np.linalg.det(np.eye(n) + np.diag(path) @ K))**(2 / n) * np.prod(speed)**(1 / n)
        return sum(quad(f, *r, limit=200)[0] for r in ((0, 1), (1, np.inf)))
    assert abs(length(np.ones(n), np.ones(n)) - 1) < 1e-6
    assert max(length(rng.uniform(.5, 2, n), rng.uniform(1, 2, n)) for _ in range(5)) < 1
print('D path formula, n = 3, 4, 5, 6')
print('all tests passed')
