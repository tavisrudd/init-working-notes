"""Correlation of 1/zeta_1 and 1/zeta_2, zeta_j = int_0^oo exp(sqrt2 beta_j(s) - s) ds, for correlated Brownian motions.

c is the correlation of beta_1 and beta_2. The function phi(x, y) = E exp(-e^x zeta_1 - e^y zeta_2) solves
   (dxx + 2c dxy + dyy - dx - dy) phi = (e^x + e^y) phi.
Write phi = f(x) f(y) + chi with f(x) = 2 e^{x/2} K_1(2 e^{x/2}). Then the correlation is int int chi e^{x+y} dx dy.
The equation for chi is solved by a sinc method on a square grid with step h on [-L, R].
Floating-point arithmetic, no error bound. The case c = -1/2 has the exact value -1/3 and tests the program.
"""
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.special import kv


def correlation(c, h, L, R):
    x = np.arange(-L, R + h / 2, h)
    n = len(x)
    d = np.subtract.outer(np.arange(n), np.arange(n))
    sign = np.where(d % 2 == 0, 1.0, -1.0)
    off = np.where(d == 0, 1, d)
    D1 = np.where(d == 0, 0.0, sign / (off * h))
    D2 = np.where(d == 0, -np.pi**2 / (3 * h * h), -2 * sign / (off * off * h * h))
    # chi = e^{(x+y)/2} g turns dxx - dx - e^x into dxx - 1/4 - e^x, which is symmetric
    lam, V = np.linalg.eigh(D2 - np.diag(0.25 + np.exp(x)))
    B = V.T @ (D1 + 0.5 * np.eye(n)) @ V
    den = lam[:, None] + lam[None, :]
    df = -2 * np.exp(x) * kv(0, 2 * np.exp(x / 2))
    source = -2 * c * np.outer(df, df) * np.exp(-np.add.outer(x, x) / 2)

    def apply(g):
        g = g.reshape(n, n)
        return (g + 2 * c * (B @ g @ B.T) / den).ravel()

    g, info = gmres(LinearOperator((n * n, n * n), dtype=float, matvec=apply), ((V.T @ source @ V) / den).ravel(),
                    rtol=1e-14, atol=0, restart=80, maxiter=20)
    if info:
        raise SystemExit('the linear solver did not converge')
    w = np.exp(1.5 * x)
    return h * h * (w @ (V @ g.reshape(n, n) @ V.T) @ w)


exact = correlation(-0.5, 0.2, 80, 6)
print(f'c = -1/2, step 0.20: {exact:.9f}   exact value -1/3')
coarse, fine = correlation(0.5, 0.25, 72, 6.5), correlation(0.5, 0.2, 80, 6)
print(f'c = +1/2, step 0.25: {coarse:.9f}')
print(f'c = +1/2, step 0.20: {fine:.9f}')
if abs(exact + 1 / 3) > 1e-10 or abs(coarse - fine) > 1e-10:
    raise SystemExit('the values disagree')
print('the grids agree to 1e-10 and the test case is exact to 1e-10')
