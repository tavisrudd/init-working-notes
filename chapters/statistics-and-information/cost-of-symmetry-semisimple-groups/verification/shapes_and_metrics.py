"""Prices for Gaussian shapes on SL_3(R), and the spectral bound for left-invariant metrics on SL_2(R).

Part 1. The noise is Y = Z / det(Z)^(1/3), where the rows of the 3 x 3 matrix Z are independent normal vectors with
covariance M, given det Z > 0. The observation is X = gY. For three shapes M with the loss given by tr(A A^T), and
for one shape with a skewed loss, the program prints the exact risk of the zero rule and the exact price, the sample
means of |W|^2 and, at two positions g, of 2<V, W> - |V|^2, with standard errors, and the exact share 44/135. V is
the rule of the chapter, minus the gradient of the sum of the logarithms of the lower right minors of X M^-1 X^T. The
score W is computed from the density of Y, so nothing in it uses the boundary law.

Part 2. The loss makes a1 X1, a2 X2, a3 U orthonormal on SL_2(R). The program prints four times the lowest eigenvalue
of the operator on the circle, from its matrix in the Fourier modes exp(2 i m t) with |m| <= 40, and the price for
noise that is invariant under rotations on the right, (a1^2 + a2^2)/2.

Floating point, fixed seed. No proof uses these numbers.
Run: uv run --no-project --python 3.14 --with numpy==2.5.5 python shapes_and_metrics.py
Expected output: shapes_and_metrics.txt
"""
import numpy as np

DRAWS, BATCH = 1000000, 50000
POSITIONS = [np.eye(3), np.array([[1.0, 0.0, 0.0], [2.0, 1.0, 0.0], [-1.0, 3.0, 1.0]])]


def frame():
    """An orthonormal basis of the trace zero matrices for tr(A B^T)."""
    out = [np.diag([1.0, -1.0, 0.0]) / 2 ** 0.5, np.diag([1.0, 1.0, -2.0]) / 6 ** 0.5]
    for i in range(3):
        for j in range(3):
            if i != j:
                e = np.zeros((3, 3))
                e[i, j] = 1
                out.append(e)
    return np.array(out)


def exact(basis, m):
    """Price and risk of the zero rule from the formula with the parts of h A h^-1 in the symmetric matrices."""
    h = np.diag(np.sqrt(np.diag(m)))
    moved = h @ basis @ np.linalg.inv(h)
    size = (((moved + np.swapaxes(moved, 1, 2)) / 2) ** 2).sum()
    return 8 / 5 * size, 8 / 5 * size * 135 / 44


def simulate(rng, basis, m):
    root, inverse = np.sqrt(np.diag(m)), np.diag(1 / np.diag(m))
    risk, gains = [], [[] for _ in POSITIONS]
    for _ in range(DRAWS // BATCH):
        y = rng.standard_normal((BATCH, 3, 3)) * root
        y[np.linalg.det(y) < 0, 0] *= -1
        y /= np.linalg.det(y)[:, None, None] ** (1 / 3)
        gram = inverse @ np.swapaxes(y, 1, 2) @ y
        w = -9 * np.einsum('nij,zji->nz', gram, basis) / np.trace(gram, axis1=1, axis2=2)[:, None]
        risk.append((w * w).sum(1))
        for values, g in zip(gains, POSITIONS):
            x = g @ y
            s = x @ inverse @ np.swapaxes(x, 1, 2)
            v = np.zeros_like(w)
            for size in (1, 2):
                low = x[:, 3 - size:]
                # Half the derivative of log det of the minor along A is tr(minor^-1 low A M^-1 low^T).
                middle = inverse @ np.swapaxes(low, 1, 2) @ np.linalg.inv(s[:, 3 - size:, 3 - size:]) @ low
                v -= 2 * np.einsum('nij,zji->nz', middle, basis)
            values.append((2 * v * w - v * v).sum(1))
    return [np.concatenate(values) for values in [risk] + gains]


def cell(values):
    return f'{values.mean():7.2f} ({values.std() / len(values) ** 0.5:.2f})'


def main():
    rng = np.random.default_rng(20261223)
    basis = frame()
    # The skewed loss has the frame T(A), for a fixed invertible linear map T of the trace zero matrices.
    skew = np.eye(8) + 0.5 * np.diag(np.ones(7), 1) - 0.3 * np.diag(np.ones(5), -3)
    skewed = np.einsum('ab,bij->aij', skew, basis)
    print(f'Part 1: {DRAWS} draws; mean (standard error); share of the risk 44/135 = {44 / 135:.4f}')
    print('shape M           loss    risk exact  simulated       price exact  gain at g1      gain at g2')
    for name, m, b in (('1, 1, 1', (1, 1, 1), basis), ('4, 1, 1/4', (4, 1, 1 / 4), basis),
                       ('9, 1, 1/9', (9, 1, 1 / 9), basis), ('4, 1, 1/4', (4, 1, 1 / 4), skewed)):
        m = np.diag(np.array(m, float))
        price, risk = exact(b, m)
        cells = [cell(values) for values in simulate(rng, b, m)]
        print(f'{name:16}  {"trace" if b is basis else "skewed"}  {risk:9.2f}  {cells[0]}  {price:9.2f}  {cells[1]}  {cells[2]}')
    print('Part 2: a1 a2 a3, four times the lowest eigenvalue, price for noise invariant on the right')
    for a1, a2, a3 in ((1, 1, 1), (1, 1, 3), (2, 1, 1), (2, 1, 20), (3, 1, 0.3)):
        modes = np.arange(-40, 41)
        one, cos = np.eye(81), (np.eye(81, k=1) + np.eye(81, k=-1)) / 2
        slope, half = np.diag(2.0 * modes), (a1 ** 2 + a2 ** 2) / 2
        leading = (half + a3 ** 2) * one - (a1 ** 2 - a2 ** 2) / 2 * cos
        operator = slope @ leading @ slope + half / 4 * one - 3 / 8 * (a1 ** 2 - a2 ** 2) * cos
        print(f'{a1:3} {a2:3} {a3:4}  {4 * np.linalg.eigvalsh(operator)[0]:9.5f}  {half:9.5f}')


if __name__ == '__main__':
    main()
