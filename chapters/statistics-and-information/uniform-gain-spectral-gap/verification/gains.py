"""Gains of six estimators of a precision matrix, by simulation and by the formulas of the chapter.

Data: S = Z Z*, where the 5 columns of Z are independent centred Gaussian vectors in dimension 3, real or complex,
with covariance Sigma. Loss: tr((Omega_hat S - Omega S)^2). Gain: loss of 5 S^{-1} minus loss of the rule.
For each rule the program prints two sample means over the same 400000 draws, with standard errors: the difference of
the losses, and the quantity whose expectation is the gain according to the chapter. Floating point, fixed seed.
The proofs do not use these numbers.

Run: uv run --no-project --python 3.14 --with numpy==2.5.5 python gains.py
Expected output: gains.txt
"""
import numpy as np

P, NU, DRAWS, BATCH = 3, 5, 400000, 50000
KAPPA = P + 1 - 2 * np.arange(1, P + 1.0)
GAP = (KAPPA ** 2).sum()
SURPLUS = (P - 1) * (P + 2) / 2 - 2
OFF = 1 - np.eye(P)


def star(a):
    return np.conj(np.swapaxes(a, -1, -2))


def batch(rng, beta, half):
    omega = np.linalg.inv(half @ half.T)
    z = rng.standard_normal((BATCH, P, NU))
    if beta == 2:
        z = (z + 1j * rng.standard_normal((BATCH, P, NU))) / np.sqrt(2)
    z = half @ z
    s = z @ star(z)
    low = np.linalg.cholesky(s)
    pivot = star(low) @ omega @ low                 # the loss of a rule is |L* Omega_hat L - pivot|^2
    values, u = np.linalg.eigh(s)
    values, u = values[:, ::-1], u[:, :, ::-1]
    x = np.log(values) / 2
    d = x[:, :, None] - x[:, None, :] + np.eye(P)
    hyper, flat = (OFF / np.tanh(d)).sum(2), (OFF / d).sum(2)
    q, p = (OFF / np.sinh(d) ** 2).sum((1, 2)), (OFF / d ** 2).sum((1, 2))
    y = x - x.mean(1, keepdims=True)
    y2 = (y ** 2).sum(1)

    def moved(g):                                   # L* Omega_hat L for Omega_hat = u diag(g / values) u*
        return star(low) @ ((u * (g / values)[:, None, :]) @ star(u)) @ low

    def loss(a):
        return (np.abs(a - pivot) ** 2).sum((1, 2))

    base, one = loss(NU * np.eye(P)), np.ones(BATCH)
    triangular = np.diag(NU + KAPPA)
    smooth = NU + hyper - flat / beta
    wall = (1 - 2 / beta) * q + p / beta ** 2
    out = {'triangular': (triangular, GAP * one),
           'C - F/beta': (moved(smooth), GAP + wall),
           'C - F/beta + radial': (moved(smooth + SURPLUS / beta * y / y2[:, None]),
                                   GAP + wall + (SURPLUS / beta) ** 2 / y2),
           'ordered constants': (moved(NU + KAPPA + 0 * x), 2 * (hyper * KAPPA).sum(1) - GAP)}
    if beta == 2:
        stein = moved(NU + hyper)
        out['Stein 1975'] = (stein, GAP * one)
        out['average'] = ((triangular + stein) / 2, GAP + (np.abs(triangular - stein) ** 2).sum((1, 2)) / 4)
    return {name: (base - loss(a), formula) for name, (a, formula) in out.items()}


def main():
    slanted = np.array([[3.0, 0, 0], [0.9, 1.5, 0], [0.9, 0.45, 1.0]])
    rng = np.random.default_rng(20261223)
    for beta, field in ((1, 'real'), (2, 'complex')):
        for name, half in (('Sigma = I', np.eye(P)), ('Sigma = A A^T, A = [3,0,0; .9,1.5,0; .9,.45,1]', slanted)):
            print(f'{field} data, p = {P}, nu = {NU}, {name}; risk of nu S^-1 = {NU * P * (P - 1 + 2 / beta):.0f}')
            parts = [batch(rng, beta, half) for _ in range(DRAWS // BATCH)]
            for rule in parts[0]:
                cells = []
                for k in (0, 1):
                    v = np.concatenate([part[rule][k] for part in parts])
                    cells.append(f'{v.mean():7.2f} ({v.std() / np.sqrt(v.size):.2f})')
                print(f'   {rule:20s} simulated {cells[0]}   formula {cells[1]}')


main()
