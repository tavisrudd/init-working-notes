"""Spectral gaps for two losses on the unit sphere S^2, by finite volumes.

Illustration for the theorem on surfaces. Floating-point arithmetic, no error bounds; no proof uses it.

Both losses have the form K = r^6 H(theta)^2 in polar coordinates about the axis e_2:
    x_1 = r cos(theta), x_3 = r sin(theta), x_2 = cos(phi), r = sin(phi).

  circles   K = (x_1 x_3 (x_1 - x_3))^2. Three great circles through +-e_2. The learning coefficient is 1/3
            at the two points +-e_2 and 1/2 on the rest of the circles: one bar, of length 1/6.
  equator   K = x_3^4 (x_1^2 + x_3^2). The zero set is the circle x_3 = 0 and the learning coefficient is 1/4 on
            all of it: no bar. The resolution by blowing up +-e_2 is not connected over these points.

The generator is reduced to the half sphere x_2 >= 0. Eigenfunctions are odd or even in x_2: Dirichlet or Neumann
condition on x_2 = 0. The grid is a product: geometric in tan(phi/2) with a ring of cells at the pole, and in theta refined near the
zeros of H. Weights are taken at cell centres and at the middle of cell faces. The matrix problem is solved by inverse iteration
with a sparse direct solver.

Run: python surface_gaps.py. Two grids are used for each n, and the second has 1.4 times as many cells in each direction.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def angles(zeros, width, cells):
    """Cell edges on the circle, graded towards each zero of H down to the given width."""
    edges = []
    for a, b in zip(zeros, zeros[1:] + [zeros[0] + 2 * np.pi]):
        half = (b - a) / 2
        t = width * np.sinh(np.linspace(0, np.arcsinh(half / width), cells + 1))
        edges += [a + t[:-1], b - t[:0:-1]]
    return np.concatenate(edges + [[zeros[0] + 2 * np.pi]])


def gap(n, H, zeros, order, odd, scale):
    """Least nonzero eigenvalue on functions that are odd (or even) in x_2."""
    # |H| ~ |theta - zero|^order, so the strip at r = 1 has width n^(-1/(2 order))
    theta = angles(zeros, 0.3 * n ** (-0.5 / order), int(26 * scale))
    r0 = 0.05 * n ** (-1 / 6)
    phi = np.concatenate([[0], 2 * np.arctan(np.geomspace(r0 / 2, 1, int(90 * scale)))])
    phi[-1] = np.pi / 2
    tc, dt = (theta[1:] + theta[:-1]) / 2, np.diff(theta)
    pc, dp = (phi[1:] + phi[:-1]) / 2, np.diff(phi)
    P, T = len(pc), len(tc)

    def weight(p, t):
        return np.exp(-np.minimum(n * np.sin(p) ** 6 * H(t) ** 2, 600.0))

    mass = weight(pc[:, None], tc[None, :]) * np.outer(np.cos(phi[:-1]) - np.cos(phi[1:]), dt)
    # conductances across faces phi = const and theta = const
    up = weight(phi[1:-1, None], tc[None, :]) * np.outer(np.sin(phi[1:-1]) / np.diff(pc), dt)
    side = weight(pc[:, None], theta[None, :-1]) * np.outer(dp / np.sin(pc), 1 / (np.roll(dt, 1) / 2 + dt / 2))
    ids = np.arange(P * T).reshape(P, T)
    i = np.concatenate([ids[:-1].ravel(), np.roll(ids, 1, axis=1).ravel()])
    j = np.concatenate([ids[1:].ravel(), ids.ravel()])
    c = np.concatenate([up.ravel(), side.ravel()])
    diagonal = np.bincount(i, c, P * T) + np.bincount(j, c, P * T)
    if odd:
        diagonal[ids[-1]] += weight(np.pi / 2, tc) * dt / (np.pi / 2 - pc[-1])
    m = mass.ravel()
    keep = m > 1e-40
    A = sp.csr_matrix((np.concatenate([-c, -c]), (np.concatenate([i, j]), np.concatenate([j, i]))), (P * T, P * T))
    A = (A + sp.diags(diagonal)).tocsr()[keep][:, keep]
    m = m[keep]
    d = 1 / np.sqrt(A.diagonal())
    A, b = sp.diags(d) @ A @ sp.diags(d), m * d * d
    shift = 0.0 if odd else 1e-3 * b
    lu = sla.splu((A + sp.diags(shift * np.ones(len(b)))).tocsc())
    one = 1 / d
    v = np.random.default_rng(1).standard_normal(len(b))
    value = 0.0
    for _ in range(400):
        if not odd:
            v -= one * (one @ (b * v)) / (one @ (b * one))
        v /= np.sqrt(v @ (b * v))
        old, value = value, v @ (A @ v)
        if abs(value - old) < 1e-9 * value:
            break
        v = lu.solve(b * v)
    return value


PROBLEMS = {
    'circles': (lambda t: np.cos(t) * np.sin(t) * (np.cos(t) - np.sin(t)),
                [k * np.pi + a for k in (0, 1) for a in (0, np.pi / 4, np.pi / 2)], 1),
    'equator': (lambda t: np.sin(t) ** 2, [0.0, np.pi], 2),
}

for name, (H, zeros, order) in PROBLEMS.items():
    print(name)
    print('  n      odd: two grids       slope   even: two grids')
    last = None
    for e in (2, 3, 4, 5, 6, 7):
        n = 10.0 ** e
        o = [gap(n, H, zeros, order, True, s) for s in (1, 1.4)]
        v = [gap(n, H, zeros, order, False, s) for s in (1, 1.4)]
        slope = '     ' if last is None else f'{np.log10(last / o[1]):.3f}'
        last = o[1]
        print(f'  1e{e}  {o[0]:8.4f} {o[1]:8.4f}   {slope}   {v[0]:8.4f} {v[1]:8.4f}', flush=True)
