"""Longer runs: log E[Wbar_J^2] for tau_j = s/n_j, equal ratios, J = ceil(L^2), physical time s J (floating point, no error bounds).

Model C: circle with two nondegenerate zeros; the curvatures c in K ~ c x^2 are printed.
Model R: 2-torus, K = sin(x/2)^2 (1 + 0.8 cos y)/1.8, zero set the circle x = 0, curvature between 0.028 and 0.25.
Line: exact Gaussian recursion for K = c x^2 on the line, started at level 1.
Method for C and R: finite volumes with two-point fluxes on graded cells, reversible for the cell masses of mu_t, 8 (C) or 4 (R)
backward Euler steps per run.  The relative change of the mass in a step, 0 for exact arithmetic, is checked to stay below 1e-5.
Much smaller cells than the ones used here lose this property by round-off.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def graded(centres, m, smallest):
    """Cell edges on [-pi, pi), finest cells of width about `smallest` at each centre."""
    pts = {-np.pi}
    for c in centres:
        s = np.concatenate([[0.5 * smallest], np.geomspace(smallest, 1.5, m)])
        for d in np.concatenate([-s, s]):
            pts.add(((c + d + np.pi) % (2 * np.pi)) - np.pi)
    e = np.array(sorted(pts))
    keep = [e[0]]
    for a in e[1:]:                                   # drop slivers relative to the distance from the nearest centre
        dist = min(abs(((a - c + np.pi) % (2 * np.pi)) - np.pi) for c in centres)
        if a - keep[-1] > 0.3 * max(smallest, dist * (1.5 / smallest)**(1 / m) - dist): keep.append(a)
    e = np.array(keep)
    w = np.diff(np.append(e, np.pi)); x = e + w / 2
    return x, w


def laplace_edges(x, w):
    n = len(x); a = np.arange(n); b = (a + 1) % n
    d = np.abs(((x[b] - x[a] + np.pi) % (2 * np.pi)) - np.pi)
    return a, b, 1 / d                                # flux coefficient for density per length: sqrt(p_a p_b)/d


class Chain:
    def __init__(self, K, logvol, edges):
        self.K, self.lv, self.edges = K, logvol, edges

    def mu(self, t):
        l = self.lv - t * self.K; l = l - l.max(); p = np.exp(l); return p / p.sum()

    def run(self, t, tau, f, m):
        n = len(self.K); I, Jx, V = [], [], []
        for a, b, c, lpa in self.edges:                # c: geometric coefficient, lpa: log cell volume along the direction
            # rate a->b = c/w_a exp(-(t/2)(K_b-K_a)) ; reversible for vol*exp(-tK)
            d = 0.5 * t * (self.K[b] - self.K[a]) - 0.5 * (self.lr[b] - self.lr[a])
            # Scharfetter-Gummel weight, bounded and exact for linear potentials
            z = 2 * d; B = np.where(np.abs(z) < 1e-6, 1 - z / 2, z / np.expm1(np.clip(z, -600, 600)))
            r = c / np.exp(lpa[a]) * B; z2 = -z
            B2 = np.where(np.abs(z2) < 1e-6, 1 - z2 / 2, z2 / np.expm1(np.clip(z2, -600, 600)))
            q = c / np.exp(lpa[b]) * B2
            I += [a, a, b, b]; Jx += [b, a, a, b]; V += [r, -r, q, -q]
        G = sp.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(Jx))), shape=(n, n))
        lu = splu(sp.identity(n, format='csc') - (tau / m) * G)
        for _ in range(m): f = lu.solve(f)
        return f


def geometric(n):
    L = np.log(n); J = int(np.ceil(L * L)); return n**(np.arange(J + 1) / J)


X1 = 2.0
def build(cells, smallest):
    x, w = graded([0., X1], cells, smallest); a, b, c = laplace_edges(x, w)
    y = np.linspace(-np.pi, np.pi, 200001); F = lambda y: 4 * np.sin(y / 2)**2 * np.sin((y - X1) / 2)**2 * (1 + .95 * np.cos(y + 1.6))
    M = Chain(F(x) / F(y).max(), np.log(w), [(a, b, c, np.log(w))]); M.lr = 0 * x; return M
def torus(cells, ny):
    x, w = graded([0.], cells, 2e-5); nx = len(x); yv = -np.pi + 2 * np.pi * np.arange(ny) / ny; hy = 2 * np.pi / ny
    a, b, c = laplace_edges(x, w); I, J = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij'); id_ = lambda i, j: (i * ny + j).ravel()
    W = np.repeat(w[:, None], ny, 1); K = (np.sin(x / 2)[:, None]**2 * (1 + .8 * np.cos(yv)) / 1.8).ravel()
    M = Chain(K, np.log(W).ravel(), [(id_(I, J), id_(b[I], J), np.repeat(c, ny), np.log(W).ravel()),
        (id_(I, J), id_(I, (J + 1) % ny), np.full(nx * ny, 1 / hy), np.full(nx * ny, np.log(hy)))]); M.lr = 0 * K; return M
def moments(M, t, tau, m):
    a = M.mu(t[0]); z = np.ones(len(a)); defect = 0.
    for j in range(len(t) - 1):
        b = M.mu(t[j + 1]); g = np.where(a > 1e-290, b / np.where(a > 1e-290, a, 1), 0.)
        F = g * z; z = M.run(t[j + 1], tau[j + 1], F, m); defect = max(defect, abs((b * z).sum() / (b * F).sum() - 1)); a = b
    return np.log((a * z).sum()), defect
def line(c, s, n):
    t = geometric(n); lA, B = .5 * np.log(t[0] * c / np.pi), t[0] * c
    for j in range(len(t) - 1):
        d = t[j + 1] - t[j]; B += 2 * d * c; lA += np.log(t[j + 1] / t[j]); q = np.exp(-2 * c * s); v = (1 - q * q) / (2 * c * t[j + 1])
        nv = q * q / (2 * B) + v; mass = lA + .5 * np.log(np.pi / B); B = 1 / (2 * nv); lA = mass - .5 * np.log(np.pi / B)
    return lA + .5 * np.log(np.pi / B)
def row(M, ns, s, m):
    out = [moments(M, geometric(n), s / geometric(n), m) for n in ns]; assert max(d for _, d in out) < 1e-5
    return ' '.join(f'{v:6.3f}' for v, _ in out)


if __name__ == '__main__':
    F = lambda y: 4 * np.sin(y / 2)**2 * np.sin((y - X1) / 2)**2 * (1 + .95 * np.cos(y + 1.6)); top = F(np.linspace(-np.pi, np.pi, 200001)).max()
    print('C: curvatures at the two zeros:', ' '.join(f'{(F(z + 1e-3) + F(z - 1e-3)) / 2e-6 / top:.3f}' for z in (0., X1)))
    M = build(110, 1e-7)
    print('C: log EW2 at n = 1e2, 1e4, 1e6, 1e8, 1e10, 1e12')
    for s in (1., 10., 100.): print(f'  s = {s:3g}: {row(M, [10.**e for e in (2, 4, 6, 8, 10, 12)], s, 8)}')
    for size in ((28, 24), (45, 36)):
        M = torus(*size); print(f'R: log EW2 at n = 1e2, 1e4, 1e6, grid parameters {size}')
        for s in (1., 10., 30.): print(f'  s = {s:3g}: {row(M, [1e2, 1e4, 1e6], s, 4)}')
    print('Line, s = 1: log EW2 at n = 1e4, 1e8, 1e20, 1e60, 1e200')
    for c in (1., .25, .0278): print(f'  c = {c:6g}: ' + ' '.join(f'{line(c, 1., 10.**e):6.3f}' for e in (4, 8, 20, 60, 200)))
