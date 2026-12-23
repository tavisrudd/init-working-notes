"""Second moments of annealing weights, one unweighted run, and pilots that fail silently.

Models on the circle (all even in x, so half the circle with reflecting ends is used), with n_0 = 1:
  A      K = sin(x)^2, density 1. Two equal wells.
  B(eta) K = N sin(x/2)^8 cos(x/2)^2 exp(3 cos x) with max K = 1, density exp(-eta cos x).
         T is the well of order 8 at x = 0 (learning coefficient 1/8), the other well is quadratic (1/2).
Finite-volume chain on graded cells, reversible for the cell masses of mu_t. The transition operator for time tau
is replaced by four backward Euler steps, (1 - (tau/4) L_t)^(-4). Exponents tK are cut off at 200.
Part 1 has no random numbers. EW2 is E[Wbar_J^2] from the recursion zeta <- P(g zeta), p_T is the probability that an
unweighted run ends in T, share_T = mu_n(T), and the lower bound is share_T^2 / p_T.
Part 2 simulates runs of the same chain with fixed seeds and splits them into pilots of 9 groups of N0 runs. A pilot fails
if at one of the recorded levels (every 12th and the last) the median of the group means of Wbar leaves [1/2, 3/2].
Floating point, no error bounds.
"""
import numpy as np
from scipy.linalg import solve_banded


def nodes(m, eps):
    s = np.linspace(-1, 1, m + 1); a = np.arcsinh(1 / eps)
    return np.pi * np.where(s < 0, eps * np.sinh(a * (1 + s)) / 2, 1 - eps * np.sinh(a * (1 - s)) / 2)


def logmean(a, b):
    d = b - a; same = np.abs(d) < 1e-8
    return np.where(same, np.exp((a + b) / 2), (np.exp(b) - np.exp(a)) / np.where(same, 1, d))


class Model:
    def __init__(self, eta=None, m=600):
        e = nodes(m, 1e-5); x = (e[1:] + e[:-1]) / 2
        if eta is None:
            self.K = np.sin(x)**2; lr = 0 * x
        else:
            f = lambda y: np.sin(y / 2)**8 * np.cos(y / 2)**2 * np.exp(3 * np.cos(y))
            self.K = f(x) / f(np.linspace(0, np.pi, 1 << 18)).max(); lr = -eta * np.cos(x)
        self.vol, self.dx, self.lr = np.diff(e), np.diff(x), lr
        self.T = np.arange(m) < np.argmax(self.K)

    def mu(self, t):
        w = self.vol * np.exp(self.lr - np.minimum(t * self.K, 200)); return w / w.sum()

    def P(self, t, tau, f):
        """Columns of f are functions; returns the transition operator at level t applied to them."""
        lw = self.lr - np.minimum(t * self.K, 200); w = self.vol * np.exp(lw)
        c = tau / 4 * logmean(lw[1:], lw[:-1]) / self.dx
        A = np.zeros((3, len(w))); A[1] = w; A[1, :-1] += c; A[1, 1:] += c; A[0, 1:] = -c; A[2, :-1] = -c
        for _ in range(4):
            f = solve_banded((1, 1), A, (w * f.T).T, check_finite=False)
        return np.maximum(f, 0)


def moments(M, n, J, tau):
    t = n**(np.arange(J + 1) / J); a = M.mu(t[0]); zeta = np.ones(len(a)); rho = np.ones(len(a))
    for j in range(J):
        b = M.mu(t[j + 1]); f = M.P(t[j + 1], tau, np.stack([b / a * zeta, a / b * rho], 1))
        zeta, rho, a = f[:, 0], f[:, 1], b
    p, s = (a * rho)[M.T].sum(), a[M.T].sum()
    return (a * zeta).sum(), p, s


def pilots(M, n, J, tau, N0, number, seed, q=9, every=12):
    r = np.random.default_rng(seed); t = n**(np.arange(J + 1) / J); a = M.mu(t[0]); m = len(a); eye = np.eye(m)
    N = N0 * q * number; x = r.choice(m, N, p=a); W = np.ones(N); med = []
    for j in range(J):
        b = M.mu(t[j + 1]); W *= (b / a)[x]; a = b
        C = np.cumsum(M.P(t[j + 1], tau, eye), 1); C /= C[:, -1:]
        x = np.minimum(np.searchsorted((C + np.arange(m)[:, None]).ravel(), x + r.random(N)) - m * x, m - 1)
        if (j + 1) % every == 0 or j + 1 == J: med.append(np.median(W.reshape(number, q, N0).mean(2), 1))
    med = np.array(med); bad = ((med < .5) | (med > 1.5)).any(0)
    return bad.sum(), np.median(med[-1]), M.T[x].mean(), W.mean(), (W * M.T[x]).sum() / W.sum()


if __name__ == '__main__':
    A, B2, B35 = Model(), Model(2.), Model(3.5)
    print('1. Second moment E[Wbar_J^2], n_0 = 1, tau = 1, J = ceil(log(n)^2)')
    print('model   log10 n    J      EW2      p_T   share_T  lower bound')
    for name, M in (('A', A), ('B(2)', B2), ('B(3.5)', B35)):
        for k in (2, 4, 6, 8, 10):
            J = int(np.ceil((k * np.log(10))**2)); e, p, s = moments(M, 10.**k, J, 1.)
            print(f'{name:7s} {k:6d} {J:6d} {e:8.3f} {p:8.4f} {s:8.4f} {s * s / p:8.3f}')
    print('Fixed ratio 2, model A, tau = 1: J, EW2, growth per level over the last four levels')
    old = None
    for J in (6, 10, 14, 18, 22):
        e = moments(A, 2.**J, J, 1.)[0]; print(f'{J:4d} {e:8.3f}' + (f' {(e / old)**.25:8.4f}' if old else '')); old = e
    print(f'perfect mixing, limit (4/3)^(1/2) = {(4 / 3)**.5:.4f}')
    print('2. Pilots of 9 groups of N0 runs, tau = 1, J = ceil(log(n)^2)')
    for name, M, k, N0, number, seed in (('A', A, 6, 32, 50, 1), ('B(2)', B2, 8, 32, 50, 2), ('B(3.5)', B35, 10, 32, 50, 3)):
        J = int(np.ceil((k * np.log(10))**2)); f, md, pT, mean, sh = pilots(M, 10.**k, J, 1., N0, number, seed)
        print(f'{name:7s} n = 1e{k:<3d} N0 = {N0} seed {seed}: {f} of {number} pilots fail; median over pilots of the estimate of Z at n, over its true value: {md:.3f};'
              f' runs ending in T: {pT:.4f}; mean weight of all runs: {mean:.3f}; their weighted share of T: {sh:.3f}')
