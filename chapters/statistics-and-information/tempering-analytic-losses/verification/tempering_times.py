"""Relaxation times of simulated tempering, floating-point arithmetic, no error bounds. No proof uses them.

Ladder n_i = 2^i, i = 0..J, swap rate 1, stationary probability of level i proportional to 2^(i*delta); delta = 0 is the
hypothesis of the theorem, and delta is the error made in the learning coefficient when the level constants are set.
Finite volumes: the conductance between neighbouring cells is the geometric mean of their densities over their distance.
A time is the largest eigenvalue of M^(1/2) L^+ M^(1/2), L the stiffness matrix and M the cell masses. It is computed in
each parity class, and the largest value is reported.

Model 1: K = sin(a)^6 sin(b)^2 on S^2 x S^2, functions of the polar angles a, b, half ranges [0, pi/2] with parities.
Model 2: K = sin(t)^2 on the circle (two wells), half range [0, pi/2] with parities at both ends.
Model 3: K = sin(t/2)^2 on the circle (one well), half range [0, pi], functions even or odd in t.
Model 4: six XY spins, 32 K = |S1+S2+S3+S4|^2 + |S1-S2+S5+S6|^2. Given S1, S2 the pairs (3,4) and (5,6) are independent, so
  the law of the angle phi between S1 and S2 has density h(2|cos(phi/2)|) h(2|sin(phi/2)|), h(r) the integral of
  exp(-n|r+e^(ix)+e^(iy)|^2/32) over x, y. The best Rayleigh quotient among functions of phi, |grad phi|^2 = 2, gives a lower
  bound for the relaxation time of the Langevin diffusion of the six spins. Also printed: its local exponent, the probability
  of |sin(phi)| > 1/2, and n times the mean of K, from Z(n) by a central difference in log n.
Asymptotic variance: V = 2 <h, L^(-1) h> for h = 1{i=J} g / w_J on model 2, for g the sign that separates the two wells and
  for g = K, both centred and normalised under the law at level n. Time averages of h over a long time S have variance V/S.
Grids are geometric towards the zero set. L is factorised after one node of largest mass is grounded."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.special import logsumexp, gammainc, gammaincc, i0e


def cells(lo, hi, N):
    f = np.concatenate([[0], np.geomspace(lo, hi, N)])
    return f, np.sqrt(np.maximum(f[:-1], lo / 4) * f[1:])


def time(edges, logm, kill=None):
    n, ex = len(logm), lambda y: np.exp(np.maximum(y, -600))
    I, J, V, d = [], [], [], np.zeros(n)
    for i, j, lg in edges:
        c = ex(lg); d += np.bincount(i, c, n) + np.bincount(j, c, n); I += [i, j]; J += [j, i]; V += [-c, -c]
    if kill: d += np.bincount(kill[0], ex(kill[1]), n)
    a = np.arange(n); L = sp.csc_matrix((np.concatenate(V + [d]), (np.concatenate(I + [a]), np.concatenate(J + [a]))), shape=(n, n))
    m = np.exp(logm); keep = a if kill else np.delete(a, int(np.argmax(m)))
    s, q = 1 / np.sqrt(d), np.sqrt(m); u = q / np.linalg.norm(q); S = sp.diags(s)
    lu = sla.splu((S @ L @ S).tocsc()[keep][:, keep].tocsc())
    def f(x):
        x = np.ravel(x); x = x if kill else x - u * (u @ x)
        y = np.zeros(n); y[keep] = lu.solve((s * q * x)[keep]); y = s * q * y
        return y if kill else y - u * (u @ y)
    v0 = np.random.default_rng(1).standard_normal(n)
    return sla.eigsh(sla.LinearOperator((n, n), matvec=f, dtype=float), k=1, which='LA', v0=v0, return_eigenvectors=False)[0]


class Model:
    """logv: log cell volumes; K; edges (i, j, g); sides: name -> (cells, conductance to the reflecting point)."""
    def __init__(s, v, K, edges, sides, tied=False): s.logv, s.K, s.edges, s.sides, s.tied = np.log(v), K, edges, sides, tied
    def classes(s):
        names = list(s.sides)
        if s.tied: return [[], names]
        return [[x for k, x in enumerate(names) if b >> k & 1] for b in range(2 ** len(names))]
    def levels(s, ns, delta=0.):
        w = delta * np.log(ns); w = w - logsumexp(w)
        return [-n * s.K - logsumexp(s.logv - n * s.K) + x for n, x in zip(ns, w)], np.exp(w)
    def tempering(s, ns, delta=0., kappa=1.):
        r, _ = s.levels(ns, delta); N, a, best = len(s.K), np.arange(len(s.K)), 0
        E = [(i + l * N, j + l * N, np.log(g) + (x[i] + x[j]) / 2) for l, x in enumerate(r) for i, j, g in s.edges]
        E += [(a + (l - 1) * N, a + l * N, np.log(kappa) + s.logv + np.minimum(r[l], r[l - 1])) for l in range(1, len(ns))]
        for c in s.classes():
            k = [(s.sides[x][0] + l * N, np.log(s.sides[x][1]) + y[s.sides[x][0]]) for x in c for l, y in enumerate(r)]
            k = (np.concatenate([x for x, _ in k]), np.concatenate([y for _, y in k])) if k else None
            best = max(best, time(E, np.concatenate([s.logv + x for x in r]), k))
        return best
    def average(s, ns, target=False):
        """energy of the average law of the ladder; mass of the average law, or of the law at the last level"""
        r, _ = s.levels(ns); m = logsumexp(np.array(r), axis=0); best = 0
        mass = s.levels(ns[-1:])[0][0] if target else m
        for c in s.classes():
            k = [(s.sides[x][0], np.log(s.sides[x][1]) + m[s.sides[x][0]]) for x in c]
            k = (np.concatenate([x for x, _ in k]), np.concatenate([y for _, y in k])) if k else None
            best = max(best, time([(i, j, np.log(g) + (m[i] + m[j]) / 2) for i, j, g in s.edges], s.logv + mass, k))
        return best


def spheres(A, B):
    fa, ca = cells(.03, np.pi / 2, A); fb, cb = cells(2e-4, np.pi / 2, B); A, B = len(ca), len(cb)
    id = np.arange(A * B).reshape(A, B); va, vb = -np.diff(np.cos(fa)), -np.diff(np.cos(fb))
    ga, gb = np.sin(fa[1:-1]) / np.diff(ca), np.sin(fb[1:-1]) / np.diff(cb)
    return Model(np.outer(va, vb).ravel(), (np.sin(ca)[:, None] ** 6 * np.sin(cb)[None, :] ** 2).ravel(),
                 [(id[:-1].ravel(), id[1:].ravel(), np.outer(ga, vb).ravel()), (id[:, :-1].ravel(), id[:, 1:].ravel(), np.outer(va, gb).ravel())],
                 {'a': (id[-1], vb / (np.pi / 2 - ca[-1])), 'b': (id[:, -1], va / (np.pi / 2 - cb[-1]))})


def circle(wells, N=220):
    hi = np.pi / wells; f, c = cells(1e-4, hi, N); i = np.arange(len(c) - 1)
    return Model(np.diff(f), np.sin(c * wells / 2) ** 2, [(i, i + 1, 1 / np.diff(c))],
                 {'0': (np.array([0]), np.array([1 / c[0]])), '1': (np.array([len(c) - 1]), np.array([1 / (hi - c[-1])]))}, tied=wells == 1)


def asymptotic_variance(S, ns, g, kill):        # L f = M h, V = 2 h' M f; kill: names of sides with odd parity
    r, _ = S.levels(ns); N, J = len(S.K), len(ns) - 1; a, n = np.arange(N), len(S.K) * len(ns); I, H, C = [], [], []
    for l, x in enumerate(r):
        for i, j, c in S.edges: I.append(i + l * N); H.append(j + l * N); C.append(c * np.exp((x[i] + x[j]) / 2))
        if l: I.append(a + (l - 1) * N); H.append(a + l * N); C.append(np.exp(S.logv + np.minimum(x, r[l - 1])))
    I, H, C = map(np.concatenate, (I, H, C)); d = np.bincount(I, C, n) + np.bincount(H, C, n)
    for x in kill:
        for l, y in enumerate(r): np.add.at(d, S.sides[x][0] + l * N, S.sides[x][1] * np.exp(y[S.sides[x][0]]))
    d = np.maximum(d, 1e-280); D = sp.diags(1 / np.sqrt(d)); L = sp.diags(d) - sp.csr_matrix((C, (I, H)), (n, n)) - sp.csr_matrix((C, (H, I)), (n, n))
    p = np.exp(S.logv + r[-1]); p /= p.sum(); g = g if kill else g - p @ g; g = g / np.sqrt(p @ g ** 2)
    b = np.zeros(n); b[J * N:] = p * g             # M h: the mass at level J is w_J p
    keep = np.arange(n) if kill else np.delete(np.arange(n), int(np.argmax(d)))
    A = (D @ L @ D).tocsc()[keep][:, keep].tocsc(); z = np.zeros(n); q = 1 / np.sqrt(d)
    z[keep] = q[keep] * sla.splu(A).solve(q[keep] * b[keep]); return 2 * b @ z


def pair_weight(r, n, N=6000):                  # log h(r), with e^(ix)+e^(iy) = 2 cos(y) e^(ix) in new angles
    y = (np.arange(N) + .5) * np.pi / 2 / N; out = []
    for part in np.array_split(r, max(1, len(r) // 50)):
        c = np.cos(y)[None, :]; x = part[:, None]
        out.append(logsumexp(-n / 32 * (x - 2 * c) ** 2 + np.log(i0e(n * x * c / 8)), axis=1))
    return np.concatenate(out) - np.log(N)


def six_spins(n, N=500):                        # functions odd under S2 -> -S2, phi in [0, pi/2]; weight even about pi/2
    f, c = cells(1e-4, np.pi / 2, N); lw = pair_weight(2 * np.cos(c / 2), n) + pair_weight(2 * np.sin(c / 2), n)
    lv = np.log(np.diff(f)) + lw; i = np.arange(len(c) - 1)
    T = time([(i, i + 1, np.log(2 / np.diff(c)) + (lw[1:] + lw[:-1]) / 2)], lv, (np.array([len(c) - 1]), np.array([np.log(2 / (np.pi / 2 - c[-1])) + lw[-1]])))
    return T, np.exp(logsumexp(lv[c > np.pi / 6]) - logsumexp(lv)), logsumexp(lv)


def theta(lam, R):
    t = lam * np.log(R) / (R - 1); return gammainc(lam, t) + gammaincc(lam, R * t)


if __name__ == '__main__':
    ladder = lambda J, first=0: 2. ** np.arange(first, J + 1)
    S = spheres(36, 48); print(f'two spheres, grid 36 x 48, proved lower limit of T/J^2: {4/np.pi**2/theta(1/3,2):.3f}')
    print('  J  Langevin  tempering   T/J^2  average  mobility  ladder from 2^(J/2)')
    for J in (8, 12, 16, 20):
        T = S.tempering(ladder(J)); print(f'{J:3d} {S.tempering(ladder(J)[-1:]):9.3g} {T:10.3g} {T/J**2:7.3f} {S.average(ladder(J)):8.3g} '
                                          f'{S.average(ladder(J), True):9.3g} {S.tempering(ladder(J, J // 2)):9.3g}')
    S = spheres(26, 34); print(f'  grid 26 x 34, J = 20: Langevin {S.tempering(ladder(20)[-1:]):.3g}, tempering {S.tempering(ladder(20)):.3g}')
    for wells in (1, 2):
        C = circle(wells); print(f'circle, {wells} well(s), proved lower limit of T/J^2: {wells**2/np.pi**2/theta(.5,2):.3f}')
        print('  J ', ' '.join(f'{J:7d}' for J in (4, 8, 12, 16, 24)))
        print('  T/J^2', ' '.join(f'{C.tempering(ladder(J)) / J**2:7.3f}' for J in (4, 8, 12, 16, 24)))
    print('circle, 2 wells, error delta in the learning coefficient: T/J^2 and stationary probability of the target level')
    for d in (0., .25, -.25, -.5):
        print(f'  {d:5.2f} ', ' '.join(f'{C.tempering(ladder(J), d) / J**2:7.3f} {C.levels(ladder(J), d)[1][-1]:8.1e}' for J in (4, 8, 12, 16)))
    print(f'circle, 2 wells, asymptotic variance V at level n: V/J^2 for the sign of the well (proved lower limit {2/theta(.5,2):.3f}), V for K')
    for J in (4, 8, 12, 16, 24):
        print(f'  {J:3d} {asymptotic_variance(C, ladder(J), np.ones(len(C.K)), ["1"]) / J**2:7.3f} {asymptotic_variance(C, ladder(J), C.K, []):9.1e}')
    print('six XY spins: lower bound for the Langevin time, local exponent (compare 1/4), P(|sin phi| > 1/2), n E[K] (limit 7/4)')
    old = None
    for e in range(2, 8):
        n = 10. ** e; T, P, _ = six_spins(n); u = -(six_spins(n * 1.1)[2] - six_spins(n / 1.1)[2]) / (2 * np.log(1.1))
        print(f'  1e{e} {T:9.3f} {np.log10(T / old) if old else float("nan"):7.3f} {P:9.4f} {u:7.3f}'); old = T
