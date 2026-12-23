"""Four numerical illustrations for the chapter, in floating-point arithmetic, without error bounds.
No proof uses them.  Trilinear finite elements on graded tensor grids and inverse iteration; each problem has an
exact symmetry, and the lowest odd eigenvalue is found on half of the domain.

Usage:  python relaxation_times.py constants | conics | trap | mixture

 constants  the constants I, m and 4 pi^2/(I m) in the example of two tangent conics, by quadrature and in closed form.
 conics     K = |y^4 - x^2 z^2|^2/|Z|^8 on P^2 with the Fubini-Study metric.  K, the metric and the odd eigenfunction are
            invariant under [x : e^{it} y : e^{2it} z], so three variables are left: p = log(a/c)/2, q = log(b/sqrt(ac)),
            psi = arg(xz/y^2), with a,b,c = |x|^2,|y|^2,|z|^2 over |Z|^2.  Limit of n^(1/4) sigma_1: 6.3095.
 trap       local model K = (|x|^2 - z^4)^2, x in R^3, |z| <= 1, odd in z, in the variables z, |x|.  Exponent 1/8.
 mixture    posterior of cos^2(t) N(b1,1) + sin^2(t) N(b2,1), Dirichlet(alpha,alpha) weights, from n points drawn from
            N(0,1) on a lattice of step 0.05 (pseudorandom, fixed seeds).  Prior uniform, |b2-b1| <= 2, posterior mean
            coordinate cut at 7/sqrt(n).  Median over 21 data sets.  Exponent max(0, (1/2 - alpha)/2).
The printed slope is -log(sigma/sigma')/log(n/n') between consecutive n.
"""
import sys
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.integrate import quad
from scipy.special import gamma


def fem(axes, coef):
    """coef(points, cell index arrays) -> log-free weight w, tensor G; returns stiffness and mass."""
    d = len(axes)
    shape = [len(a) for a in axes]
    ids = np.arange(np.prod(shape)).reshape(shape)
    cells = np.meshgrid(*[np.arange(s - 1) for s in shape], indexing="ij")
    cells = [c.ravel() for c in cells]
    lo = [a[c] for a, c in zip(axes, cells)]
    h = [np.diff(a)[c] for a, c in zip(axes, cells)]
    cor = list(itertools.product((0, 1), repeat=d))
    dof = [ids[tuple(c + e for c, e in zip(cells, k))] for k in cor]
    m = len(cor)
    A = np.zeros((m, m, len(lo[0])))
    B = np.zeros_like(A)
    x1 = (1 - 1 / np.sqrt(3)) / 2
    vol = np.prod(h, axis=0) / 2 ** d
    for gp in itertools.product((x1, 1 - x1), repeat=d):
        w, G = coef([l + t * s for l, t, s in zip(lo, gp, h)], cells)
        w = w * vol
        one = [[1 - t, t] for t in gp]
        val = [np.prod([one[k][c[k]] for k in range(d)]) for c in cor]
        grd = [[(2 * c[k] - 1) / h[k] * np.prod([one[l][c[l]] for l in range(d) if l != k])
                for k in range(d)] for c in cor]
        for i in range(m):
            flux = [sum(G[k][l] * grd[i][l] for l in range(d)) for k in range(d)]
            for j in range(m):
                A[i, j] += w * sum(flux[k] * grd[j][k] for k in range(d))
                B[i, j] += w * val[i] * val[j]
    I = np.concatenate([dof[i] for i in range(m) for _ in range(m)])
    J = np.concatenate([dof[j] for _ in range(m) for j in range(m)])
    N = ids.size
    return (sp.csr_matrix((A.ravel(), (I, J)), (N, N)), sp.csr_matrix((B.ravel(), (I, J)), (N, N)), ids)


def tie(ids, sign):
    """Glue the face {axis0 = first node} to itself by reversal of axis 1, with the given sign."""
    N = ids.size
    face = ids[0]
    k = face.shape[0]
    assert k % 2 == 1
    col, val = np.arange(N), np.ones(N)
    for i in range(k // 2):
        col[face[i]] = face[k - 1 - i]
        val[face[i]] = sign
    if sign < 0:
        val[face[k // 2]] = 0
    return sp.csr_matrix((val, (np.arange(N), col)), (N, N))


def lowest(A, M, T, its=12, direct=False):
    A, M = (T.T @ A @ T).tocsr(), (T.T @ M @ T).tocsr()
    dg = M.diagonal()
    keep = np.flatnonzero(dg > dg.max() * 1e-30)
    A, M = A[keep][:, keep], M[keep][:, keep]
    s = 1 / np.sqrt(A.diagonal())
    S = sp.diags(s)
    A, M = (S @ A @ S).tocsr(), (S @ M @ S).tocsr()
    one = 1 / s
    if direct:
        lu = sla.splu((A + 1e-13 * sp.eye(A.shape[0])).tocsc(), permc_spec="MMD_AT_PLUS_A",
                      diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        solve = lambda r, x0: lu.solve(r)
    else:
        import pyamg
        P = pyamg.smoothed_aggregation_solver(A + 1e-14 * sp.eye(A.shape[0]), B=one[:, None], max_coarse=300).aspreconditioner()
        solve = lambda r, x0: sla.cg(A, r, x0=x0, rtol=1e-8, maxiter=2000, M=P)[0]
    rng = np.random.default_rng(0)
    v = one * (1 + 0.1 * rng.random(len(one)))
    old = np.inf
    for _ in range(its):
        v /= np.sqrt(v @ (M @ v))
        lam = v @ (A @ v)
        if abs(lam - old) < 1e-6 * lam:
            break
        old = lam
        v = solve(M @ v, v / lam)
    return lam


def half(b, h, k):
    return h * np.sinh(np.linspace(0, np.arcsinh(b / h), k + 1))


def sym(b, h, k):
    g = half(b, h, k)
    return np.r_[-g[::-1], g[1:]]


LAT = np.arange(-160, 161) * 0.05


def mix(n, alpha, seed, q=1.0):
    pr = np.exp(-LAT ** 2 / 2)
    pr /= pr.sum()
    cnt = np.random.default_rng(seed).multinomial(int(n), pr).astype(float)
    use = cnt > 0
    xs, cs = LAT[use], cnt[use]
    e = n ** -0.25
    t = half(np.pi / 4, 0.08 * e, int(30 * q))           # theta, graded at 0
    tau = np.pi / 4 - t[::-1]                             # axis 0, starts at theta = pi/4
    c = sym(2.0, 0.5 * e, int(16 * q))
    mm = np.linspace(-7, 7, int(20 * q) + 1) / np.sqrt(n)
    th = np.pi / 4 - tau
    # rescale the quadrature in each cell so that theta^(2 alpha-1) is integrated exactly
    hi, lo = th[:-1], np.maximum(th[1:], 0)
    x1 = (1 - 1 / np.sqrt(3)) / 2
    gs = sum((lo + g * (hi - lo)) ** (2 * alpha - 1) for g in (x1, 1 - x1)) * (hi - lo) / 2
    fix = (hi ** (2 * alpha) - lo ** (2 * alpha)) / (2 * alpha) / gs

    def coef(x, cells):
        T, cc, m = np.pi / 4 - x[0], x[1], x[2]
        a = np.sin(T) ** 2
        b1, b2 = m - a * cc, m + (1 - a) * cc
        nK = np.zeros(len(T))
        for xx, k in zip(xs, cs):
            nK -= k * np.log1p((1 - a) * np.expm1(b1 * xx - b1 ** 2 / 2) + a * np.expm1(b2 * xx - b2 ** 2 / 2))
        w = (np.sin(T) * np.cos(T)) ** (2 * alpha - 1) * fix[cells[0]] * np.exp(-np.clip(nK, -600, 600))
        da = np.sin(2 * T) * cc
        z = 0 * T
        # rows: tau = pi/4 - theta, c = b2-b1, m = (1-a) b1 + a b2
        return w, [[1 + z, z, -da], [z, 2 + z, 2 * a - 1], [-da, 2 * a - 1, (1 - a) ** 2 + a ** 2 + da ** 2]]

    A, M, ids = fem([tau, c, mm], coef)
    return lowest(A, M, tie(ids, -1), direct=True)


def horn(n, P, a, q=1.0):
    """K = (|x|^2 - z^(2a))^2, x in R^P, in the variables z in [0,1] and v, |x|^2 = z^(2a) + n^(-1/2) sinh(v)."""
    z = half(1.0, 0.03 * n ** (-1 / (4 * a)), int(200 * q))
    v = np.linspace(-np.arcsinh(6.0), np.arcsinh(6.0), int(150 * q) + 1)
    r0 = n ** -0.5

    def coef(x, _):
        Z, V = x
        r2 = Z ** (2 * a) + r0 * np.sinh(V)
        ok = r2 > 0
        rr = np.where(ok, r2, 1.0)
        dv = r0 * np.cosh(V)
        w = np.where(ok, 0.5 * rr ** (P / 2 - 1) * dv, 0) * np.exp(-np.sinh(V) ** 2)
        vz = -2 * a * Z ** (2 * a - 1) / dv
        return w, [[1 + 0 * Z, vz], [vz, vz ** 2 + 4 * rr / dv ** 2]]

    A, M, ids = fem([z, v], coef)
    N = ids.size
    keep = np.ones(N)
    keep[ids[0]] = 0
    return lowest(A, M, sp.diags(keep).tocsr(), direct=True)


def conics(n, scale):
    k = lambda m: int(round(m * scale))
    top = 0.25 * np.log(n) + 5
    p = np.linspace(0, top, k(44) + 1)
    h = 3.0 / np.sqrt(n)
    q, psi = sym(top + 3, h, k(30)), half(np.pi / 2, h, k(22))

    def coef(x, _):
        P, Q, S = x
        Z = 1 + np.exp(Q - P) + np.exp(-2 * P)
        a, b, c = 1 / Z, np.exp(Q - P) / Z, np.exp(-2 * P) / Z
        K = b ** 4 + a ** 2 * c ** 2 - 2 * b ** 2 * a * c * np.cos(2 * S)
        w = np.pi * a * b * c * np.exp(-np.minimum(n * K, 700)) * (n * K < 40)
        gpp, gqq, gpq, z = 1 / a + 1 / c, 4 / b + 1 / a + 1 / c, 1 / c - 1 / a, 0 * a
        return w, [[gpp, gpq, z], [gpq, gqq, z], [z, z, gqq]]

    A, M, ids = fem([p, q, psi], coef)
    keep = np.ones(ids.size)
    keep[ids[0].ravel()] = 0
    return lowest(A, M, sp.diags(keep).tocsr())


def table(name, values, limit):
    prev = None
    for n, lam in values:
        slope = "" if prev is None else f"  slope {-np.log(lam / prev[1]) / np.log(n / prev[0]):.2f}"
        print(f"{name}  n=1e{round(np.log10(n))}  sigma_1 {lam:.3g}{slope}  exponent in the limit {limit}", flush=True)
        prev = (n, lam)


if __name__ == "__main__":
    job = sys.argv[1]
    if job == "constants":
        I = quad(lambda x: x * (1 + 4 * x + x * x) / (1 + x + x * x) ** 3, 0, np.inf)[0]
        print(f"I {I:.8f}  closed form {(4 * np.sqrt(3) * np.pi - 9) / 27:.8f}")
        # m = int over C^2 of exp(-|x^2-y^4|^2); with x = y^2 xi and polar coordinates in y, m = c J,
        # J = int over C of |xi^2-1|^(-3/2), computed from the Fourier series of |1-r^2 e^{2it}|^(-3/2).
        co = np.cumprod(np.r_[1.0, (0.75 + np.arange(200000)) / (1 + np.arange(200000))])
        k = np.arange(co.size)
        J = 2 * np.pi * np.sum(co ** 2 * (1 / (4 * k + 2) + 1 / (4 * k + 1)))
        J += 2 * np.pi * 0.5 / gamma(0.75) ** 2 * 2 * k.size ** -0.5      # tail, co^2 ~ k^(-1/2)/Gamma(3/4)^2
        m = np.pi / 4 * gamma(0.75) * J
        exact = np.pi ** 2 / 8 * gamma(0.25) ** 2 / gamma(0.75)
        print(f"m {m:.4f}  closed form {exact:.4f}")
        print(f"4 pi^2/(I m) {4 * np.pi ** 2 / (I * exact):.4f}")
    elif job == "conics":
        for e in (2, 4, 6):
            n = 10.0 ** e
            v = [conics(n, s) * n ** 0.25 for s in (0.75, 1.0)]
            print(f"conics  n=1e{e}  n^(1/4) sigma_1 on two grids {v[0]:.2f} {v[1]:.2f}  limit 6.3095", flush=True)
    elif job == "trap":
        table("trap", [(10.0 ** e, horn(10.0 ** e, 3, 2)) for e in (4, 5, 6, 7, 8)], 0.125)
    elif job == "mixture":
        for al in (0.1, 1.0):
            vals = []
            for e in (2, 4, 6, 8):
                r = [mix(10.0 ** e, al, 1000 * e + s, 0.8) for s in range(1, 22)]
                vals.append((10.0 ** e, float(np.median(r))))
            table(f"mixture alpha={al}", vals, max(0, (0.5 - al) / 2))
    else:
        sys.exit(__doc__)
