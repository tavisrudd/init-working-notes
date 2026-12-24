"""Self-contained numerical, symbolic, and exact rational verification for the design-cube, periodic Jacobi ring, and Poncelet polygon theorems.

Checks:
 1. Design cube (thm:design-cube): random periodic Jacobi rings, N = 2..5,
    leading coefficient and point evaluation z outside hull and in an open gap,
    compared against a linear program on a dense grid.
 2. Rings over cube points (thm:rings-over-cube): interior points give 2^(N-1)
    distinct rings; cube vertices (m=0) give a unique persymmetric ring.
 3. Poncelet polygon rings (thm:poncelet-ring): spectrum E, least sup norm
    2 prod a_n, site gap point r - 2 h_n, and exact average identity
    (1/N) sum(r - 2 h_n) = c across eight closing pairs (N, k), N = 3..7.
 4. Harmonic measure = Poncelet rotation number (thm:harmonic-rotation):
    12 random two-interval shapes, elliptic integral ratio vs iterated map.
 5. Toda flow speed (thm:toda-flow): contact angle speed 2 L_n gives Toda
    lattice with sign -1 on five starting tangents.
 6. Exact symbolic identities (sympy): Poncelet quartic/side identities
    (lem:poncelet-identities), birational map to Weierstrass curve E
    (lem:weierstrass-model), and Heron/Fuss factorisations of X(2P) and
    X(2P) + r^2 (thm:rational-classification).
 7. Exact rational-endpoint classification (thm:rational-classification):
    all 14713 primitive shapes with S <= 60 in exact Fraction arithmetic, plus
    independent Pell Hankel determinant check for S <= 25, degrees 2..6.

Replay:
  uv run --with numpy --with scipy --with sympy python check_all.py
"""
import itertools
from collections import Counter
from fractions import Fraction as F
from math import gcd
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq, linprog

rng = np.random.default_rng(20261223)


def ring(a, b, phi=0.0):
    N = len(b)
    J = np.diag(np.asarray(b, float)).astype(complex)
    for i in range(N):
        j = (i + 1) % N
        t = a[i] * (np.exp(1j * phi) if i == N - 1 else 1.0)
        J[i, j] += t
        J[j, i] += np.conj(t)
    return J


def edges(a, b):
    return np.sort(np.concatenate([
        np.linalg.eigvalsh(ring(a, b, 0.0)),
        np.linalg.eigvalsh(ring(a, b, np.pi)),
    ]))


def variance(x, w, f, N, c, s):
    V = np.vander((x - c) / s, N + 1, increasing=True)
    keep = w > 1e-14
    return float(f @ np.linalg.solve(V[keep].T @ (w[keep, None] * V[keep]), f))


def reconstruct_rings(x, M, T, b_sum, g):
    N = len(g) + 1
    Pp = np.array([np.prod(g[i] - np.delete(g, i)) for i in range(N - 1)])
    S = np.array([-T(t) for t in g]) / Pp
    Q = M ** 2 / (4.0 * Pp ** 2)
    disc = np.maximum(0.0, S ** 2 / 4.0 - Q)
    root = np.sqrt(disc)
    open_idx = [i for i in range(N - 1) if disc[i] > 1e-12]
    found = []
    for signs in itertools.product((1, -1), repeat=len(open_idx)):
        sg = np.zeros(N - 1)
        for idx, sgn in zip(open_idx, signs):
            sg[idx] = sgn
        X2 = S / 2.0 + sg * root
        a0 = np.sqrt(X2.sum())
        v, vp, al, be = np.sqrt(X2) / a0, np.zeros(N - 1), [], [0.0]
        for _ in range(N - 1):
            u = g * v
            al.append(float(u @ v))
            u = u - al[-1] * v - be[-1] * vp
            be.append(float(np.linalg.norm(u)))
            vp, v = v, u / be[-1] if be[-1] > 1e-12 else u
        inner = np.array(be[1:N - 1])
        last = M / (2.0 * a0 * np.prod(inner))
        b0 = b_sum - g.sum()
        A = np.concatenate([[a0], inner, [last]])
        B = np.concatenate([[b0], al])
        found.append((A, B))
    return found


def part1():
    worst = lpgap = 0.0
    for N in (2, 3, 4, 5):
        for _ in range(3):
            a, b = rng.uniform(0.6, 1.4, N), rng.uniform(-0.7, 0.7, N)
            x = edges(a, b)
            M = 2.0 * np.prod(a)
            gaps = [(x[2 * i + 1], x[2 * i + 2]) for i in range(N - 1)]
            Rp = np.array([np.prod(np.abs(np.delete(x, i) - x[i])) for i in range(2 * N)])
            T = lambda t: np.linalg.det(t * np.eye(N) - ring(a, b, np.pi / 2)).real
            c, s = (x[0] + x[-1]) / 2.0, (x[-1] - x[0]) / 2.0
            zs = [None, x[-1] + 0.7, x[0] - 0.3] + [l + 0.4 * (h - l) for l, h in gaps[:1]]
            grid = np.unique(np.concatenate([np.linspace(x[2 * i], x[2 * i + 1], 150) for i in range(N)]))
            for z in zs:
                for kind in ("random", "vertex"):
                    zeros = [l + (rng.uniform() if kind == "random" else rng.integers(2)) * (h - l) for l, h in gaps]
                    if z is not None and gaps[0][0] < z < gaps[0][1]:
                        zeros[0] = x[-1] + rng.uniform(0.0, 2.0)
                    w = np.prod([np.abs(x - g) for g in zeros], axis=0) / Rp
                    if z is not None:
                        w = w / np.abs(x - z)
                    w /= w.sum()
                    f = np.zeros(N + 1)
                    if z is None:
                        f[N], target = s ** -N, 1.0 / M ** 2
                    else:
                        f = np.array([((z - c) / s) ** j for j in range(N + 1)])
                        target = (T(z) / M) ** 2
                    worst = max(worst, abs(variance(x, w, f, N, c, s) / target - 1.0))
                V = np.vander((grid - c) / s, N + 1, increasing=True).T
                r = linprog(np.ones(2 * len(grid)), A_eq=np.hstack([V, -V]), b_eq=f, bounds=(0, None), method="highs")
                lpgap = max(lpgap, abs(r.fun ** 2 / target - 1.0))
    assert worst < 1e-10 and lpgap < 1e-9
    print(f"1  design cube: worst rel variance err {worst:.1e}, LP mismatch {lpgap:.1e}")


def part2():
    ok_int = ok_vtx = 0
    err = persym_err = 0.0
    for N in (2, 3, 4, 5):
        a, b = rng.uniform(0.6, 1.4, N), rng.uniform(-0.7, 0.7, N)
        x = edges(a, b)
        M = 2.0 * np.prod(a)
        T = lambda t: np.linalg.det(t * np.eye(N) - ring(a, b, np.pi / 2)).real
        g_int = np.array([x[2 * i + 1] + rng.uniform(0.1, 0.9) * (x[2 * i + 2] - x[2 * i + 1]) for i in range(N - 1)])
        found = reconstruct_rings(x, M, T, b.sum(), g_int)
        for A, B in found:
            err = max(err, np.max(np.abs(edges(A, B) - x)),
                      np.max(np.abs(np.linalg.eigvalsh(ring(A, B)[1:, 1:]) - g_int)))
        vecs = [np.concatenate([A, B]) for A, B in found]
        dist = min(np.linalg.norm(p - q) for p, q in itertools.combinations(vecs, 2))
        ok_int += len(found) == 2 ** (N - 1) and dist > 1e-6

        g_vtx = np.array([x[2 * i + 1 + rng.integers(2)] for i in range(N - 1)])
        vtx_found = reconstruct_rings(x, M, T, b.sum(), g_vtx)
        assert len(vtx_found) == 1
        Av, Bv = vtx_found[0]
        persym_err = max(persym_err, abs(Av[0] - Av[-1]),
                         np.max(np.abs(Av[1:-1] - Av[1:-1][::-1])) if N > 2 else 0.0,
                         np.max(np.abs(Bv[1:] - Bv[1:][::-1])))
        ok_vtx += 1
    assert ok_int == 4 and ok_vtx == 4 and err < 1e-12 and persym_err < 1e-12
    print(f"2  rings over cube: {ok_int}/4 interior 2^(N-1) rings (err {err:.1e}), {ok_vtx}/4 persymmetric vertices (err {persym_err:.1e})")


def rotation(R, r, d):
    f = lambda t: 1.0 / np.sqrt(R * R + d * d - r * r - 2.0 * R * d * np.cos(t))
    return quad(f, 0.0, np.arccos((d + r) / R), epsabs=1e-13)[0] / quad(f, 0.0, np.pi, epsabs=1e-13)[0]


def chain(R, r, d, psi, n):
    psis, V = [psi], []
    for _ in range(n):
        p = psis[-1]
        nrm = np.array([np.cos(p), np.sin(p)])
        h = r + d * nrm[0]
        P = h * nrm + np.sqrt(R * R - h * h) * np.array([-nrm[1], nrm[0]])
        V.append(P)
        q = P - np.array([d, 0.0])
        psis.append(2.0 * np.arctan2(q[1], q[0]) - p)
    psis = np.unwrap(psis)
    return psis, r + d * np.cos(psis), np.array(V)


def part3():
    e_spec = e_close = e_var = e_avg = 0.0
    R, d = 1.0, 0.3
    for N, k in ((3, 1), (4, 1), (5, 1), (5, 2), (6, 1), (7, 1), (7, 2), (7, 3)):
        r = brentq(lambda s: rotation(R, s, d) - k / N, 1e-9, R - d - 1e-9, xtol=1e-14)
        want = np.array([r - 2 * R, -r - 2 * d, 2 * d - r, 2 * R + r])
        mid, half = (want[1] + want[2]) / 2.0, (want[2] - want[1]) / 2.0
        g_fn = lambda t, j: ((mid + half * np.sin(t)) ** j) / np.sqrt(
            (mid + half * np.sin(t) - want[0]) * (want[3] - mid - half * np.sin(t)))
        c_eq = quad(g_fn, -np.pi / 2, np.pi / 2, args=(1,), epsabs=1e-14)[0] / quad(
            g_fn, -np.pi / 2, np.pi / 2, args=(0,), epsabs=1e-14)[0]
        prod = []
        for psi in rng.uniform(0.0, 2.0 * np.pi, 4):
            p, h, V = chain(R, r, d, psi, N)
            e_close = max(e_close, abs(p[-1] - p[0] - 2.0 * np.pi * k))
            a, b = np.hypot(V[:, 0] - d, V[:, 1]), 2.0 * h[:N] - r
            x = edges(a, b)
            prod.append(np.prod(a))
            simple = np.array([x[0], x[-1]] + [t for i in range(1, 2 * N - 1, 2) if x[i + 1] - x[i] > 1e-5 for t in x[i:i + 2]])
            e_spec = max(e_spec, np.max(np.abs(np.sort(simple) - want)) if len(simple) == 4 else 9.0)
            w, y = [], []
            for phi in (0.0, np.pi):
                ev, U = np.linalg.eigh(ring(a, b, phi))
                w.append(np.abs(U[0]) ** 2 / 2.0)
                y.append(ev)
            y, w = np.concatenate(y), np.concatenate(w)
            f = np.zeros(N + 1)
            f[N] = 1.0
            e_var = max(e_var, abs(variance(y, w, f, N, 0.0, 1.0) * 4.0 * np.prod(a) ** 2 - 1.0))
            D_eigs = np.linalg.eigvalsh(ring(a, b)[1:, 1:])
            e_spec = max(e_spec, np.min(np.abs(D_eigs - (r - 2.0 * h[0]))))
            e_avg = max(e_avg, abs(np.mean(r - 2.0 * h[:N]) - c_eq))
        e_spec = max(e_spec, np.ptp(prod))
    assert e_close < 1e-12 and e_spec < 1e-12 and e_var < 1e-8 and e_avg < 1e-13
    print(f"3  Poncelet rings: closure {e_close:.1e}, spec/prod/gap {e_spec:.1e}, var {e_var:.1e}, avg(r-2h)-c {e_avg:.1e}")


def part4():
    e1 = e2 = 0.0
    for _ in range(12):
        L1 = rng.uniform(0.2, 2.0)
        G = rng.uniform(0.1, 2.0)
        L2 = L1 + rng.uniform(0.05, 3.0)
        R, d, r = (L1 + L2 + G) / 4.0, G / 4.0, (L2 - L1) / 4.0
        e = [0.0, L1, L1 + G, L1 + G + L2]
        mid, half = (e[1] + e[2]) / 2.0, (e[2] - e[1]) / 2.0
        g_fn = lambda t, j: ((mid + half * np.sin(t)) ** j) / np.sqrt(
            (mid + half * np.sin(t) - e[0]) * (e[3] - mid - half * np.sin(t)))
        c_eq = quad(g_fn, -np.pi / 2, np.pi / 2, args=(1,), epsabs=1e-13)[0] / quad(
            g_fn, -np.pi / 2, np.pi / 2, args=(0,), epsabs=1e-13)[0]
        m0, h0 = L1 / 2.0, L1 / 2.0
        dens = lambda t: (c_eq - (m0 + h0 * np.sin(t))) / np.sqrt(
            (e[2] - m0 - h0 * np.sin(t)) * (e[3] - m0 - h0 * np.sin(t))) / np.pi
        om = quad(dens, -np.pi / 2, np.pi / 2, epsabs=1e-13)[0]
        rho = rotation(R, r, d)
        e1 = max(e1, abs(om - rho))
        n = 4000
        p, _, _ = chain(R, r, d, 0.3, n)
        e2 = max(e2, abs((p[-1] - p[0]) / (2.0 * np.pi * n) - rho) * n)
    assert e1 < 1e-14 and e2 < 0.5
    print(f"4  harmonic measure - rotation number {e1:.1e}; iterated map n*err <= {e2:.2f}")


def part5():
    R, r, d, N = 1.0, 0.45, 0.25, 9
    L = lambda p: 2.0 * np.sqrt(R * R - (r + d * np.cos(p)) ** 2)
    def data(psi):
        p, h, V = chain(R, r, d, psi, N)
        return p, np.hypot(V[:, 0] - d, V[:, 1]), 2.0 * h - r
    worst = 0.0
    for psi in rng.uniform(0.0, 6.0, 5):
        eps = 1e-5
        s = eps * 2.0 * L(psi)
        (p0, a0, b0), (p1, a1, b1), (p2, a2, b2) = data(psi), data(psi + s), data(psi - s)
        da, db = (a1 - a2) / (2.0 * eps), (b1 - b2) / (2.0 * eps)
        worst = max(
            worst,
            np.max(np.abs(da[:-1] + a0[:-1] * (b0[1:-1] - b0[:-2]))),
            np.max(np.abs(db[1:N] + 2.0 * (a0[1:N] ** 2 - a0[:N - 1] ** 2))),
            np.max(np.abs((p1 - p2) / (2.0 * eps) - 2.0 * L(p0))),
        )
    assert worst < 1e-8
    print(f"5  Toda flow (sign -1): worst residual {worst:.1e}")


def part6():
    R, r, d, x, s, h = sp.symbols("R r d x s h")
    D = ((x - r) ** 2 - 4 * R ** 2) * ((x + r) ** 2 - 4 * d ** 2)
    c_ang = (R ** 2 + s - d ** 2) / (2 * R * sp.sqrt(s))
    e1 = 2 * R * (r / sp.sqrt(s)) * c_ang
    e2 = R ** 2 * (r ** 2 / s - (1 - c_ang ** 2))
    q = 2 * s - r ** 2 - 2 * R ** 2 - 2 * d ** 2
    prod = x ** 2 - x * (2 * r - 2 * e1) + r ** 2 - 2 * r * e1 + 4 * e2
    i1 = sp.simplify(sp.expand(D - (x ** 2 + q) ** 2 + 4 * s * prod))
    ss = 2 * (d ** 2 - (h - r) ** 2 + r ** 2) + 2 * (R ** 2 - h ** 2)
    i2 = sp.expand(2 * ss - 2 * r ** 2 - 4 * R ** 2 - 4 * d ** 2 + 2 * (r - 2 * h) ** 2)

    # Birational map to Weierstrass curve E
    c0 = -(2 * R ** 2 + 2 * d ** 2 + r ** 2)
    X, Y = sp.symbols("X Y")
    x_map = (Y + r * (R ** 2 - d ** 2)) / X
    y_map = x_map ** 2 + c0 - 2 * X
    weier = Y ** 2 - (X + (R + d) ** 2) * (X + (R - d) ** 2) * (X + r ** 2)
    i3 = sp.simplify(sp.together(y_map ** 2 - D.subs(x, x_map)).as_numer_denom()[0] / (4 * X ** 2) - 0)
    # Check that y_map^2 - D(x_map) vanishes modulo weier = 0
    num = sp.expand(sp.together(y_map ** 2 - D.subs(x, x_map)).as_numer_denom()[0])
    i3 = sp.simplify(sp.rem(num, weier, Y))

    # Heron and Fuss factorisations for X(2P)
    a0, b0, c0p = sp.symbols("a0 b0 c0p")
    lam = (a0 ** 2 * b0 ** 2 + b0 ** 2 * c0p ** 2 + c0p ** 2 * a0 ** 2) / (2 * a0 * b0 * c0p)
    X2P = lam ** 2 - (a0 ** 2 + b0 ** 2 + c0p ** 2)
    heron = -(a0 ** 2 * b0 ** 2 * c0p ** 2 / 4) * (
        (1 / a0 + 1 / b0 + 1 / c0p)
        * (1 / a0 + 1 / b0 - 1 / c0p)
        * (1 / a0 - 1 / b0 + 1 / c0p)
        * (-1 / a0 + 1 / b0 + 1 / c0p)
    )
    fuss = (a0 ** 2 * b0 ** 2 * c0p ** 2 / 4) * (1 / a0 ** 2 + 1 / b0 ** 2 - 1 / c0p ** 2) ** 2
    i4 = sp.simplify(X2P - heron)
    i5 = sp.simplify(X2P + c0p ** 2 - fuss)
    assert i1 == 0 and i2 == 0 and i3 == 0 and i4 == 0 and i5 == 0
    print(f"6  symbolic (sympy): D={i1}, side={i2}, birational={i3}, Heron={i4}, Fuss={i5}")


def _order(A, B, C):
    if A * B * C == 0:
        return 2
    a = F(A * A + B * B + C * C)
    b = F(A * A * B * B + A * A * C * C + B * B * C * C)
    P = Q = (F(0), F(A * B * C))
    for n in range(2, 13):
        if P[0] == Q[0]:
            if P[1] == -Q[1]:
                return n
            l = (3 * Q[0] ** 2 + 2 * a * Q[0] + b) / (2 * Q[1])
        else:
            l = (Q[1] - P[1]) / (Q[0] - P[0])
        x = l * l - a - P[0] - Q[0]
        Q = (x, -(Q[1] + l * (x - Q[0])))
    return 0


def _pell(e, nmax):
    c = [F(1)]
    for t in e:
        c = [(c[i] if i < len(c) else 0) - t * (c[i - 1] if i else 0) for i in range(len(c) + 1)]
    s = [F(1)]
    for k in range(1, 2 * nmax + 3):
        s.append(((c[k] if k < 5 else F(0)) - sum(s[i] * s[k - i] for i in range(1, k))) / 2)
    s = s[3:]
    for N in range(2, nmax + 1):
        M = [[s[i + j] for j in range(N - 1)] for i in range(N - 1)]
        zero = False
        for i in range(N - 1):
            k = next((q for q in range(i, N - 1) if M[q][i]), None)
            if k is None:
                zero = True
                break
            M[i], M[k] = M[k], M[i]
            for q in range(i + 1, N - 1):
                f = M[q][i] / M[i][i]
                M[q] = [u - f * v for u, v in zip(M[q], M[i])]
        if zero:
            return N
    return 0


def part7(cmax=60):
    cnt, bad, total = Counter(), 0, 0
    for S in range(3, cmax + 1):
        for G in range(1, S - 1):
            for L1 in range(1, (S - G) // 2 + 1):
                L2 = S - G - L1
                if gcd(gcd(G, L1), L2) > 1:
                    continue
                total += 1
                A, B, C = S + G, S - G, L2 - L1
                n = _order(A, B, C)
                rule = 2 if C == 0 else 3 if B * C + A * C == A * B else 4 if (B * C) ** 2 + (A * C) ** 2 == (A * B) ** 2 else 0
                bad += n != rule
                if S <= 25:
                    bad += _pell((0, L1, L1 + G, S), 6) != n
                cnt[n] += 1
    assert bad == 0 and total == 14713
    print(f"7  rational endpoints (S<={cmax}): {total} primitive shapes, orders {dict(cnt)}, mismatches {bad}")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
    part6()
    part7(60)
