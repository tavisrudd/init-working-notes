"""Finds the data and the rules in certificate.json. Floating point with 60 digits; nothing here is trusted.

check.py proves every claim about the stored numbers in interval arithmetic.
Run: uv run --no-project --with mpmath==1.3.0 --with numpy==2.5.5 --with scipy==1.18.1 python search.py
"""
import json
import mpmath as mp
import numpy as np
from scipy.optimize import minimize

mp.mp.dps = 60
N, B = 10**6, 3
A = mp.pi / mp.sqrt(2)


def disc(x): return mp.tanh(mp.mpf(x) / 2)


def zeros(n):
    lam = mp.tanh(mp.mpf(B) / 2)**2
    s = 0 if n % 2 else 1
    return [mp.sqrt(lam) * mp.ellipfun('sn', mp.ellipk(lam**2) * mp.mpf(2*j - s) / n, m=lam**2)
            for j in range(-n, n + 1) if abs(2*j - s) <= n - 1]


# A million observations recorded to two decimals: rounded counts of the mixture of N(-1,1) and N(1,1), cut to [-3,3].
xs = list(range(-300, 301))
dens = [mp.exp(-(mp.mpf(x)/100 - 1)**2 / 2) + mp.exp(-(mp.mpf(x)/100 + 1)**2 / 2) for x in xs]
total = sum(dens)
counts = [int(mp.nint(N * v / total)) for v in dens]
counts[300] += N - sum(counts)
z = [disc(mp.mpf(x)/100) for x in xs]
ker = lambda a, b: 1 / (1 - a*b)
potential = lambda t: mp.fsum(c * ker(t, s) for c, s in zip(counts, z))
grid_potential = [potential(t) for t in z]
square = mp.fsum(c*u for c, u in zip(counts, grid_potential))


def bound(t, w, pot):
    q = square - 2*mp.fsum(a*b for a, b in zip(w, pot)) + mp.fsum(a*e*ker(b, f) for a, b in zip(w, t) for e, f in zip(w, t))
    return A * mp.sqrt(abs(q))


def gauss(m):
    zs = zeros(m)
    v = [c / mp.fprod(1 - a*t for a in zs)**2 for c, t in zip(counts, z)]
    p0, p1, al, be, old = [mp.mpf(0)]*len(z), [mp.mpf(1)]*len(z), [], [], None
    for _ in range(m):
        norm = mp.fsum(a*p*p for a, p in zip(v, p1))
        al.append(mp.fsum(a*p*p*t for a, p, t in zip(v, p1, z)) / norm)
        be.append(norm/old if old else norm)
        old = norm
        p0, p1 = p1, [(t - al[-1])*p - (be[-1] if len(be) > 1 else 0)*q for t, p, q in zip(z, p1, p0)]
    J = mp.matrix(m, m)
    for i in range(m):
        J[i, i] = al[i]
        if i:
            J[i, i-1] = J[i-1, i] = mp.sqrt(be[i])
    ev, V = mp.eigsy(J)
    return [2*mp.atanh(e) for e in ev], [be[0]*V[0, i]**2*mp.fprod(1 - a*ev[i] for a in zs)**2 for i in range(m)]


def best_weights(t, pot):
    """Weights of mass N that minimise the bound for given nodes."""
    n = len(t)
    M = mp.matrix(n + 1, n + 1)
    r = mp.matrix(n + 1, 1)
    for i in range(n):
        for j in range(n):
            M[i, j] = ker(t[i], t[j])
        M[i, n] = M[n, i] = 1
        r[i] = pot[i]
    r[n] = N
    return list(mp.lu_solve(M, r))[:n]


def printed(w, digits):
    """Integers in units of 10^-digits with sum N exactly; the largest one takes the rounding."""
    k = [int(mp.nint(a * 10**digits)) for a in w]
    k[max(range(len(k)), key=lambda i: k[i])] += N * 10**digits - sum(k)
    return k


def free(m, node_digits=8, weight_digits=3):
    x, _ = gauss(m)
    k = [int(mp.nint(a * 10**node_digits)) for a in x]
    t = [disc(mp.mpf(a) / 10**node_digits) for a in k]
    pot = [potential(s) for s in t]
    w = printed(best_weights(t, pot), weight_digits)
    return k, w, bound(t, [mp.mpf(a)/10**weight_digits for a in w], pot)


def original(n, weight_digits=6):
    idx = sorted({min(range(601), key=lambda i: abs(z[i] - a)) for a in zeros(n)})
    t, pot = [z[i] for i in idx], [grid_potential[i] for i in idx]
    w = printed(best_weights(t, pot), weight_digits)
    return [xs[i] for i in idx], w, bound(t, [mp.mpf(a)/10**weight_digits for a in w], pot)


out = dict(observations=N, error='0.01', data=dict(first=-300, unit='0.01', counts=counts))
for m in range(12, 18):
    x, w, e = free(m)
    print('free nodes', m, mp.nstr(e, 5), 'weights positive', min(w) > 0)
    if e < 0.0099 and min(w) > 0:
        out['free'] = dict(node_unit='1e-8', nodes=x, weight_unit='1e-3', weights=w)
        break
for n in range(14, 34):
    x, w, e = original(n)
    print('original observations', n, mp.nstr(e, 5), 'weights positive', min(w) > 0)
    if e < 0.0099 and min(w) > 0:
        out['original'] = dict(node_unit='0.01', nodes=x, weight_unit='1e-6', weights=w)
        break


def clusters(size):
    """Points with two decimals that nearly minimise the sum of 1/|B_j(x_j)|, and multiplicities proportional to it."""
    g = lambda d: np.log(np.abs(np.tanh(d / 2)) + 1e-300)

    def logs(x):
        d = x[:, None] - x[None, :] + 1e9*np.eye(len(x))
        return g(d).sum(1)

    def cost(x):
        v = -logs(x)
        return v.max() + np.log(np.exp(v - v.max()).sum())
    start = np.array([float(2*mp.atanh(a)) for a in zeros(size)])
    start *= B / abs(start).max()
    x = minimize(cost, start, bounds=[(-B, B)]*size, method='L-BFGS-B', options=dict(maxiter=10000)).x
    k = np.round(np.sort(x)*100).astype(int)
    v = np.exp(-logs(k/100))
    n = np.maximum(1, np.floor(N*v/v.sum())).astype(int)
    n[n.argmax()] += N - n.sum()
    return [int(a) for a in k], [int(a) for a in n], logs(k/100)


for kind, power in (('needs_original', 1), ('needs_free', 2)):
    for m in range(5, 40):
        k, n, lb = clusters(m + 1)
        if power == 1:
            ok = (np.log(n) + lb).min() > np.log((2*m/np.pi + 4)*0.01) + 1e-3
        else:
            ok = np.log(4*m/np.pi + 4) + np.log(0.01) + np.log((np.exp(-2*lb)/n).sum()) < -1e-3
        if ok:
            out[kind] = dict(unit='0.01', points=k, counts=n)
    print(kind, len(out[kind]['points']))
with open('certificate.json', 'w') as f:
    json.dump(out, f, separators=(',', ':'))
    f.write('\n')
