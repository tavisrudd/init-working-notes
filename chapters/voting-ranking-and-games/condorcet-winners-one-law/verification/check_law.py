#!/usr/bin/env python3
"""Numbers quoted in the chapter. No proof uses them.

1. exact, in rational arithmetic: three candidates and few voters, from the four types of a voter; for up to four voters also by
   enumeration of all profiles.
2. C_b(m,n) for n = 3, 4, 5 by a tensor product rule in the log-odds of x, against the formula. It does not use the slice coordinates.
3. C_b(m,n) for larger n with log m = n, by simulation with standard errors, against the formula. A sample point is replaced by the
   weighted mean along its log-odds line, which leaves the mean unchanged and makes the variance small.
4. the constants K_2 and K_4 of fixed even electorates, by a midpoint rule on the slice.
5. the thresholds lambda_alpha, from the equations: A(theta, lambda) = lambda, and the derivatives of the bracket in theta and s vanish;
   then I(lambda) - lambda from its definition, on a grid of theta, on both sides of the threshold.
Parts 2 to 5 are double precision without an error bound.
usage: check_law.py samples seed
"""
import sys
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial
import numpy as np
from scipy.optimize import brentq

samples, seed = int(sys.argv[1]), int(sys.argv[2])


def three(n, b):
    """Fixed candidate a: a voter puts nobody, only b, only c, or both above a, with probability 1/3, 1/6, 1/6, 1/3."""
    k, total = (n - b)//2, F(0)
    for i, j, l in product(range(n + 1), repeat=3):
        if i + j + l <= n and i + l <= k and j + l <= k:
            ways = factorial(n)//(factorial(i)*factorial(j)*factorial(l)*factorial(n - i - j - l))
            total += ways*F(1, 6)**(i + j)*F(1, 3)**(n - i - j)
    return 3*total


def profiles(n, b):
    good, orders = 0, list(permutations(range(3)))
    for p in product(orders, repeat=n):
        lead = [[sum(1 if r.index(x) < r.index(y) else -1 for r in p) for y in range(3) if y != x] for x in range(3)]
        good += any(min(row) >= b for row in lead)
    return F(good, 6**n)


print('1. three candidates')
for n, b in ((1, 1), (2, 2), (3, 1), (3, 3), (4, 2), (5, 1), (6, 2)):
    v = three(n, b)
    if n <= 4:
        assert v == profiles(n, b)
    print(f'n={n} b={b}: C = {v}')

ell = lambda a: a/np.tanh(a) - 1
logG = lambda a: 4*np.log(np.sinh(a)) - np.log(np.sinh(a)*np.cosh(a) - a)
logistic = lambda y: 1/(1 + np.exp(-y))


def centre(L, n, b):
    return brentq(lambda a: n*ell(a) + np.log(2*np.sinh(a)) + (1 - b)*a + .5*np.log(np.pi*n/3) - L, 1e-6, 300)


def scaled_law(L, n, b):
    """m times the right side of the formula, m = e^L"""
    a = centre(L, n, b)
    return 4/9*np.sqrt(6*np.pi*n)*np.exp(logG(a) - 2*(b - 1)*a)


def quadrature(m, n, b, N):
    y = np.linspace(-32, 32, N)
    x = logistic(y)
    w, k, total = x*(1 - x)*(y[1] - y[0]), (n - b)//2, 0.
    for x0, w0 in zip(x, w):
        P = [np.array(1 - x0), np.array(x0)][:k + 1]
        for i in range(n - 1):
            X, Q = x.reshape((N,) + (1,)*i), []
            for j in range(min(k, len(P)) + 1):
                Q.append((P[j]*(1 - X) if j < len(P) else 0) + (P[j - 1]*X if j else 0))
            P = Q
        v = np.clip(sum(P), 0, 1)**(m - 1)
        for i in range(n - 1):
            v = np.tensordot(v, w, axes=([-1], [0]))
        total += w0*float(v)
    return m*total


print('2. quadrature')
print(f'test: C(3 candidates, 3 voters) = {quadrature(3, 3, 1, 160):.10f}, 17/18 = {17/18:.10f}')
for n, b, N in ((3, 1, 200), (4, 2, 90), (5, 1, 40)):
    for m in (10, 100, 10**6):
        e = quadrature(m, n, b, N)
        print(f'n={n} b={b} m={m}: C = {e:.4g}  formula/C = {scaled_law(np.log(m), n, b)/m/e:.3f}')


def simulate(L, n, b, rng):
    a, M, out = centre(L, n, b), np.exp(L), []
    j = np.arange((n - b)//2 + 1, n + 1)
    top = 2*a + 12
    th = np.concatenate([np.linspace(-6, 0, 600)[:-1], np.linspace(0, top, int(top*max(4*n, 100)))])
    w = np.gradient(th)
    for _ in range(samples):
        y = rng.logistic(size=n)
        t = logistic(y + brentq(lambda c: logistic(y + c).sum() - n/2, -60, 60, xtol=1e-13))
        q = np.zeros(n + 1)
        q[0] = 1
        for ti in t:
            q[1:] = q[1:]*(1 - ti) + q[:-1]*ti
            q[0] *= 1 - ti
        lp = np.zeros(len(th))
        for ti in t:
            lp -= np.logaddexp(np.log(ti) - th/2, np.log1p(-ti) + th/2)
        rho = np.zeros(len(th))
        for i in j[::-1]:                                       # Horner in e^(-theta), scaled at the first term
            rho = rho*np.exp(-th) + q[i]
        lr = np.minimum(lp + np.log(rho) - th*(j[0] - n/2), -1e-15)
        lose = np.where(lr > -30, (M - 1)*np.log1p(-np.exp(lr)), -np.exp(np.minimum(lr + L, 700)))
        out.append((np.exp(2*lp + lose + 2*L)*w).sum()/(np.exp(2*lp)*w).sum())
    return np.mean(out), np.std(out)/np.sqrt(samples)


print(f'3. simulation, log m = n, {samples} samples, seed {seed}')
rng = np.random.default_rng(seed)
for n, b in ((11, 1), (41, 1), (161, 1), (10, 2), (40, 2), (160, 2), (41, 3), (161, 3)):
    v, s = simulate(float(n), n, b, rng)
    print(f'n={n} b={b}: m C = {v:.4g} +- {s:.1g}  formula/C = {scaled_law(float(n), n, b)/v:.3f} +- {s/v:.3f}')

print('4. fixed even electorates')
u = (np.arange(4000) + .5)/4000
print(f'K_2 = {np.mean(2*u*(1 - u)/(u*u + (1 - u)**2)**2):.6f}')


def K4(N):
    u, total = (np.arange(N) + .5)/N, 0.
    y, z = u[:, None], u[None, :]
    for x in u:
        s = 2 - x - y - z
        ok = (s > 0) & (s < 1)
        e2 = lambda A, B: A[0]*B[2] + A[1]*B[1] + A[2]*B[0]
        pair = lambda p, q: ((1 - p)*(1 - q), p*(1 - q) + q*(1 - p), p*q)
        d = np.where(ok, e2(pair(x, y), pair(z, s)), 1)
        V = x*(1 - x) + y*(1 - y) + z*(1 - z) + s*(1 - s)
        total += np.where(ok, V/d**2, 0).sum()
    return total/2/N**3


print(f'K_4 = {K4(120):.4f} and {K4(240):.4f} for two grids; sqrt(24 pi)/9 = {np.sqrt(24*np.pi)/9:.4f}')

print('5. thresholds')


def bracket(s, a, al):                                            # without the term s lambda; theta = 2a, 1 < s < 2
    r = s - 1
    return -s*(2*al - 1)*a + np.log(np.sinh(a)) - np.log(np.sinh(r*a)/r)


for name, al in (('0.55', .55), ('0.6', .6), ('2/3', 2/3), ('0.75', .75), ('0.9', .9)):
    def at(s):
        r = s - 1
        a = brentq(lambda a: -s*(2*al - 1) + 1/np.tanh(a) - r/np.tanh(r*a), 1e-4, 300)
        lam = a*(2*al - 1) + a/np.tanh(r*a) - 1/r
        return r*lam + bracket(s, a, al), lam, a
    s = brentq(lambda s: at(s)[0], 1 + 1e-4, 1/al - 1e-6)
    lam = at(s)[1]

    def I(lam):
        a = np.geomspace(lam/(2*al)*1.0001, 3*at(s)[2] + 5, 1500)[:, None]
        p = np.linspace(0, 6, 3001)[None, 1:] + 1e-7
        ls = lambda x: np.abs(x) + np.log(-np.expm1(-2*np.abs(x))) - np.log(2)
        logM = -p*a + ls((1 - p)*a) - np.log(np.abs(1 - p)) - ls(a)
        return np.maximum(p*(lam - 2*al*a) - logM, 0).max(1).min()
    print(f'alpha = {name}: lambda_alpha = {lam:.5f}  (s = {s:.4f}, a = {at(s)[2]:.4f})  '
          f'I - lambda at 0.98 and 1.02 times it: {I(.98*lam) - .98*lam:+.4f} {I(1.02*lam) - 1.02*lam:+.4f}')
