"""Numerical values of the mean waits (floating point). They support the decimals in the text and no proof.

The integral of exp(-q) over R^d, q homogeneous of degree four, is Gamma(d/4)/4 times the integral of q^(-d/4) over the surface of the cube
[-1,1]^d. Around each of the 2d zeros of q, the centres of the faces, we use polar coordinates r = rho^2 and Gauss-Legendre rules.
q is computed from the patterns, not from the formulas of the text. The same routine is tested on Watson's integral.
The resistance of the arcs is computed from the eigenvalues of the Hessian of U.
Command: uv run --no-project --with numpy==2.3.5 python check_constants.py
"""
import itertools as it
import math
import numpy as np

adj = lambda a, b: 1 if (a-b) % 5 in (1, 4) else -1
P5 = list(it.combinations(range(5), 2))
five = np.array([[1, 1]+[-1 if i in r else 1 for r in P5] for i in range(5)])
six = np.vstack([five, [1, -1]+[adj(a, b) for a, b in P5]])
b16 = np.array([c for c in it.product((1, -1), repeat=5) if c[0] == 1]).T

def integral(S, N):
    m, n = S.shape; d = m-1
    a = (S[:-1]*S[-1]).astype(float)                                   # soft directions at the last pattern
    lam, W = np.linalg.eigh(np.eye(n)-(np.vstack([np.ones(n), a]).T@np.vstack([np.ones(n), a]))/n)
    W = W[:, lam > .5]; pp = list(it.combinations(range(d), 2))
    G = np.array([W.T@(a[j]*a[l]) for j, l in pp])
    x, wx = np.polynomial.legendre.leggauss(N)
    y = np.array(list(it.product(x, repeat=d-2))); wy = np.array([math.prod(c) for c in it.product(wx, repeat=d-2)])
    tot = 0.
    for ax in range(d):
        o = [k for k in range(d) if k != ax]
        for b in range(d-1):
            for sg in (1, -1):
                v = np.insert(y, b, sg, axis=1)
                for p, ww in zip((x+1)/2, wx/2):
                    r = p*p; u = np.empty((len(v), d)); u[:, ax] = 1; u[:, o] = r*v
                    h = .5*((np.stack([u[:, j]*u[:, l] for j, l in pp], 1)/r@G)**2).sum(1)
                    tot += ww*(wy*h**(-d/4)).sum()*2*p*r**(d-2-d/2)
    return 2*math.gamma(d/4)/4*tot

def wait(S, J):
    m, n = S.shape; d = m-1; P = np.eye(n)-S.T@S/n
    x, w = np.polynomial.legendre.leggauss(60); g = []
    for j in range(m-1):
        res = 0.
        for t, ww in zip((x+1)*math.pi/4, w*math.pi/4):
            z = S[-1]*np.cos(t)+1j*S[j]*np.sin(t)
            K = P*np.real(np.outer(z.conj(), z)); e = np.sort(np.linalg.eigvalsh(K))   # two zero eigenvalues: rotation and arc
            res += ww*math.sqrt(np.prod(e[2:]))
        g.append((2*math.pi)**((n-2)/2)/(res*math.sqrt(n)))
    return (2*math.pi)**((n-m)/2)*n**(d/2)*J/(2*sum(g))

M4 = 6*math.gamma(1/3)**6/(2**(14/3)*math.pi)
J = integral(b16, 32)
print(f"sixteen oscillators, five patterns: integral {J:.8f}, Watson {M4/8:.8f}, wait {wait(b16, J):.7f}, closed form {math.gamma(1/3)**6/(2**(19/6)*math.pi**2.5):.7f}")
b8 = np.array([c for c in it.product((1, -1), repeat=4) if c[0] == 1]).T; J3 = math.gamma(1/4)**3/2/4**.75
print(f"eight oscillators, four patterns: wait {wait(b8, J3):.6f}, closed form {math.sqrt(2)*math.gamma(1/4)**3/24:.6f}")
J = integral(five, 32)
print(f"twelve oscillators, five patterns: integral {J:.8f}, wait {wait(five, J):.8f}, formula {8*math.sqrt(15)/9*(2*math.pi)**-1.5*J:.8f}")
J = integral(six, 22)
print(f"twelve oscillators, six patterns: integral {J:.8f}, wait {wait(six, J):.8f}, formula {J/5/math.pi:.8f}")
