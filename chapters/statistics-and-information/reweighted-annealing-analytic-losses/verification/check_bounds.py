"""Checks inequalities from the proofs on examples (floating point).  No proof uses this.

1. The four bounds for the adapted ladder: v_j <= 2 sigma, sum v_j x_j <= sigma (1 + 2/alpha), J <= 1 + 2 sqrt(3) L^2/sigma,
   sum n_j^alpha <= (2 + 4 sqrt(3)/(alpha sigma)) n^alpha.  In the program sigma is eta and alpha is a.
2. The reversed process for K = sin^k: its reversed marginals eta_j are propagated directly, from mu_n upwards in
   temperature.  Checks int K d eta_j <= <K> at level n_{j+1} and KL(Q|P) = sum_j int log g_j d eta_j <= log V, with V = E Wbar_J^2 from the forward recursion.
   Prints S_- log V / n^(1-2/k) for k >= 4 and S_- log V / L^2 for k = 2; the theorem bounds S_- from below.
   The run times are s n_j^(-2/k).
Exit status 1 if an inequality fails.
"""
import sys
import numpy as np
from adapted_ladders import Power, adapted, geometric, second

bad = 0
worst = np.zeros(4)
for a in (.1, .5, .75, 1.):
    for eta in (.05, .25, 1.):
        for L in (1., 3., 10., 25., 60.):
            for n0 in (1., 50.):
                n = n0 * np.exp(L); t = [n0]
                while t[-1] < n: t.append(min(n, t[-1] * (1 + eta / L + eta * (t[-1] / n)**(a / 2))))
                t = np.array(t); v = t[1:] / t[:-1] - 1; x = np.log(t[1:] / t[:-1])
                q = [v.max() / (2 * eta), (v * x).sum() / (eta * (1 + 2 / a)), (len(t) - 1) / (1 + 2 * 3**.5 * L * L / eta),
                     ((t[1:] / n)**a).sum() / (2 + 4 * 3**.5 / (a * eta))]
                worst = np.maximum(worst, q)
print('1. largest ratios of left to right side:', np.round(worst, 4)); bad += (worst > 1 + 1e-9).any()

print('2. k   n       s        V      exp(KL)   min margin of <K> - e_j (relative)   S_- log V / scale')
for k in (2, 4, 8):
    M = Power(k)
    for n in (1e4, 1e8):
        for s in (1., .1, .01):
            t = geometric(n) if k == 2 else adapted(n, 1 - 2 / k); tau = s * t**(-2 / k); J = len(t) - 1
            m = [M.mu(y) for y in t]; second_moment = second(M, t, tau)[0]
            e = m[J].copy(); kl = 0.; margin = np.inf
            for j in range(J - 1, -1, -1):          # e is eta_j
                kap, up = (e * M.K).sum(), (m[j + 1] * M.K).sum(); margin = min(margin, (up - kap) / up)
                r = np.where(m[j] > 0, m[j + 1] / np.where(m[j] > 0, m[j], 1), 1.); keep = e > 0
                kl += (e[keep] * np.log(r[keep])).sum()
                if j: e = m[j] * M.P(t[j], tau[j], e / m[j])
            S = (t[1:J] * tau[1:J]).sum(); scale = np.log(n)**2 if k == 2 else n**(1 - 2 / k)
            ok = margin > -1e-6 and np.exp(kl) <= second_moment * (1 + 1e-6); bad += not ok
            print(f'  {k:3d} {n:.0e} {s:5g} {second_moment:9.3f} {np.exp(kl):9.3f}   {margin:10.2e}   {S*np.log(second_moment)/scale:9.3f}  {"ok" if ok else "FAIL"}')
print('all inequalities hold' if not bad else 'FAILURE'); sys.exit(bool(bad))
