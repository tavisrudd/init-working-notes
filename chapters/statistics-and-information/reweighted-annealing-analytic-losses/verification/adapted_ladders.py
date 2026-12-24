"""Second moments of annealing weights for unequal ladders and unequal run times (floating point, no error bounds).

Same chains as annealing_weights.py: finite volumes on graded cells of [0, pi] with reflecting ends, reversible for the cell masses
of mu_t, four backward Euler steps for the run at each level.  Here K = sin(x)^k is added, the levels are arbitrary and each level
has its own run time.  EW2 = E[Wbar_J^2] by the recursion zeta <- P(g zeta), exact start at level 1.
time = sum of n_j tau_j over j >= 1, the physical time.
Ladders: G equal ratios, J = ceil(L^2);  A  n_{j+1} = min(n, n_j (1 + 1/L + (n_j/n)^(alpha/2))).
Run times: 1, or n_j^(-2/k).  The models B(eta) have zeros of orders 8 and 2, so k = 8 there.
Part 1: run time 1, EW2 and time/n.  Part 2: run times n_j^(-2/k), EW2 and time/n^(1-2/k), or time/L^2 if k = 2.
Part 3: the run times of part 2 for sin^4 multiplied by s < 1; the second moment must grow.
Part 4: run time 1, equal ratios except one step by the factor R.
"""
import numpy as np
from annealing_weights import Model


class Power(Model):
    def __init__(self, k, m=600):
        super().__init__(None, m)
        self.K = self.K**(k // 2)


def geometric(n):
    L = np.log(n); J = int(np.ceil(L * L)); return n**(np.arange(J + 1) / J)


def adapted(n, a):
    L = np.log(n); t = [1.]
    while t[-1] < n: t.append(min(n, t[-1] * (1 + 1 / L + (t[-1] / n)**(a / 2))))
    return np.array(t)


def second(M, t, tau):
    a = M.mu(t[0]); z = np.ones(len(a))
    for j in range(len(t) - 1):
        b = M.mu(t[j + 1]); z = M.P(t[j + 1], tau[j + 1], b / a * z); a = b
    return (a * z).sum(), (t[1:] * tau[1:]).sum()


if __name__ == '__main__':
    ns = [10.**e for e in (2, 4, 6, 8, 10)]
    models = [('sin^2', Power(2), 2), ('sin^4', Power(4), 4), ('sin^8', Power(8), 8), ('B(2)', Model(2.), 8), ('B(3.5)', Model(3.5), 8)]
    print('1. run time 1 at every level: equal ratios (G) against the adapted ladder (A, alpha = 1)')
    print('model    n      J_G   EW2_G  time_G/n    J_A   EW2_A  time_A/n')
    for name, M, k in models:
        for n in ns:
            g, a = geometric(n), adapted(n, 1.); eg, sg = second(M, g, 1 + 0 * g); ea, sa = second(M, a, 1 + 0 * a)
            print(f'{name:7s} {n:.0e} {len(g)-1:5d} {eg:7.3f} {sg/n:8.2f} {len(a)-1:6d} {ea:7.3f} {sa/n:8.2f}')
    print('2. run time n_j^(-2/k); adapted ladder with alpha = 1 - 2/k, equal ratios if k = 2')
    print('model    n        J     EW2        time   time/scale   (scale n^(1-2/k), or L^2 if k = 2)')
    for name, M, k in models:
        for n in ns:
            a = 1 - 2 / k; t = geometric(n) if k == 2 else adapted(n, a); e, s = second(M, t, t**(-2 / k))
            print(f'{name:7s} {n:.0e} {len(t)-1:5d} {e:7.3f} {s:11.4g} {s/(np.log(n)**2 if k == 2 else n**a):8.3f}')
    print('3. sin^4 with the run times of part 2 multiplied by s; time/n^(1/2), EW2')
    for n in (1e4, 1e8):
        for s in (1, .3, .1, .03, .01, .003):
            t = adapted(n, .5); e, T = second(Power(4), t, s * t**-.5); print(f'{n:.0e} s={s:<6g} {T/n**.5:8.4f} {e:10.3f}')
    print('4. sin^2, run time 1, equal ratios except one step by the factor R in the middle')
    for R in (4., 100.):
        for n in ns[1:]:
            g = geometric(n); m = np.sqrt(n / R); t = np.concatenate([g[g < m], [m, m * R], g[g > m * R]])
            print(f'R={R:<5g} {n:.0e} {second(Power(2), t, 1 + 0 * t)[0]:8.3f}')
