"""Reproduces the tables of the section on finite sample sizes from the stored runs.

one_surplus_cluster.txt holds the values of J printed by one_surplus_cluster.py, one line for each run and size:
  J MODE RHO SEED LOG10N : values of J, one for each data set
  M wide RHO SEED LOG10N : medians over the data sets for the means -3, -2.5, ..., 3 of the wide component
Slopes are differences of medians divided by differences of log n. In brackets: a standard error from the interquartile
range. "expansion" is the slope of the heuristic
  J = L/rho - |mean| sqrt(2L)/rho + ((1-1/rho)/2) log L   (last term for rho > 2 only),   L = log n,
which contains no fitted constant.
Standard library only.
"""
from math import log, sqrt
from statistics import median, quantiles

TEN = log(10)
runs, means = {}, {}
for line in open('one_surplus_cluster.txt'):
    head, values = line.split(':')
    kind, mode, rho, seed, size = head.split()
    (runs if kind == 'J' else means)[mode, rho, int(seed), int(size)] = [float(v) for v in values.split()]


def centre(values):
    q = quantiles(values, n=4, method='inclusive')
    return median(values), 1.2533*(q[2] - q[0])/1.349/sqrt(len(values))


def slope(mode, rho, seeds, low, high):
    (m0, s0), (m1, s1) = (centre([v for s in seeds for v in runs[mode, rho, s, size]]) for size in (low, high))
    step = (high - low)*TEN
    return f'{(m1 - m0)/step:.3f} ({sqrt(s0**2 + s1**2)/step:.3f})'


def heuristic(rho, mean, low, high):
    def j(L):
        return L/rho - mean*sqrt(2*L)/rho + ((1 - 1/rho)/2*log(L) if rho > 2 else 0)
    return f'{(j(high*TEN) - j(low*TEN))/((high - low)*TEN):.3f}'


print('merging, limit 0.500, n = 10^3 .. 10^18, 40 data sets for each seed and size')
for seeds in ((1,), (2,), (3,), (1, 2, 3)):
    print(f'  seeds {seeds}: slope {slope("narrow", "1", seeds, 3, 18)}, from 10^12 on {slope("narrow", "1", seeds, 12, 18)}')
print('second type of variance rho, mean uniform on [-3,3], n = 10^3 .. 10^24, 200 data sets for each seed and size')
for rho in ('1.5', '2', '4', '8'):
    r = float(rho)
    fit = f', expansion {heuristic(r, 1.5, 3, 24)}, from 10^15 on {heuristic(r, 1.5, 15, 24)}' if r >= 2 else ''
    print(f'  rho {rho}, limit {1/max(2, r):.3f}{fit}')
    for seeds in ((1,), (2,), (1, 2)):
        print(f'    seeds {seeds}: slope {slope("wide", rho, seeds, 3, 24)}, from 10^15 on {slope("wide", rho, seeds, 15, 24)}')
    for name, mean, columns in (('mean 0', 0, (6,)), ('mean -3 or 3', 3, (0, 12))):
        values = []
        for seed in (1, 2):
            a, b = means['wide', rho, seed, 3], means['wide', rho, seed, 24]
            values.append(sum(b[c] - a[c] for c in columns)/len(columns)/(21*TEN))
        fit = f', expansion {heuristic(r, mean, 3, 24)}' if r >= 2 else ''
        print(f'    {name}: slopes {values[0]:.3f}, {values[1]:.3f}{fit}')
