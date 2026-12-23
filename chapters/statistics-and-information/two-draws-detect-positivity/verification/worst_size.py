"""Maximise the exact worst size q*psi_j(q/2) + int_q^1 psi_j over 0 <= q <= 1.

psi_j(u) is the probability that a binomial variable with parameters m and u is
below j. Prints the nominal size, the worst size and the bound, in per cent.
"""
from math import comb


def tail(m, j, u):
    return sum(comb(m, i) * u**i * (1 - u)**(m - i) for i in range(j))


def integral_from(m, j, q):
    # The integral over [q, 1] of the binomial term i is a binomial tail with m + 1 trials, over m + 1.
    return sum(tail(m + 1, i + 1, q) for i in range(j)) / (m + 1)


def worst(m, j):
    value = lambda q: q * tail(m, j, q / 2) + integral_from(m, j, q)
    grid = max(range(2001), key=lambda i: value(i / 2000)) / 2000
    low, high = max(0, grid - 1 / 2000), min(1, grid + 1 / 2000)
    for _ in range(100):
        a, b = low + (high - low) / 3, high - (high - low) / 3
        low, high = (a, high) if value(a) < value(b) else (low, b)
    return value((low + high) / 2)


assert abs(worst(3, 2) - 539 / 1024) < 1e-12  # the case worked by hand in the chapter
for j in (2, 3, 5, 10):
    print(f'm=99 j={j}: nominal {j}, worst {100 * worst(99, j):.2f}, bound {2 * j - 1}')
