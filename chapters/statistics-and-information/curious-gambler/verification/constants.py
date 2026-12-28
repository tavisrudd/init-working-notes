"""The numbers of the chapter that are not proved: theta_*, b_* and the comparison with all policies.

Floating point; no error bounds. Run:  uv run --with numpy --with scipy python constants.py
The output must equal constants.txt. See README.md for the meaning of each line.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gammaln
from scipy.stats import norm


def scaled_regret(b, delta):
    """(delta/2) E(1 - tau)^+ for the first time tau at which W_t - delta t = b."""
    t = (np.arange(4000) + 0.5) / 4000
    s = np.sqrt(t)
    hit = norm.cdf((-b - delta * t) / s) + np.exp(-2 * delta * b) * norm.cdf((-b + delta * t) / s)
    return delta / 2 * np.mean(hit)


def worst(b):
    return -minimize_scalar(lambda d: -scaled_regret(b, d), bounds=(0.01, 20), method="bounded").fun


def bankroll(N, m):
    """Worst expected regret in N rounds of the bankroll m, from P(tau = t) = (m/t) P(S_t = m)."""
    t = np.arange(m, N, 2)
    up = (t + m) / 2
    comb = np.log(m / t) + gammaln(t + 1) - gammaln(up + 1) - gammaln(t - up + 1)

    def regret(x):  # success probability 1/2 + x
        return x * (np.exp(comb + up * np.log(0.5 - x) + (t - up) * np.log(0.5 + x)) @ (N - t))
    best = minimize_scalar(lambda x: -regret(x), bounds=(1e-4 / N**0.5, 5 / N**0.5), method="bounded",
                           options=dict(xatol=1e-7))
    return max(m / 2, -best.fun)


def two_point(N, bad, good, w):
    """Least expected regret, averaged over 1/2 + good (weight w) and 1/2 - bad (weight 1 - w).

    Backward induction over all rules; since the known coin teaches nothing, rules that stop suffice.
    """
    def ratio(n, h, x):  # likelihood ratio to the fair coin
        return np.exp(h * np.log(1 + 2 * x) + (n - h) * np.log(1 - 2 * x))
    value = np.zeros(N + 1)
    for n in range(N - 1, -1, -1):
        h = np.arange(n + 1)
        g, b = w * ratio(n, h, good), (1 - w) * ratio(n, h, -bad)
        value = np.minimum(g * good * (N - n), b * bad + (value[1:] + value[:-1]) / 2)
    return value[0]


gamma = np.euler_gamma
theta = brentq(lambda t: np.log(t) - (2 * gamma - 1) * np.log(1 - t), 0.6, 0.95)
print(f"theta_* = {theta:.5f}")
b = brentq(lambda b: b / 2 - worst(b), 0.1, 1)
print(f"b_* = {b:.4f}, b_*/2 = {b / 2:.4f}")
for N, m in ((1600, 15), (6400, 30)):
    s = N**0.5
    upper, lower = bankroll(N, m) / s, two_point(N, 1.259 / s, 0.828 / s, 0.398) / s
    print(f"N = {N}: bankroll m = {m} has {upper:.5f} sqrt(N); two-coin lower bound rounds to {lower:.5f} sqrt(N); "
          f"ratio {upper / lower:.4f}")
