"""Exact range of the edge function for K_{3,3}. Python standard library, integers only.

This evaluation is part of the proof of the lower bound 22/25 for K_{3,3}. The proof shows that F + 32/k takes, for every even k >= 4, no other
values than for k = 2, 4, ..., 18. The program finds the least and the greatest value of F + 32/k for these nine k, over all points.

The six variables lie in Z/4 x Z/k. F does not change if one element is added to all variables, so x_0 = 0. For fixed x_0, x_1, x_2 the function
is a sum of one function of each y_j, so the least and greatest values are found separately for each y_j. All values are multiplied by k.

Run: python3 -B check_k33.py     (a few seconds; the last line is 'failures 0')
"""
from fractions import Fraction


def scaled_a(t, k):
    return 0 if t == 0 else -8 * t + (4 * k if t % 2 == 1 else 0)


def scaled_c(t, k):
    return 0 if t == 0 else 16 * t - 8 * k - (8 * k if t % 2 == 0 else 0)


LABELS = {(1, 1): (1, 0), (1, 2): (2, 0), (2, 1): (0, -1), (2, 2): (3, 0)}
KIND = ('ACA', 'ACA', 'CDC')          # D stands for 4A


def term(i, j, s, t, k):
    """k times f_ij at the element (s, t) of Z/4 x Z/k."""
    if (s, t) == (0, 0):
        return 0
    kind = KIND[i][j]
    return 40 * k + (scaled_c(t, k) if kind == 'C' else scaled_a(t, k) * (4 if kind == 'D' else 1))


def extremes(k):
    group = [(s, t) for s in range(4) for t in range(k)]

    def row(i, j, x):
        a, b = LABELS.get((i, j), (0, 0))
        return [term(i, j, (s - x[0] - a) % 4, (t - x[1] - b) % k, k) for s, t in group]

    first = [row(0, j, (0, 0)) for j in range(3)]
    second = [[[p + q for p, q in zip(first[j], row(1, j, x))] for j in range(3)] for x in group]
    third = [[row(2, j, x) for j in range(3)] for x in group]
    low, high = None, None
    for u in second:
        for w in third:
            least = greatest = 0
            for j in range(3):
                values = [p + q for p, q in zip(u[j], w[j])]
                least += min(values)
                greatest += max(values)
            low = least if low is None else min(low, least)
            high = greatest if high is None else max(high, greatest)
    return Fraction(low + 32, k), Fraction(high + 32, k)


failures = 0
for k in range(2, 19, 2):
    low, high = extremes(k)
    ok = low >= 176 and high <= 376
    failures += not ok
    print(f"{'ok    ' if ok else 'FAIL  '}k = {k}: F + 32/k lies between {low} and {high}")
print(f'failures {failures}')
