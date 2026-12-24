"""Least number of states for one-pass summation of numbers on a grid, by exhaustive search.

Inputs are the multiples 0, 1/g, ..., 1 of 1/g, N of them, one at a time. A machine has a set of states for each time and may use a different
rule at each time. Its sum must be within delta at the end. Real inputs include these, so the least width found here is at most the least
width for real inputs. In units of 1/g, two sums that lead to one state may differ by at most L = floor(2 delta g), at every time.

A state is described by the interval from the least to the greatest sum that reaches it. A layer is a list of intervals. The next layer
has to contain every translate of every interval by 0, ..., g. Only translates that are maximal under inclusion matter. If a next layer
exists, one exists whose states take consecutive blocks of the maximal translates (in order of their left ends), so the search tries
all divisions into at most W blocks of length at most L. A layer is dropped if another one has an interval inside each of its intervals.

For each case the program prints the least width W, a machine with W states (one list of intervals for each time), and, for W-1 states,
the list of layers that remain at each time. No division into blocks is possible after the last of these lists. Standard library only.
  python3 least_width.py          search and print, about ten seconds
  python3 least_width.py --check  read runs/least_width.txt and verify it without a search
"""
import json, math, sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

CASES = [(2, 2, 4), (2, 4, 4), (2, 4, 8), (2, 8, 8), (3, 2, 4), (3, 4, 4), (3, 4, 6), (3, 8, 4), (4, 1, 4), (4, 2, 2), (4, 2, 4), (4, 4, 2),
         (4, 4, 4), (4, 8, 4), (5, 2, 2), (5, 4, 2), (5, 8, 4), (6, 1, 2), (6, 2, 2), (6, 4, 2), (7, 2, 2), (7, 4, 2)]   # N, q, g with delta = 1/q


def maximal(intervals):
    """The intervals not contained in another, by increasing left end."""
    out = []
    for a, b in sorted(set(intervals), key=lambda i: (i[0], -i[1])):
        if not out or b > out[-1][1]:
            out.append((a, b))
    return tuple(out)


def translates(layer, g):
    return maximal((a + x, b + x) for a, b in layer for x in range(g + 1))


def divisions(items, W, L):
    """All ways to cut the items into at most W consecutive blocks whose hulls have length at most L."""
    if not items:
        yield ()
    elif W:
        for k in range(1, len(items) + 1):
            if items[k - 1][1] - items[0][0] > L:
                break
            for rest in divisions(items[k:], W - 1, L):
                yield ((items[0][0], items[k - 1][1]),) + rest


def inside(fine, coarse):
    """Every interval of fine lies in an interval of coarse, so fine is at least as good."""
    return all(any(c <= a and b <= d for c, d in coarse) for a, b in fine)


def search(N, g, L, W):
    """Layers left at times 0, 1, ..., and the parent of each. Fewer than N+1 lists means that no machine exists."""
    layers, parent = [[((0, 0),)]], {}
    for t in range(1, N + 1):
        found = {}
        for old in layers[-1]:
            for new in divisions(translates(old, g), W, L):
                found.setdefault(maximal(new), old)
        kept = []
        for new in sorted(found, key=lambda f: (sum(b - a for a, b in f), f)):
            if not any(inside(k, new) for k in kept):
                kept.append(new)
        if not kept:
            break
        for k in kept:
            parent[t, k] = found[k]
        layers.append(kept)
    return layers, parent


def bounds(N, q):
    d = F(1, q)
    return F(N * (N - 1)) / (16 * d * (1 + 2 * d)), N * (math.ceil(N / (2 * d)) - 1) + 1


def run():
    for N, q, g in CASES:
        L, W = 2 * g // q, 1
        refuted = None
        while True:
            layers, parent = search(N, g, L, W)
            if len(layers) == N + 1:
                break
            refuted, W = layers, W + 1
        path = [layers[N][0]]
        for t in range(N, 0, -1):
            path.append(parent[t, path[-1]])
        low, up = bounds(N, q)
        print(json.dumps({'N': N, 'delta': f'1/{q}', 'g': g, 'lower_bound': str(low), 'least_width': W, 'counter': up,
                          'machine': path[::-1], 'layers_for_one_state_less': refuted}))


def counter_is_correct(N, q, g):
    """The counter of the chapter on every stream of grid inputs."""
    d = F(1, q)
    K = math.ceil(N / (2 * d))
    cell = [min(K * x // g, K - 1) for x in range(g + 1)]
    ends = {(0, 0)}                                     # (state, sum in units of 1/g)
    for _ in range(N):
        ends = {(m + cell[x], s + x) for m, s in ends for x in range(g + 1)}
    return max(m for m, _ in ends) <= N * (K - 1) and all(abs((m + F(N, 2)) / K - F(s, g)) <= d for m, s in ends)


def check():
    rows = [json.loads(line) for line in Path(__file__).with_name('runs').joinpath('least_width.txt').read_text().splitlines()]
    assert [(r['N'], int(r['delta'][2:]), r['g']) for r in rows] == CASES
    for r in rows:
        N, g, q, W = r['N'], r['g'], int(r['delta'][2:]), r['least_width']
        L = 2 * g // q
        low, up = bounds(N, q)
        assert str(low) == r['lower_bound'] and up == r['counter'] and low <= W <= up
        # the machine: every translate of a state lies in a state, and no interval is too long
        m = r['machine']
        assert len(m) == N + 1 and m[0] == [[0, 0]] and all(len(f) <= W and all(b - a <= L for a, b in f) for f in m)
        for old, new in zip(m, m[1:]):
            assert all(any(c <= a + x and b + x <= d for c, d in new) for a, b in old for x in range(g + 1))
        # one state less: every division of every listed layer is no better than a listed layer, and after the last list there is none
        if W > 1:
            lists = r['layers_for_one_state_less']
            assert lists[0] == [[[0, 0]]] and len(lists) <= N
            for t, layer_list in enumerate(lists):
                nxt = lists[t + 1] if t + 1 < len(lists) else []
                for old in layer_list:
                    for new in divisions(translates(old, g), W - 1, L):
                        assert any(inside(k, new) for k in nxt)
        assert counter_is_correct(N, q, g)
    print(f'{len(rows)} cases verified')


if __name__ == '__main__':
    check() if sys.argv[1:] == ['--check'] else run()
