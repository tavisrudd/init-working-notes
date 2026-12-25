"""Check the certificates of windows/: complete lists of the integer sequences k_0 = k_1 = 1, k_2, ... other than 1,1,1,...
that pass on POINTS points for the sample size M (Section "Two labels" of the chapter).
Usage: check_windows.py FILE...      FILE = certificates/one-M-POINTS.txt or .txt.xz

A certificate has one line "roots;roots" per node of the search tree, in depth-first order. The node k_0..k_(i-1) has two
lists of i distinct integers. The checker rebuilds the tree: it evaluates p(d) = prod (d-r) at every grid point d = 0..N,
N = POINTS - M, checks p >= 0 for the first list and p <= 0 for the second, computes the coefficients of p in the basis
C(d,l) by differences of its values, and derives from sum_l coeff_l k_l C(POINTS, M+l) >= 0 (<= 0) the exact window for k_i.
All integers of the window are followed. Branch 1,1,1,... is cut at index M+1 (Lemma "First difference"). The number of
lines must match the tree exactly. Standard library, exact integers; shares no code with the search."""
import sys, lzma, re
from math import comb
from functools import lru_cache
sys.setrecursionlimit(10000)

def check(path):
    m, pts = map(int, re.search(r'one-(\d+)-(\d+)', path).groups())
    N = pts - m
    lines = iter((lzma.open(path, 'rt') if path.endswith('.xz') else open(path)).read().split())
    W = [comb(pts, m + l) for l in range(N + 1)]

    @lru_cache(maxsize=None)
    def coeffs(roots, sign):
        i = len(roots)
        assert len(set(roots)) == i
        v = []
        for d in range(N + 1):
            x = 1
            for r in roots: x *= d - r
            assert sign * x >= 0, ('sign', roots, d)
            v.append(x)
        assert i <= N
        v = v[:i + 1]; c = []
        while v:
            c.append(v[0]); v = [b - a for a, b in zip(v, v[1:])]
        return tuple(c)

    found = []; nodes = 0
    def go(k):
        nonlocal nodes
        i = len(k)
        if i == N + 1:
            if all(sum((-1) ** (l - j) * comb(l, j) * k[l] * W[l] for l in range(j, N + 1)) >= 0 for j in range(N + 1)):
                found.append(k)
            return
        if i == m + 2 and set(k) == {1}: return
        nodes += 1
        lo, hi = (tuple(map(int, s.split(','))) for s in next(lines).split(';'))
        assert len(lo) == len(hi) == i
        c = coeffs(lo, 1); s = sum(c[l] * k[l] * W[l] for l in range(i)); a = -(s // (c[i] * W[i]))
        c = coeffs(hi, -1); s = sum(c[l] * k[l] * W[l] for l in range(i)); b = (-s) // (c[i] * W[i])
        for v in range(a, b + 1): go(k + (v,))
    go((1, 1))
    assert next(lines, None) is None, 'extra lines'
    print(f'ok m={m} points={pts} nodes={nodes} passing sequences other than 1,1,1,...:', len(found), [k[:8] for k in found])
    return found
if __name__ == '__main__':
    for f in sys.argv[1:]: check(f)
