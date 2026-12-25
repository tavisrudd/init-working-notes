"""Smallest oscillation of a nonconstant integer count for sample sizes m = 2 to 7, M = m+1.

Claim for (M,j), 2 <= j <= M-1: for every nonzero integer array d, indexed by the vectors a >= 1 of length j and sum M,
    max over the simplex of |sum_a (M!/prod a_i!) d_a t^a|  >  c = M!/M^M.
Check:  python3 small_samples.py check FILE...     exact rational arithmetic, no search and no solver, standard library only
Search: python3 small_samples.py build M FILE      made the files; floating-point linear programs (numpy, scipy) choose the weights

Certificate: for each j a tree of boxes. The root boxes are d_1=...=d_(i-1)=0, d_i>=1 (d and -d are equivalent), all |d_a| <= B,
B = floor(c*K), K = sum_s binom(M,s)s^M/M! (the extraction lemma). A leaf has integer weights w at points b (integer vectors, t = b/|b|):
if the smallest value over the box of sum_b w_b P(b/|b|) is > c*sum|w_b|, no d in the box has |P| <= c. Inner nodes split one entry.
"""
import json, sys
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, floor

def arrays(M, j):
    return [tuple(y - x for x, y in zip((0,) + s, s + (M,))) for s in combinations(range(1, M), j - 1)]

def multi(M, a):
    r = factorial(M)
    for x in a: r //= factorial(x)
    return r

def const(M):
    c = F(factorial(M), M ** M)
    return c, floor(c * F(sum(comb(M, s) * s ** M for s in range(M + 1)), factorial(M)))

def row(M, A, b):
    s = sum(b); out = []
    for a in A:
        v = multi(M, a)
        for x, y in zip(b, a): v *= x ** y
        out.append(F(v, s ** M))
    return out

def roots(n, B):
    for i in range(n):
        yield [[0, 0]] * i + [[1, B]] + [[-B, B]] * (n - i - 1)

def check_node(M, A, c, box, node):
    if 'w' in node:
        r = [F(0)] * len(A); tot = 0
        for b, w in node['w']:
            assert len(b) == len(A[0]) and min(b) >= 0 and sum(b) > 0
            tot += abs(w)
            for i, v in enumerate(row(M, A, b)): r[i] += w * v
        low = sum(min(x * lo, x * hi) for x, (lo, hi) in zip(r, box))
        assert low > c * tot, 'leaf fails'
        return 1
    i, k = node['i'], node['k']; lo, hi = box[i]
    assert lo <= k < hi
    L = [list(x) for x in box]; L[i] = [lo, k]
    R = [list(x) for x in box]; R[i] = [k + 1, hi]
    return check_node(M, A, c, L, node['l']) + check_node(M, A, c, R, node['r'])

def check(path):
    data = json.load(open(path)); M = data['M']; c, B = const(M)
    assert sorted(map(int, data['trees'])) == list(range(2, M))
    for j in range(2, M):
        A = arrays(M, j); T = data['trees'][str(j)]; R = list(roots(len(A), B))
        assert len(T) == len(R)
        n = sum(check_node(M, A, c, b, t) for b, t in zip(R, T))
        print(f'M={M} j={j}: {len(A)} entries, box {B}, {n} leaves, all d with |P| <= {c} excluded')

def build(M, path):
    import numpy as np
    from scipy.optimize import linprog
    c, B = const(M); cf = float(c); out = {}
    for j in range(2, M):
        A = arrays(M, j); q = {2: 60, 3: 24, 4: 16}.get(j, 12)
        pts = [b for b in arrays(q, j)] + [b for s in range(j, 2 * M) for b in arrays(s, j)]
        G = np.array([[float(x) for x in row(M, A, b)] for b in pts]); n = len(A); g = len(pts)
        # minimise z with -z <= P(t) <= z over the box
        Aub = np.block([[G, -np.ones((g, 1))], [-G, -np.ones((g, 1))]])
        count = [0]
        def solve(box, depth=0):
            count[0] += 1
            if count[0] > 20000: raise SystemExit('too many nodes')
            r = linprog([0] * n + [1], A_ub=Aub, b_ub=np.zeros(2 * g), bounds=[tuple(x) for x in box] + [(0, None)], method='highs')
            if r.fun > cf * 1.0005:
                y = -r.ineqlin.marginals
                w = y[g:] - y[:g]          # sum w P >= z*sum|w| at the optimum
                w = np.rint(w / np.abs(w).max() * 10 ** 7).astype(int)
                node = {'w': [[list(map(int, pts[i])), int(w[i])] for i in range(g) if w[i]]}
                try:
                    check_node(M, A, c, box, node); return node
                except AssertionError: pass
                node['w'] = [[b, -x] for b, x in node['w']]
                check_node(M, A, c, box, node); return node
            x = r.x[:n]; fr = np.abs(x - np.rint(x))
            if fr.max() < 1e-7:
                raise SystemExit(f'M={M} j={j}: integer array with grid maximum {r.fun:.6f} <= {cf:.6f}: ' + str({a: int(v) for a, v in zip(A, np.rint(x)) if round(v)}))
            i = int(fr.argmax()); k = int(np.floor(x[i]))
            L = [list(v) for v in box]; L[i] = [box[i][0], k]
            R = [list(v) for v in box]; R[i] = [k + 1, box[i][1]]
            return {'i': i, 'k': k, 'l': solve(L), 'r': solve(R)}
        out[str(j)] = [solve(b) for b in roots(n, B)]
        print(M, j, 'nodes', count[0], flush=True)
    json.dump({'M': M, 'trees': out}, open(path, 'w'), separators=(',', ':'))

if __name__ == '__main__':
    if sys.argv[1] == 'build': build(int(sys.argv[2]), sys.argv[3])
    else: [check(p) for p in sys.argv[2:]]
