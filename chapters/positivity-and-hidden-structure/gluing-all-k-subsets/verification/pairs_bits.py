#!/usr/bin/env python3
"""The largest price of all pairs of n bits, n = 3 to 9.
Data: a sign s_ij for each pair of n fair bits x_i = 1 or -1, with x_i x_j = s_ij surely. Up to flips and permutations of the bits these
are the switching classes of signed complete graphs. pairs_bits.json has for each class a signed joint law with rational masses, and for the
classes with the largest price also a dual function.
  python3 -B pairs_bits.py check   exact, standard library only: the signed laws bound the price of every class from above, and the dual
                                   function gives equality for the largest. That the lists of classes are complete is checked by classes.py.
  uv run --with scipy python3 pairs_bits.py make 9   writes pairs_bits.json; floating point is used only to find the certificates.
"""
import itertools, json, sys
from fractions import Fraction as F
# the numbers of switching classes, OEIS A002854; classes.py computes them
COUNT = {3: 2, 4: 3, 5: 7, 6: 16, 7: 54, 8: 243, 9: 2038}

def pts(n): return [(1, *x) for x in itertools.product((1, -1), repeat=n - 1)]
def edges(n): return list(itertools.combinations(range(n), 2))

def make(N):
    import numpy as np
    from scipy.optimize import linprog
    def same(n, A, B):                       # is the signed graph B a relabelled and flipped A? depth-first search over vertex maps
        def go(m, f):
            i = len(m)
            if i == n: return True
            for v in range(n):
                if v in m: continue
                e = 1 if i == 0 else A[0][i] * B[m[0]][v]
                if all(A[j][i] == f[j] * e * B[m[j]][v] for j in range(1, i)) and go(m + [v], f + [e]): return True
            return False
        return go([], [])
    def rat(vs, ok):                         # smallest denominators for which the exact test holds
        for q in (100, 2000, 20000, 200000, 2000000):
            w = [F(v).limit_denominator(q) for v in vs]
            if ok(w): return w
        raise SystemExit('no rational solution recognised')
    classes = {2: [frozenset()]}; out = {}
    for n in range(3, N + 1):
        seen = {}; new = []
        for c in classes[n - 1]:
            for bits in itertools.product((0, 1), repeat=n - 2):
                neg = frozenset(c | {(i + 1, n - 1) for i, b in enumerate(bits) if b})
                A = np.array([[0 if i == j else (-1 if (min(i, j), max(i, j)) in neg else 1) for j in range(n)] for i in range(n)])
                key = (tuple(sorted(np.diag(A @ A @ A))), tuple(np.sort(np.abs(A @ A), axis=None)), np.trace(A @ A @ A @ A @ A)); L = A.tolist()
                if any(same(n, o, L) for o in seen.get(key, [])): continue
                seen.setdefault(key, []).append(L); new.append(neg)
        classes[n] = new; assert len(new) == COUNT[n], len(new)
        X = pts(n); E = edges(n); D = np.array([[x[i] * x[j] for x in X] for i, j in E] + [[1] * len(X)], float); rec = []; tops = []
        for neg in new:
            b = np.array([-1 if e in neg else 1 for e in E] + [1], float)
            r = linprog(np.r_[np.zeros(len(X)), np.ones(len(X))], A_eq=np.hstack([D, -D]), b_eq=b, method='highs-ds')
            B = [int(v) for v in b]; rows = [[int(v) for v in row] for row in D]
            m = rat([u - v for u, v in zip(r.x[:len(X)], r.x[len(X):])], lambda w: all(sum(c * a for c, a in zip(w, row) if c) == t for row, t in zip(rows, B)))
            rec.append(dict(neg=[list(e) for e in sorted(neg)], law={str(i): str(v) for i, v in enumerate(m) if v})); val = -sum(v for v in m if v < 0)
            if val >= max([F(0)] + [t[0] for t in tops]):
                tops = [t for t in tops if t[0] == val] + [(val, rec[-1], list(r.eqlin.marginals), rows, B)]
        for val, record, z, rows, B in tops:         # dual function, only for the classes with the largest price
            record['dual'] = [str(v) for v in rat(z, lambda w: sum(c * t for c, t in zip(w, B)) == val and all(-1 <= sum(c * row[x] for c, row in zip(w, rows)) <= 0 for x in range(len(X))))]
        out[n] = rec; print(n, len(new), flush=True)
    json.dump(out, open('pairs_bits.json', 'w'), separators=(',', ':'))

def check():
    for n, rec in sorted((int(k), v) for k, v in json.load(open('pairs_bits.json')).items()):
        X = pts(n); E = edges(n); best = []; assert len(rec) == COUNT[n]
        for r in rec:
            neg = {tuple(e) for e in r['neg']}; b = [-1 if e in neg else 1 for e in E]; law = {int(i): F(v) for i, v in r['law'].items()}
            assert sum(law.values()) == 1
            for (i, j), s in zip(E, b): assert sum(v * X[t][i] * X[t][j] for t, v in law.items()) == s
            N = -sum(v for v in law.values() if v < 0); best.append((N, len(neg), sorted(neg), r.get('dual')))
        best.sort(key=lambda t: (-t[0], t[1])); top = best[0][0]; first = [t for t in best if t[0] == top]
        for N, _, neg, dual in first:                # the lower bound: a function with values in [-1,0] and the value N on the data
            z = [F(v) for v in dual]; assert sum(c * (-1 if e in neg else 1) for c, e in zip(z, E)) + z[-1] == N
            assert all(-1 <= sum(c * x[i] * x[j] for c, (i, j) in zip(z, E)) + z[-1] <= 0 for x in X)
        print(f'n={n}: classes {len(rec)}, largest price {top} = {float(top):.4f}, reached by {len(first)} class(es)')

make(int(sys.argv[2])) if sys.argv[1] == 'make' else check()
