"""A second check of the two certificates, written separately from nested_halving.py. Standard library, exact arithmetic.
It shares with nested_halving.py only the two JSON files and the 27 x 24 matrix B, rebuilt here from its description.
All 3^10 labelled structures are tested, with no reduction by symmetry:
   c(G) + q s1(G) + s3(G) <= 5/21 (19/105), with s1, s3 computed from the definitions in the chapter, over all 120 namings.
Q >= 0 is tested by an LDL^T elimination of Q itself (27 x 27), not of R. Orbits are counted by Burnside.
Replay: python3 -B all_labelled_structures.py     (about five seconds)
"""
import json
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm
T = list(combinations(range(5), 3)); IX = {frozenset(t): i for i, t in enumerate(T)}
def rowspace_complement():
    # flags: digits of 9a+3b+c = who is marked in {x,y,u},{x,z,u},{y,z,u}: 0 first, 1 second, 2 the new point u
    f = [26, 18, 9*2+3+1, 9+3+1, 3+1]     # u beyond z; u with z; u between; u with y (x marked in xyu is digit 0, so 1 = y) ; u with x
    vs = []
    for w in ((1,0,0,0,0), (-2,1,1,0,0), (0,0,-2,1,1)):
        v = [F(0)]*27
        for a, b in zip(f, w): v[a] += b
        vs.append(v)
    M = vs; piv = []; r = 0
    for c in range(27):
        p = next((i for i in range(r, 3) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; k = M[r][c]; M[r] = [x/k for x in M[r]]
        for i in range(3):
            if i != r and M[i][c]: k = M[i][c]; M[i] = [x-k*y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(27) if c not in piv]
    return [[F(int(i == c)) if i not in piv else -M[piv.index(i)][c] for c in free] for i in range(27)]
def psd_rank(Q):
    M = [r[:] for r in Q]; n = len(M); rank = 0
    for a in range(n):
        assert M[a][a] >= 0
        if M[a][a] == 0:
            assert all(M[a][b] == 0 for b in range(a, n)); continue
        rank += 1
        for b in range(a+1, n):
            k = M[b][a]/M[a][a]
            if k: M[b] = [x-k*y for x, y in zip(M[b], M[a])]
    return rank
def clade_structure(cl):      # clades of a binary tree -> marked points
    return tuple(next(z for z in t if any(z not in c and set(t)-{z} <= c for c in cl)) for t in T)
def run(path, power, goal):
    z = json.load(open(path)); q = F(z["q"]); B = rowspace_complement(); k = len(B[0]); it = iter(z["R"])
    R = [[0]*k for _ in range(k)]
    for a in range(k):
        for b in range(a, k): R[a][b] = R[b][a] = F(next(it))
    assert next(it, None) is None
    BR = [[sum(x*R[i][j] for i, x in enumerate(r) if x) for j in range(k)] for r in B]
    Q = [[sum(x*y for x, y in zip(u, r) if y) for r in B] for u in BR]
    rank = psd_rank(Q); assert q > 0
    D = lcm(q.denominator, goal.denominator, *(x.denominator for r in Q for x in r)); q = int(q*D); Q = [[int(x*D) for x in r] for r in Q]
    pairs = [(S, [IX[frozenset(S+(w,))] for w in range(5) if w not in S], [w for w in range(5) if w not in S]) for S in combinations(range(5), 2)]
    roots = [(r, IX[frozenset((r,)+p)], IX[frozenset(set(range(5))-set(p))]) for r in range(5) for p in combinations([v for v in range(5) if v != r], 2)]
    nam = [(IX[frozenset(p[:3])], p, [[(IX[frozenset(e+(u,))], e) for e in ((p[0],p[1]),(p[0],p[2]),(p[1],p[2]))] for u in p[3:]]) for p in permutations(range(5))]
    top = None; eq = set()
    for d in product(*T):
        c = 0
        for S, I, W in pairs:
            l = sum(d[i] == w for i, w in zip(I, W)); c += l*(l-1)//2 if power == 2 else 3*(l == 3)
        s1 = sum((-2 if d[i] == r else 1)*(-2 if d[k] == r else 1) for r, i, k in roots)
        s3 = n = 0
        for i, p, fl in nam:
            if d[i] != p[2]: continue
            n += 1; L = []
            for g in fl:
                v = 0
                for i2, e in g: m = d[i2]; v = 3*v + (0 if m == e[0] else 1 if m == e[1] else 2)
                L.append(v)
            s3 += Q[L[0]][L[1]]
        assert n == 40
        val = 4*c*D + 4*q*s1 + 3*s3          # 120 D times the value
        if top is None or val > top: top, eq = val, set()
        if val == top: eq.add(d)
    trees = set()
    for g in permutations(range(5)):
        for sh in (((0,1),(0,1,2),(0,1,2,3)), ((0,1),(2,3),(0,1,2,3)), ((0,1),(0,1,2),(3,4))):
            trees.add(clade_structure([{g[i] for i in c} for c in sh]))
    print("moment", power, "| max", F(top, 120*D), "| goal", goal, "| rank of Q", rank, "| labelled structures with equality", len(eq), "= the binary trees on 5 leaves:", eq == trees)
    assert F(top, 120*D) == goal and eq == trees and len(trees) == 105
def burnside():
    tot = 0
    for g in permutations(range(5)):
        fix = 1; seen = set()
        for t in T:
            if t in seen: continue
            m = {v: v for v in t}; s = t
            while True:
                seen.add(s); m = {v: g[w] for v, w in m.items()}; s = tuple(sorted(g[v] for v in s))
                if s == t: break
            fix *= sum(v == w for v, w in m.items())
        tot += fix
    return tot // 120
if __name__ == "__main__":
    print("structures up to renaming", burnside())
    run("second-moment.json", 2, F(5, 21)); run("third-moment.json", 3, F(19, 105))
