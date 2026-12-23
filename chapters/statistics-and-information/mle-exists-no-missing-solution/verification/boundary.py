"""Exact Singular counts for the boundary statements of ml-degree-existence.

 sep   : separated binary designs with generic totals N, against the face formula
           count = | sum_{faces F of the separating cone} Eu(F) chi(U_F) |
         (Bradley-Terry chains, where Eu = 1, and doses 0..k-1 with all s=0, where the vertex has
          Eu = 2-(k-1), the cone over a rational normal curve of degree k-1)
 unit  : the same separation pattern with all N=1, to show that special totals lose more
 luce  : 3-item Luce choice with menus 12,13,23,123: positive data on and off the wall w3=N123+N12
 plane : log-linear model with partition function 1+2y+y^2+c x+x^2: positive data on and off u0=u2,
         where u0 = total count of 1,y,y^2 and u2 = count of x^2
Each line prints: tag, predicted value, dimension and count (with multiplicity) in the complement U.
Counts are made over Q (exact) and again modulo 32003.
Replay: python3 boundary.py > OUT.sing; nix shell nixpkgs#singular --command Singular -q OUT.sing
"""
from itertools import combinations
from math import comb
import random

random.seed(7)


def fubini(n):
    return 1 if n == 0 else sum(comb(n, k) * fubini(n - k) for k in range(1, n + 1))


def merged(sizes):
    """|sum over consecutive mergings of prod (-1)^{b-1} F(b-1)|"""
    def go(i):
        if i == len(sizes):
            return 1
        tot, b = 0, 0
        for j in range(i, len(sizes)):
            b += sizes[j]
            tot += (-1) ** (b - 1) * fubini(b - 1) * go(j + 1)
        return tot
    return abs(go(0))


def job(tag, ring_vars, nums, units, char):
    out = ["ring R=%d,(%s),dp; int k; list L=%s; ideal Q=std(ideal(%s));" %
           (char, ",".join(ring_vars), ",".join(units), ",".join(nums)),
           "for(k=1;k<=size(L);k++){Q=sat(Q,ideal(L[k]));} Q=std(Q);",
           'print("%s dim "+string(dim(Q))+" count "+string(vdim(Q)));' % tag, "kill R;"]
    return "\n".join(out)


def bt(tag, sizes, generic, char):
    n = sum(sizes)
    comp = [c for c, s in enumerate(sizes) for _ in range(s)]
    y = ["y%d" % i for i in range(n - 1)] + ["1"]
    N, W = {}, {}
    for i, j in combinations(range(n), 2):
        if comp[i] == comp[j]:
            a, b = (random.randint(1, 300), random.randint(1, 300)) if generic else (1, 1)
        else:
            a, b = (random.randint(1, 300) if generic else 1), 0
        W[i, j], W[j, i] = a, b
        N[i, j] = N[j, i] = a + b
    f = lambda i, j: "(%s+%s)" % (y[min(i, j)], y[max(i, j)])
    nums = []
    for i in range(n - 1):
        o = [j for j in range(n) if j != i]
        nums.append("+".join("(%d*%s-%d*%s)*%s" % (W[i, j], y[j], W[j, i], y[i],
                    "*".join(f(i, l) for l in o if l != j) or "1") for j in o))
    units = y[:-1] + [f(i, j) for i, j in combinations(range(n), 2)]
    return job("%s sizes=%s face-formula=%d" % (tag, "".join(map(str, sizes)), merged(sizes)), y[:-1], nums, units, char)


def logcrit(tag, vars_, mono, polys, char):
    """critical points of prod x_i^{mono_i} / prod P_j^{N_j}; polys = [(expr, N, [d expr/dx_i])]"""
    nums = []
    for i, x in enumerate(vars_):
        alls = "*".join("(%s)" % p for p, _, _ in polys)
        terms = ["%d*%s" % (mono[i], alls)]
        for j, (p, n, dp) in enumerate(polys):
            rest = "*".join("(%s)" % q for l, (q, _, _) in enumerate(polys) if l != j) or "1"
            terms.append("(-%d)*%s*(%s)*%s" % (n, x, dp[i], rest))
        nums.append("+".join(terms))
    return job(tag, vars_, nums, vars_ + ["(%s)" % p for p, _, _ in polys], char)


print('LIB "elim.lib";')
for char in (0, 32003):
    for sizes in ((1, 1), (2, 1), (1, 1, 1), (3, 1), (2, 2), (1, 2, 1), (2, 1, 1), (1, 1, 1, 1)):
        print(bt("sep", sizes, True, char))
        if 1 in sizes:
            print(bt("unit", sizes, False, char))
    # doses 0..k-1, all responses zero: critical points of prod (1+a s^x)^{-N_x}
    for k, chi in ((3, 3), (4, 7), (5, 13)):
        P = [("1+a*s^%d" % x, random.randint(1, 300), ["s^%d" % x, "%d*a*s^%d" % (x, x - 1) if x else "0"]) for x in range(k)]
        print(logcrit("sep doses0-%d face-formula=%d" % (k - 1, abs(chi - 2 + 2 - (k - 1))), ["a", "s"], (0, 0), P, char))
    # Luce choice, y3=1. wins w1,w2,w3; N12,N13,N23,N123
    for n12, n13, n23, n123, w3 in ((3, 11, 13, 5, 8), (3, 11, 13, 5, 9), (2, 7, 9, 4, 6), (2, 7, 9, 4, 5), (2, 3, 3, 3, 5)):
        tot = n12 + n13 + n23 + n123
        w1 = (tot - w3) // 2 + (tot != 11); w2 = tot - w3 - w1
        P = [("a+b", n12, ["1", "1"]), ("a+1", n13, ["1", "0"]), ("b+1", n23, ["0", "1"]), ("a+b+1", n123, ["1", "1"])]
        print(logcrit("luce wins=%d,%d,%d on-wall=%d" % (w1, w2, w3, w3 == n12 + n123), ["a", "b"], (w1, w2), P, char))
    # one polynomial 1+2y+y^2+3x+x^2, counts u of (1,y,y^2,x,x^2)
    for u in ((2, 3, 4, 5, 9), (2, 3, 4, 5, 8), (5, 1, 7, 2, 13), (5, 1, 7, 2, 11)):
        P = [("1+2*y+y^2+3*x+x^2", sum(u), ["3+2*x", "2+2*y"])]
        print(logcrit("plane on-wall=%d" % (u[4] == u[0] + u[1] + u[2]), ["x", "y"], (u[3] + 2 * u[4], u[1] + 2 * u[2]), P, char))
print("quit;")
