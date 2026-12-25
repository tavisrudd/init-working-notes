r"""Exact checks for the chapter "When Signs of Direct Effects Guarantee Faithfulness".  Python standard library, integer and rational arithmetic.

  python3 -I signs.py                 all checks, about 15 seconds; the output must equal signs.txt
  python3 -I signs.py --check FILE    tests every certificate printed in FILE again, by a different route, in about a second

Gaussian part.  All directed acyclic graphs on 3, 4 and 5 labelled vertices with edges a -> b only for a < b, and all sign patterns up to
changing the signs of variables.  Unit noises.  The numerator of a partial covariance is an integer polynomial in the coefficients.  Two certificates are used:
  one sign:   on the orthant every monomial of the numerator has the same sign, so the partial covariance has a strict sign there;
  two signs:  two integer points of the orthant at which the numerator has opposite signs.
Checked for each sign class:
  (order)      every d-connected statement (i,j|K) for which each cycle among the ancestors of i, j, K has kappa > |K| has one sign,
               and if there is a cycle, some statement with |K| = min kappa has two signs;
  (adjacency)  if every cycle alternates and has pi = (-1)^(k-1), each statement on adjacent vertices has one sign; otherwise one of them has two signs.
The same two tests are made for the alternating 6-cycle, where kappa is 1 or 2.  For at most 4 vertices the two points are printed.
"d-connected" is tested by the numerator not being the zero polynomial.

Binary part.  For each number k <= 4 of colliders and each product pi that allows it, an explicit monotone binary model on the triangle or on the
alternating cycle of length 2k with a hidden independence.  The joint law is computed exactly and the independence is tested for every value of X_K.
"""
import itertools as I
import random
import sys
from fractions import Fraction as F

B = 5  # bits for each exponent in a packed monomial


def kappa(k, pi):
    return k - 1 if pi == (-1) ** k else (k - 2 if k >= 2 else 1)


def cycles(n, E):
    """simple cycles of the skeleton: (vertices, edge numbers, colliders, alternating)"""
    ix = {}
    for t, (a, b) in enumerate(E):
        ix[a, b] = ix[b, a] = t
    out = []
    for r in range(3, n + 1):
        for c in I.combinations(range(n), r):
            for p in I.permutations(c[1:]):
                if p[0] > p[-1]:
                    continue
                w = (c[0],) + p
                e = [ix.get((w[t], w[(t + 1) % r])) for t in range(r)]
                if None not in e:
                    k = sum(E[e[t - 1]][1] == w[t] == E[e[t]][1] for t in range(r))
                    out.append((set(c), e, k, 2 * k == r))
    return out


def add(p, q, s=1):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + s * c
        if not r[m]:
            del r[m]
    return r


def mul(p, q):
    r = {}
    for m, c in p.items():
        for l, d in q.items():
            r[m + l] = r.get(m + l, 0) + c * d
    return {m: c for m, c in r.items() if c}


def det(M):
    if not M:
        return {0: 1}
    r = {}
    for t in range(len(M)):
        if M[0][t]:
            r = add(r, mul(M[0][t], det([x[:t] + x[t + 1:] for x in M[1:]])), (-1) ** t)
    return r


def statements(n, E, top):
    """all (i, j, K, numerator, parities, ancestors) with |K| <= top and nonzero numerator"""
    T = [[{} for _ in range(n)] for _ in range(n)]  # T[v][a]: total effect of a on v
    for v in range(n):
        T[v][v] = {0: 1}
        for t, (a, b) in enumerate(E):
            if b == v:
                for x in range(a + 1):
                    T[v][x] = add(T[v][x], mul({1 << (B * t): 1}, T[a][x]))
    S = [[{} for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for x in range(n):
                S[a][b] = add(S[a][b], mul(T[a][x], T[b][x]))
    anc = [{x for x in range(n) if T[v][x]} for v in range(n)]
    out = []
    for i, j in I.combinations(range(n), 2):
        for r in range(min(n - 2, top) + 1):
            for K in I.combinations([v for v in range(n) if v not in (i, j)], r):
                N = det([[S[a][b] for b in (j,) + K] for a in (i,) + K])
                if N:
                    q = set()  # (exponents mod 2 as a bit mask, coefficient positive)
                    for m, c in N.items():
                        q.add((sum((m >> (B * t) & 1) << t for t in range(len(E))), c > 0))
                    out.append((i, j, K, N, q, set().union(anc[i], anc[j], *[anc[k] for k in K])))
    return out


def value(N, x):
    s = 0
    for m, c in N.items():
        for t, y in enumerate(x):
            c *= y ** (m >> (B * t) & 31)
        s += c
    return s


def one_sign(q, neg):
    return len({pos ^ bool((m & neg).bit_count() & 1) for m, pos in q}) == 1


def two_points(N, sg, R):
    seen = {}
    for _ in range(3000):
        x = [y * R.choice((1, 2, 3, 8, 64, 1024)) for y in sg]
        v = value(N, x)
        if v:
            seen.setdefault(v > 0, x)
        if len(seen) == 2:
            return seen[False], seen[True]
    return None


def classes(n, E):
    """sign patterns up to changing the signs of variables: a spanning forest gets positive signs"""
    root = list(range(n))
    free = []

    def fd(x):
        while root[x] != x:
            x = root[x]
        return x
    for t, (a, b) in enumerate(E):
        x, y = fd(a), fd(b)
        if x == y:
            free.append(t)
        else:
            root[x] = y
    for r in range(1 << len(free)):
        neg = sum(1 << free[t] for t in range(len(free)) if r >> t & 1)
        yield neg, [-1 if neg >> t & 1 else 1 for t in range(len(E))]


def show(kind, n, E, i, j, K, pts):
    f = lambda x: ",".join(map(str, x))
    print("two signs", kind, "n=%d" % n, "edges=" + ",".join("%d>%d" % e for e in E), "i=%d j=%d K=%s" % (i, j, f(K) or "-"), "negative=" + f(pts[0]), "positive=" + f(pts[1]))


def test_graph(n, E, st, R, count, verbose):
    cy = cycles(n, E)
    edges = set(E)
    for neg, sg in classes(n, E):
        info = []
        for vs, e, k, alt in cy:
            pi = 1
            for t in e:
                pi *= sg[t]
            info.append((vs, kappa(k, pi), alt and pi == (-1) ** (k - 1)))
        count["classes"] += 1
        m = min([x[1] for x in info], default=None)
        count["kappa"][m] = count["kappa"].get(m, 0) + 1
        found = m is None
        protected = all(x[2] for x in info)
        lost = False
        for i, j, K, N, q, A in st:
            if all(kp > len(K) for vs, kp, _ in info if vs <= A):
                assert one_sign(q, neg), (E, sg, i, j, K)
                count["one"] += 1
            elif not found and len(K) == m:
                p = two_points(N, sg, R)
                if p:
                    found = True
                    if verbose:
                        show("order", n, E, i, j, K, p)
            if (i, j) in edges:
                if protected:
                    assert one_sign(q, neg), (E, sg, i, j, K)
                elif not lost and not one_sign(q, neg):
                    p = two_points(N, sg, R)
                    if p:
                        lost = True
                        if verbose:
                            show("edge", n, E, i, j, K, p)
        assert found and lost == (not protected), (E, sg)
        count["protected"] += protected and m is not None


def gaussian():
    R = random.Random(2166)
    for n in (3, 4, 5):
        P = list(I.combinations(range(n), 2))
        count = {"classes": 0, "one": 0, "protected": 0, "kappa": {}}
        for bits in range(1 << len(P)):
            E = [e for t, e in enumerate(P) if bits >> t & 1]
            test_graph(n, E, statements(n, E, n), R, count, n < 5)
        report("graphs on %d vertices" % n, count)
    # alternating 6-cycle: sources 0,1,2; colliders 3 (0,1), 4 (1,2), 5 (2,0)
    E = [(0, 3), (1, 3), (1, 4), (2, 4), (0, 5), (2, 5)]
    count = {"classes": 0, "one": 0, "protected": 0, "kappa": {}}
    test_graph(6, E, statements(6, E, 4), R, count, False)
    report("alternating 6-cycle", count)


def report(name, c):
    h = c["kappa"]
    parts = ["no cycle: %d" % h[None]] if None in h else []
    parts += ["min kappa %d: %d" % (m, h[m]) for m in sorted(x for x in h if x is not None)]
    print("%s: %d sign classes (%s); %d statements with one sign by monomials; classes with a cycle whose signs protect all edges: %d"
          % (name, c["classes"], ", ".join(parts), c["one"], c["protected"]), flush=True)


# binary part: name, parents with coefficients in topological order, i, j, K
h, q, t = F(1, 2), F(1, 4), F(1, 3)
MODELS = [
    ("k=1 pi=-1", [{}, {0: h}, {1: h, 0: -q}], 0, 2, ()),
    ("k=1 pi=1", [{}, {0: q}, {1: F(2, 5), 0: F(2, 5)}], 0, 1, (2,)),
    ("k=2 pi=-1", [{}, {}, {0: t, 1: t}, {0: t, 1: -t}], 2, 3, ()),
    ("k=2 pi=1", [{}, {}, {0: F(1, 12), 1: h}, {0: h, 1: q}], 0, 2, (3,)),
    ("k=3 pi=1", [{}, {}, {}, {0: F(2, 5), 1: F(4, 25)}, {1: F(4, 25), 2: F(2, 5)}, {2: F(2, 5), 0: F(2, 5)}], 3, 4, (5,)),
    ("k=3 pi=-1", [{}, {}, {}, {0: t, 1: t}, {1: t, 2: t}, {2: -t, 0: t}], 0, 4, (3, 5)),
    ("k=4 pi=-1", [{}, {}, {}, {}, {0: t, 1: t}, {1: t, 2: t}, {2: t, 3: t}, {3: t, 0: -t}], 4, 6, (5, 7)),
]


def binary():
    for name, par, i, j, K in MODELS:
        n = len(par)
        assert all(sum(map(abs, p.values())) < 1 for p in par)
        law = {}
        for x in I.product((1, -1), repeat=n):
            w = F(1)
            for v in range(n):
                w *= (1 + x[v] * sum((c * x[a] for a, c in par[v].items()), F(0))) / 2
            law[x] = w
        assert sum(law.values()) == 1 and all(type(w) is F and w > 0 for w in law.values())
        for z in I.product((1, -1), repeat=len(K)):
            m = {}
            for x, w in law.items():
                if all(x[k] == y for k, y in zip(K, z)):
                    m[x[i], x[j]] = m.get((x[i], x[j]), 0) + w
            assert m[1, 1] * m[-1, -1] == m[1, -1] * m[-1, 1], name
        c = "; ".join("%d: " % v + " ".join("%d(%s)" % (a, b) for a, b in p.items()) for v, p in enumerate(par) if p)
        print("binary %s: X%d and X%d independent given every value of X_K, K={%s}; parents(coefficients) %s" % (name, i, j, ",".join(map(str, K)), c))


def check(path):
    """each printed pair of points: partial covariance from the precision matrix, by elimination in rationals"""
    cnt = 0
    for line in open(path):
        if not line.startswith("two signs"):
            continue
        d = dict(w.split("=") for w in line.split() if "=" in w)
        n = int(d["n"])
        E = [tuple(map(int, e.split(">"))) for e in d["edges"].split(",")]
        K = [] if d["K"] == "-" else list(map(int, d["K"].split(",")))
        i, j = int(d["i"]), int(d["j"])
        pts = [list(map(int, d[s].split(","))) for s in ("negative", "positive")]
        assert all(a * b > 0 for a, b in zip(*pts))
        for x, sign in zip(pts, (-1, 1)):
            C = [[F(a == b) for a in range(n)] for b in range(n)]
            for (a, b), y in zip(E, x):
                C[b][a] = F(-y)
            J = [[sum(C[v][a] * C[v][b] for v in range(n)) for b in range(n)] for a in range(n)]
            for w in range(n):  # integrate out all variables except i, j and those in K
                if w not in K and w not in (i, j):
                    J = [[J[a][b] - J[a][w] * J[w][b] / J[w][w] if w not in (a, b) else (J[a][b] if a == b == w else F(0)) for b in range(n)] for a in range(n)]
            assert -J[i][j] * sign > 0, line
        cnt += 1
    print("certificates with two points of opposite sign verified:", cnt)


if sys.argv[1:2] == ["--check"]:
    check(sys.argv[2])
else:
    gaussian()
    binary()
