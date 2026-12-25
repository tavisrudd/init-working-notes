"""Exact certificate for the theorem on three worlds.

  python3 -B three_worlds.py --check three_worlds_cert.json     standard library, rational arithmetic only, seconds
  python3 -B three_worlds.py --make > three_worlds_cert.json    how the list was found; needs numpy and scipy, minutes

Q has three values.  c_k is the cost of a collision of the two worlds other than k, 0 <= c1 <= c2 <= c3, and
c0 >= c2 + c3 is the cost if all three collide.  A has cells m1 >= m2 >= ...  R(m1,m2) = (R1,R2,R3) is the row of the
table in the theorem.  Case I: c2 <= 2 c1.  Case II: c2 >= 2 c1.  Cells are numbered from 0.

--check verifies, exactly:
 LOWER  each affine form of each case is a lower bound for the cost of every random function: a table w(x,a) on
        {three worlds} x {cell 1, cell 2, any other cell}, one for each generator of the cone of costs, with
        sum_x w(x,f(x)) <= cost(f) for all f and the right column sums.  Tables add along the cone.
 UPPER  R is attained at every vertex of the arrangement of the walls of the regions inside the polytope
        1/3 <= m1 <= 2/3, m1 >= ... >= m6 >= 0, sum 1: a law on functions with rational weights, with the right
        marginals, collision numbers R and no triple collision.  --check lists the vertices again.
 WALLS  at every vertex all closed regions that contain it give the same R.
 MATCH  on a grid and at all vertices the form of the region is the largest form of its case.  A consistency test;
        the proof does not need it.
That six cells are enough is proved in the text.
"""
import itertools, json, sys
from fractions import Fraction as Fr

RAYS = {"I": [(0, 0, 1), (1, 1, 1), (1, 2, 2)], "II": [(0, 0, 1), (0, 1, 1), (1, 2, 2)]}
# form: for R1, R2, R3 the coefficients of (1, m1, m2)
Z = (0, 0, 0)
F = {"F1": ((-1, 3, 0), Z, Z), "F2": ((-2, 3, 3), Z, Z), "F3": ((1, -1, 0), (-1, 2, 0), (-1, 2, 0)),
     "F4": ((-1, 0, 4), (0, 1, -1), (-1, 2, 0)), "F5": ((-1, 0, 4), (-1, 3, -1), Z),
     "F6": ((1, 0, -2), (-2, 3, 2), Z), "F7": ((1, 0, -2), (-1, 1, 2), (-1, 2, 0)),
     "G1": ((-3, 6, 2), Z, Z), "G3": ((1, -2, 2), (-1, 2, 0), (-1, 2, 0))}
FORMS = {"I": ["F1", "F2", "F3", "F4", "F5", "F6", "F7"], "II": ["F1", "F2", "F3", "G1", "G3"]}


def region(case, m1, m2):
    if 2 * m1 <= 1:
        if 3 * m2 <= 1:
            return "F1" if 3 * m1 + 2 * m2 <= 2 else ("F6" if case == "I" else "G1")
        return "F2" if 3 * m1 - m2 <= 1 else ("F5" if case == "I" else "G1")
    if 2 * m2 <= m1:
        return "F3"
    return "G3" if case == "II" else ("F7" if 3 * m2 <= 1 else "F4")


def closed_regions(case, m1, m2):
    """the forms of all closed regions (rows 1 to 7 of the table) that contain the point"""
    lo, hi, small, large = 2 * m1 <= 1, 2 * m1 >= 1, 3 * m2 <= 1, 3 * m2 >= 1
    one = case == "I"
    rows = [(lo and small and 3 * m1 + 2 * m2 <= 2, "F1"), (hi and 2 * m2 <= m1, "F3"),
            (lo and small and 3 * m1 + 2 * m2 >= 2, "F6" if one else "G1"), (lo and large and 3 * m1 - m2 <= 1, "F2"),
            (lo and large and 3 * m1 - m2 >= 1, "F5" if one else "G1"),
            (hi and 2 * m2 >= m1 and small, "F7" if one else "G3"), (hi and large, "F4" if one else "G3")]
    return [name for inside, name in rows if inside]


def R(name, m1, m2):
    return tuple(k[0] + k[1] * m1 + k[2] * m2 for k in F[name])


def cost(f, c):
    """collisions among atoms 1 and 2 only; two worlds in 'other' (value 2) are counted as distinct"""
    t = 0
    for a in (0, 1):
        S = [x for x in range(3) if f[x] == a]
        if len(S) == 3:
            t += c[1] + c[2]
        elif len(S) == 2:
            t += c[3 - sum(S)]
    return t


def column_sums(name, c):
    k = [sum(c[j] * F[name][j][i] for j in range(3)) for i in range(3)]
    return [k[0] + k[1], k[0] + k[2], k[0]]


def vertices():
    n = 6
    # hyperplanes g . m = b in R^6
    e = lambda i, v=1: [Fr(v) if j == i else Fr(0) for j in range(n)]
    def lin(*p):
        r = [Fr(0)] * n
        for i, v in p:
            r[i] = Fr(v)
        return r
    faces = [(lin((i, 1), (i + 1, -1)), Fr(0)) for i in range(n - 1)] + [(e(5), Fr(0)), (e(0), Fr(1, 3)), (e(0), Fr(2, 3))]
    walls = [(e(0), Fr(1, 2)), (e(1), Fr(1, 3)), (lin((0, 3), (1, 2)), Fr(2)), (lin((0, 1), (1, -2)), Fr(0)), (lin((0, 3), (1, -1)), Fr(1))]
    out = set()
    for H in itertools.combinations(faces + walls, n - 1):
        M = [list(g) + [b] for g, b in H] + [[Fr(1)] * n + [Fr(1)]]
        ok = True
        for c in range(n):
            p = next((r for r in range(c, n) if M[r][c] != 0), None)
            if p is None:
                ok = False
                break
            M[c], M[p] = M[p], M[c]
            d = M[c][c]
            M[c] = [v / d for v in M[c]]
            for r in range(n):
                if r != c and M[r][c] != 0:
                    d = M[r][c]
                    M[r] = [u - d * v for u, v in zip(M[r], M[c])]
        if ok:
            m = tuple(M[i][n] for i in range(n))
            if all(m[i] >= m[i + 1] for i in range(n - 1)) and m[5] >= 0 and Fr(1, 3) <= m[0] <= Fr(2, 3):
                out.add(m)
    return sorted(out)


def kind(f):
    """0 injective, 1..3 the world left out of a collision of two, 4 all equal"""
    if len(set(f)) == 1:
        return 4
    if len(set(f)) == 3:
        return 0
    return next(x + 1 for x in range(3) if f.count(f[x]) == 1)


def make():
    import numpy as np
    from scipy.optimize import linprog
    rat = lambda x: str(Fr(float(x)).limit_denominator(5000))
    low = {}
    for case in RAYS:
        for name in FORMS[case]:
            for r, c in enumerate(RAYS[case]):
                fs = list(itertools.product(range(3), repeat=3))
                A = [[1.0 if f[x] == a else 0.0 for x in range(3) for a in range(3)] for f in fs]
                E = [[1.0 if b == a else 0.0 for x in range(3) for b in range(3)] for a in range(3)]
                s = linprog([0] * 9, A_ub=A, b_ub=[cost(f, c) for f in fs], A_eq=E, b_eq=column_sums(name, c), bounds=(None, None), method="highs-ds")
                assert s.status == 0, (case, name, c)
                low[f"{case} {name} {r}"] = [[rat(s.x[3 * x + a]) for a in range(3)] for x in range(3)]
    up = []
    for m in vertices():
        for case in RAYS:
            r = [float(t) for t in R(region(case, m[0], m[1]), m[0], m[1])]
            at = [i for i in range(6) if m[i] > 0]
            fs = list(itertools.product(at, repeat=3))
            A = [[1.0 if f[x] == a else 0.0 for f in fs] for x in range(3) for a in at]
            A += [[1.0 if kind(f) == k else 0.0 for f in fs] for k in (1, 2, 3, 4)]
            s = linprog([0] * len(fs), A_eq=A, b_eq=[float(m[a]) for x in range(3) for a in at] + r + [0.0], bounds=(0, None), method="highs-ds")
            assert s.status == 0, (case, m, r)
            up.append({"case": case, "m": [str(t) for t in m], "law": {"".join(map(str, f)): rat(x) for f, x in zip(fs, s.x) if x > 1e-9}})
    print(json.dumps({"lower": low, "upper": up}, indent=0))


def check(path):
    d = json.load(open(path))
    for case in RAYS:
        for name in FORMS[case]:
            for r, c in enumerate(RAYS[case]):
                w = [[Fr(t) for t in row] for row in d["lower"][f"{case} {name} {r}"]]
                assert [sum(w[x][a] for x in range(3)) for a in range(3)] == column_sums(name, c)
                assert all(sum(w[x][f[x]] for x in range(3)) <= cost(f, c) for f in itertools.product(range(3), repeat=3))
    print("LOWER ok: every form of both cases on every ray")
    V = vertices()
    seen = set()
    for u in d["upper"]:
        m = tuple(Fr(t) for t in u["m"])
        law = {tuple(map(int, f)): Fr(x) for f, x in u["law"].items()}
        assert all(x > 0 for x in law.values()) and sum(law.values()) == 1
        for x in range(3):
            for a in range(6):
                assert sum(p for f, p in law.items() if f[x] == a) == m[a]
        got = tuple(sum(p for f, p in law.items() if kind(f) == k) for k in (1, 2, 3, 4))
        assert got == R(region(u["case"], m[0], m[1]), m[0], m[1]) + (0,)
        seen.add((u["case"], m))
    assert seen == {(c, m) for c in RAYS for m in V}
    print(f"UPPER ok: all {len(V)} vertices in both cases")
    for m in V:
        for case in RAYS:
            names = closed_regions(case, m[0], m[1])
            assert region(case, m[0], m[1]) in names and len({R(n, m[0], m[1]) for n in names}) == 1
    print("WALLS ok: at each vertex all closed regions that contain it give the same numbers")
    N, pts = 120, []
    for i in range(N // 3, 2 * N // 3 + 1):
        for j in range(0, min(i, N - i) + 1):
            pts.append((Fr(i, N), Fr(j, N)))
    for m1, m2 in pts + [(m[0], m[1]) for m in V]:
        for case in RAYS:
            for c in RAYS[case]:
                val = lambda n: sum(x * y for x, y in zip(R(n, m1, m2), c))
                assert val(region(case, m1, m2)) == max(map(val, FORMS[case]))
    print("MATCH ok: the form of the region is the largest one on the grid and at the vertices")


if __name__ == "__main__":
    make() if sys.argv[1] == "--make" else check(sys.argv[2])
