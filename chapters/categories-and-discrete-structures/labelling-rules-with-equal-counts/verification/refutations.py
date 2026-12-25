"""The refutations by a SAT solver, each with a proof that a separate program checks. For all of them use run_refutations.sh.

(a) rule M m k_0,...,k_I FILE START STEP: FILE lists block families on the points 0..M-1 (families.rs). For every STEP-th
    family from line START the program asks for a rule on N = m+I points with k_i bases in each (m+i)-set whose bases on
    the first M points are exactly the family.
    Variables: x(S,r) "r is marked for S", and z(S,W) for |W - S| >= 2, z(S,W) = z(S, W minus its last point r not in S)
    and x(S,r). The number of true z(S,W), S in W, is counted by a binary tree of unary sums (totalizer, both
    directions). The given families are unit clauses, positive and negative.
(b) colour x01 x02 x03 | colour none: the middle levels of the 7-cube, m = 3, with four colours and the given numbers of
    colour pairs on every five-set. Variables x(S,r,l) "the edge from S to S+r has colour l", same unary sums.
Each formula goes to CaDiCaL (binary from nixpkgs) with a DRAT proof, and drat-trim checks the proof against the formula.
A satisfiable formula is reported as such. Work files go to TMPDIR and are overwritten.
Run: nix shell nixpkgs#cadical nixpkgs#drat-trim nixpkgs#python3 --command python3 refutations.py rule 9 4 1,1,2,4,7,11 FILE 0 1
"""
import os
import subprocess
import sys
from itertools import combinations


class F:
    def __init__(self):
        self.ids, self.cl, self.n = {}, [], 0

    def new(self):
        self.n += 1
        return self.n

    def v(self, *key):
        if key not in self.ids:
            self.ids[key] = self.new()
        return self.ids[key]

    def total(self, lits, cap):
        """unary count of lits, cut at cap; out[a-1] is true iff at least a are true"""
        if len(lits) == 1:
            return list(lits)
        h = len(lits) // 2
        A, B = self.total(lits[:h], cap), self.total(lits[h:], cap)
        out = [self.new() for _ in range(min(cap, len(A) + len(B)))]
        for a in range(len(A) + 1):
            for b in range(len(B) + 1):
                if a + b >= 1:
                    self.cl.append(([-A[a - 1]] if a else []) + ([-B[b - 1]] if b else []) + [out[min(a + b, len(out)) - 1]])
                if a + b < len(out):
                    self.cl.append(([A[a]] if a < len(A) else []) + ([B[b]] if b < len(B) else []) + [-out[a + b]])
        return out

    def exactly(self, lits, k):
        if k > len(lits):
            self.cl.append([])
            return
        t = self.total(lits, k + 1)
        if k:
            self.cl.append([t[k - 1]])
        if k < len(t):
            self.cl.append([-t[k]])


def decide(f, units, name):
    """returns SAT, VERIFIED (refuted, and the proof was checked) or a failure text"""
    base = os.path.join(os.environ["TMPDIR"], name)
    cl = f.cl + [[u] for u in units]
    with open(base + ".cnf", "w") as o:
        o.write(f"p cnf {f.n} {len(cl)}\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in cl))
    r = subprocess.run(["cadical", "-q", "-n", base + ".cnf", base + ".drat"], capture_output=True, text=True)
    if r.returncode == 10:
        return "SAT", 0
    if r.returncode != 20:
        return "solver exit %d" % r.returncode, 0
    size = os.path.getsize(base + ".drat")
    c = subprocess.run(["drat-trim", base + ".cnf", base + ".drat", "-t", "3000"], capture_output=True, text=True)
    return ("VERIFIED" if "s VERIFIED" in c.stdout else "proof not accepted: " + c.stdout[-300:]), size


def rule(M, m, k, path, start, step):
    N, f = m + len(k) - 1, F()

    def z(S, W):
        out = [r for r in W if r not in S]
        if len(out) == 1:
            return f.v("x", S, out[0])
        new = ("z", S, W) not in f.ids
        y = f.v("z", S, W)
        if new:
            a, b = z(S, tuple(p for p in W if p != out[-1])), f.v("x", S, out[-1])
            f.cl.extend([[-y, a], [-y, b], [y, -a, -b]])
        return y

    for i in range(1, len(k)):
        for W in combinations(range(N), m + i):
            f.exactly([z(S, W) for S in combinations(W, m)], k[i])
    top, count, bytes_ = tuple(range(M)), {}, 0
    name = "rule-%d-%d-%d" % (M, m, start)
    for j, line in enumerate(open(path)):
        if j % step != start:
            continue
        fam = {tuple(map(int, b)) for b in line.split()}
        assert len(fam) == k[M - m]
        res, size = decide(f, [z(S, top) if S in fam else -z(S, top) for S in combinations(top, m)], name)
        bytes_ += size
        count[res] = count.get(res, 0) + 1
    print("points", N, "k", k, "part", start, "of", step, "families", sum(count.values()), count, "proof bytes", bytes_, flush=True)


def colour(x):
    f, P = F(), range(7)
    low = list(combinations(P, 3))
    v = lambda S, r, l: f.v(S, r, l)
    for S in low:
        out = [r for r in P if r not in S]
        for l in range(4):
            f.exactly([v(S, r, l) for r in out], 1)
        for r in out:
            f.exactly([v(S, r, l) for l in range(4)], 1)
    for U in combinations(P, 4):
        for l in range(4):
            f.exactly([v(tuple(p for p in U if p != r), r, l) for r in U], 1)
    if x:
        want = {(0, 1): x[0], (2, 3): x[0], (0, 2): x[1], (1, 3): x[1], (0, 3): x[2], (1, 2): x[2]}
        for W in combinations(P, 5):
            for (a, b), c in want.items():
                lits = []
                for S in combinations(W, 3):
                    r, s = [p for p in W if p not in S]
                    y = f.new()  # the colours at r and s are a and b in some order
                    A, B, C, D = v(S, r, a), v(S, s, b), v(S, r, b), v(S, s, a)
                    f.cl.extend([[-y, A, C], [-y, B, D], [-y, A, D], [-y, B, C], [y, -A, -B], [y, -C, -D]])
                    lits.append(y)
                f.exactly(lits, c)
    print("colour", x, *decide(f, [], "colour"), flush=True)


if sys.argv[1] == "rule":
    rule(int(sys.argv[2]), int(sys.argv[3]), [int(t) for t in sys.argv[4].split(",")], sys.argv[5], int(sys.argv[6]), int(sys.argv[7]))
else:
    colour(None if sys.argv[2] == "none" else [int(t) for t in sys.argv[2:5]])
