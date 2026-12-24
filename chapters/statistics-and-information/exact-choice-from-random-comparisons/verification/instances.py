# Writes the test instances and a table of lambda(Q), R_max, their bound and ours.
# Usage: python instances.py OUTDIR > instances.txt (needs numpy)
# An instance file has: n m ; m lines "x y Q_xy" ; n target weights (not normalised).
# lambda(Q) is the second smallest eigenvalue of L with L_xy = -Q({x,y}), sum over pairs of Q = 1 (arXiv:2211.12868, eq. (1)).
import sys, random
import numpy as np

def bfs(n, adj, s):
    d = [-1] * n; d[s] = 0; q = [s]
    for u in q:
        for v in adj[u]:
            if d[v] < 0: d[v] = d[u] + 1; q.append(v)
    return d

def instance(kind, n, seed=5):
    rng = random.Random(1000 * seed + n)
    if kind == "path":            # Figure 1: two modes at the ends
        E = [(i, i + 1) for i in range(n - 1)]
        w = [2.0 ** -min(i, n - 1 - i) for i in range(n)]
    elif kind == "star":          # centre 0; half of the leaves twice the centre, half of them half of it
        E = [(0, i) for i in range(1, n)]
        w = [1.0] + [2.0 if i % 2 else 0.5 for i in range(1, n)]
    elif kind == "complete":      # uniform pairs; two heavy points, ratios at most 2
        E = [(i, j) for i in range(n) for j in range(i + 1, n)]
        w = [2.0 if i in (0, n // 2) else 1.0 for i in range(n)]
    elif kind == "random":        # random tree plus random edges, about 2n edges; modes at two far points, factor 2 per step
        while True:
            E = set()
            for i in range(1, n): E.add((rng.randrange(i), i))
            while len(E) < 2 * n:
                i, j = sorted(rng.sample(range(n), 2)); E.add((i, j))
            E = sorted(E); break
        adj = [[] for _ in range(n)]
        for i, j in E: adj[i].append(j); adj[j].append(i)
        a = max(range(n), key=lambda v: bfs(n, adj, 0)[v]); da = bfs(n, adj, a)
        b = max(range(n), key=lambda v: da[v]); db = bfs(n, adj, b)
        w = [2.0 ** -min(da[v], db[v]) for v in range(n)]
    q = [1.0 / len(E)] * len(E)
    return E, q, w

if __name__ == "__main__":
    out = sys.argv[1]
    print(f"{'graph':9} {'n':>4} {'edges':>6} {'phi':>4} {'min D':>9} {'lambda(Q)':>10} {'1/lambda':>10} {'R_max':>9} {'theirs':>10} {'ours (a)':>10} {'phi^2 R log n':>13}")
    for kind in ("path", "complete", "star", "random"):
        for n in (8, 16, 32, 64, 128, 256, 512):
            E, q, w = instance(kind, n)
            L = np.zeros((n, n))
            for (i, j), c in zip(E, q):
                L[i, i] += c; L[j, j] += c; L[i, j] -= c; L[j, i] -= c
            lam = np.linalg.eigvalsh(L)[1]
            J = np.ones((n, n)) / n; P = np.linalg.inv(L + J) - J; d = np.diag(P)
            R = (d[:, None] + d[None, :] - 2 * P).max()
            phi = max(max(w[i] / w[j], w[j] / w[i]) for i, j in E)
            l = np.log(n)
            print(f"{kind:9} {n:4} {len(E):6} {phi:4.1f} {min(w)/sum(w):9.1e} {lam:10.3e} {1/lam:10.1f} {R:9.1f} {n*n*l*l/lam:10.2e} {phi**2*l*l/lam:10.2e} {phi**2*R*l:13.0f}")
            with open(f"{out}/{kind}-{n}.txt", "w") as f:
                f.write(f"{n} {len(E)}\n")
                for (i, j), c in zip(E, q): f.write(f"{i} {j} {c!r}\n")
                f.write(" ".join(repr(x) for x in w) + "\n")
