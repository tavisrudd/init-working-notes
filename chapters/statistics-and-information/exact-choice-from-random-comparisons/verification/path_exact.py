# Mean number of samples of Algorithm 1 of arXiv:2211.12868 on the uniform path with the two-mode weights of its Figure 1.
# The map preserves the order of the path, so it is constant when the copies started at the two ends have met. Their positions i < j form a
# Markov chain; the mean meeting time solves a sparse linear system (floating point, residual printed).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
for n in (8, 16, 32, 64):
    d = [2.0 ** -min(i, n - 1 - i) for i in range(n)]
    up = [d[i + 1] / (d[i] + d[i + 1]) for i in range(n - 1)]       # chance that i+1 beats i
    ix = {}
    for i in range(n):
        for j in range(i + 1, n): ix[i, j] = len(ix)
    R, C, V = [], [], []
    for (i, j), r in ix.items():
        tot = 0.0
        def go(a, b, p):
            global tot
            if p == 0: return
            tot += p
            if a != b: R.append(r); C.append(ix[a, b]); V.append(-p)
        if i > 0: go(i - 1, j, 1 - up[i - 1])
        if j < n - 1: go(i, j + 1, up[j])
        if j == i + 1: go(i, i, 1.0)
        else: go(i + 1, j, up[i]); go(i, j - 1, 1 - up[j - 1])
        R.append(r); C.append(r); V.append(tot)
    A = sp.csc_matrix((V, (R, C)), shape=(len(ix),) * 2); b = np.full(len(ix), n - 1.0)
    x = sl.spsolve(A, b)
    print(f"path {n:3d}  mean {x[ix[0, n - 1]]:.4g}  relative residual {np.abs(A @ x - b).max() / (n - 1):.0e}")
