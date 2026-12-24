"""Four candidates: all minors, of orders 1 to 7 and using the row of ones, of the matrix with a row of ones and the six rows 1[i before j] over the 24 rankings.
The rows 1[i before j] are replaced by signs, which multiplies a minor of order s+1 by 2^s.  Determinants of small sign matrices are computed in
floating point and rounded; the largest distance to an integer multiple of 2^s is checked.
Replay: uv run --no-project --with numpy==2.5.5 python check_minors.py"""
import itertools
import numpy as np

R = list(itertools.permutations(range(4))); pairs = list(itertools.combinations(range(4), 2))
M = np.array([[1] * 24] + [[1 if r.index(i) < r.index(j) else -1 for r in R] for i, j in pairs], float)
top = 0
for s in range(1, 7):
    seen = set()
    for J in itertools.combinations(range(1, 7), s):
        cols = np.unique(M[[0] + list(J)], axis=1)
        if cols.shape[1] <= s: continue
        it = itertools.combinations(range(cols.shape[1]), s + 1)
        while b := list(itertools.islice(it, 50000)):
            d = np.abs(np.linalg.det(cols[:, np.array(b)].transpose(1, 0, 2))) / 2 ** s
            assert np.abs(d - np.rint(d)).max() < 1e-6
            seen |= set(np.rint(d).astype(int).tolist())
    print('order %d: absolute values %s' % (s + 1, sorted(seen))); top = max(top, max(seen))
assert top == 4 and 7247757312 == 2 ** 28 * 3 ** 3
print('largest absolute value 4; 7247757312 = 2^28 3^3')
