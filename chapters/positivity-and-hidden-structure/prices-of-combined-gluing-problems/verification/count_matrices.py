#!/usr/bin/env python3
"""Independent count of the matrices that two_triangles.rs has to visit.

z: 8 x 8 zero-one matrices, all row and column sums 4; column 0 and one row fixed; three (case A) or two (case B) further rows sorted.
Counting by column sums, without listing the matrices; sorted triples by orbit counting: (T + 3 T(two equal) + 2 T(three equal)) / 6.
Run: python3 -B count_matrices.py      (standard library, about a second)
"""
from collections import Counter
chi = lambda x: 1 - 2 * (bin(x).count('1') % 2)
four = [m for m in range(256) if bin(m).count('1') == 4]
bit = lambda y, x, v: int(y * chi(x) * chi(v) == 1)
def run(x0, pair, blocks):
    """blocks: lists of rows that are equal to each other"""
    fixed = sum(bit(-1 if v in pair else 1, x0, v) << v for v in range(8))
    st = Counter({(0,) * 8: 1})
    for bl in blocks:
        new = Counter()
        c0 = {bit(-1 if x in (0, 7) else 1, x, 0) for x in bl}
        if len(c0) > 1: return 0
        rows = [m for m in ([fixed] if x0 in bl else four) if (m & 1) in c0]
        for s, n in st.items():
            for m in rows:
                t = tuple(a + len(bl) * (m >> v & 1) for v, a in enumerate(s))
                if max(t) <= 4: new[t] += n
        st = new
    return st[(4,) * 8]
one = lambda *skip: [[x] for x in range(8) if x not in skip]
A = [run(0, (0, 7), b) for b in (one(), [[1, 2]] + one(1, 2), [[1, 2, 4]] + one(1, 2, 4))]
B = [run(1, (1, 6), b) for b in (one(), [[2, 4]] + one(2, 4))]
print('case A:', (A[0] + 3 * A[1] + 2 * A[2]) // 6, ' case B:', (B[0] + B[1]) // 2)
