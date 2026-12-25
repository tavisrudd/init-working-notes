"""Number of perfect matchings of the two middle levels of the cube of dimension 2m+1: exact transfer over the
(m+1)-sets in lexicographic order; the state is the set of used m-sets that can still be reached.
Run: python3 count_matchings.py 3     (m = 1, 2, 3; the last one takes the longest)"""
import sys
from itertools import combinations

for m in range(1, int(sys.argv[1]) + 1):
    N = 2 * m + 1
    low = {S: i for i, S in enumerate(combinations(range(N), m))}
    ups = list(combinations(range(N), m + 1))
    nb = [[1 << low[tuple(x for x in U if x != r)] for r in U] for U in ups]
    last = {}
    for j, x in enumerate(nb):
        for b in x:
            last[b] = j
    states = {0: 1}
    for j, x in enumerate(nb):
        due = sum(b for b in x if last[b] == j)
        new = {}
        for s, c in states.items():
            for b in x:
                if not s & b and (s | b) & due == due:
                    t = (s | b) & ~due
                    new[t] = new.get(t, 0) + c
        states = new
    print("m", m, "perfect matchings", states[0], flush=True)
