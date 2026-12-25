"""Second count of the sets S of type C in two_partitions.rs, by another method: for every 3-regular set G of cells whose
complement in the 6 x 6 square is a union of three disjoint permutations, one of them the identity, the number of 6-sets of
permutations in G that cover each cell of G twice is the coefficient of prod_{cells} x^2 in prod_P (1 + x^P), computed by a
dictionary over partial cover vectors, one permutation at a time. G is replaced by one member of its class under reordering of
rows and columns (canonical form over all 720 row orders).
Replay: python3 count_double_covers.py      Expected output: count_double_covers.txt; the last line has the numbers of triples and
sets that search.sh prints
"""
from collections import Counter
from itertools import permutations

R = range(6)
P = list(permutations(R))
away = [p for p in P if all(p[r] != r for r in R)]
tri = Counter()
for i, p in enumerate(away):
    for q in away[i + 1:]:
        if all(p[r] != q[r] for r in R):
            tri[tuple(sum(1 << c for c in R if c not in (r, p[r], q[r])) for r in R)] += 1


def canonical(rows):
    best = None
    columns = [[rows[r] >> c & 1 for r in R] for c in R]
    for o in P:
        k = tuple(sorted(sum(col[o[r]] << r for r in R) for col in columns))
        if best is None or k < best: best = k
    return best


def covers(columns):
    """columns: for each column the set of its rows"""
    cells = [(r, c) for c in R for r in R if columns[c] >> r & 1]
    at = {x: 3 ** i for i, x in enumerate(cells)}
    sets = [[(p[c], c) for c in R] for p in P if all(columns[c] >> p[c] & 1 for c in R)]
    level = Counter({0: 1})
    for s in sets:
        new = Counter(level)
        for v, n in level.items():
            if all(v // at[x] % 3 < 2 for x in s): new[v + sum(at[x] for x in s)] += n
        level = new
    return len(sets), level[3 ** 18 - 1]


classes = Counter()
for rows, n in tri.items(): classes[canonical(rows)] += n
total = 0
for k, n in sorted(classes.items()):
    m, d = covers(k)
    total += n * d
    print(f'{n} triples: class with {m} permutations, {d} double covers')
print(f'{sum(tri.values())} triples, {total} sets S')
