"""Near-balanced splits of 10, 14 and 18 units. Standard library only, under a second.

The stored sets of 12, 15 and 19 splits (design_partitions.json; a number is a set of treated units, the
bit 2^k standing for unit k+1) are tested from the definition. The 19 splits are also compared with
the construction from the squares modulo 19. No search is made: that larger sets do not exist is proved in the chapter
for 10 and 14 units and cited for 18.
"""
import json
from itertools import combinations

stored = json.load(open('design_partitions.json'))['near_balanced_splits']
for n, sets in ((int(n), sets) for n, sets in stored.items()):
    assert len(set(sets)) == len(sets) and all(0 <= x < 2**n and x.bit_count() == n // 2 for x in sets)
    assert all(n - 2 * (x ^ y).bit_count() in (2, -2) for x, y in combinations(sets, 2))
    print(f'{n} units: {len(sets)} pairwise near-balanced splits')

squares = {x * x % 19 for x in range(1, 19)}
K = [[0 if i == j else 1 if (i - j) % 19 in squares else -1 for j in range(19)] for i in range(19)]
assert all(K[i][j] == -K[j][i] for i in range(19) for j in range(19))
splits = [[K[i][0] if i == j else K[i][j] for j in range(1, 19)] for i in range(19)]
assert [sum(1 << k for k, s in enumerate(x) if s == 1) for x in splits] == stored['18']
print('18 units: the 19 splits are those of the construction from the squares modulo 19')
