"""Reruns a small part of one_surplus_cluster.py and compares it with the stored values in one_surplus_cluster.txt.

The random stream depends only on the mode, rho, the seed and n, so a run with fewer data sets gives the first values of a
longer one. The runs with all 200 data sets also check the stored medians for each mean (lines M). Values of J are compared
to within 0.002 and the medians to within 0.002, because the stored numbers are rounded and sums may be reordered.
"""
import subprocess
import sys

from store import convert

stored = {}
for line in open('one_surplus_cluster.txt'):
    head, values = line.split(':')
    stored[head.strip()] = [float(v) for v in values.split()]
count = {'J': 0, 'M': 0}
for mode, seed, rho, sets, sizes in (('wide', 1, '2', 10, (3, 9, 15)), ('wide', 2, '4', 10, (6, 24)), ('wide', 2, '8', 10, (12,)),
                                     ('narrow', 1, '1', 3, (3, 9)), ('narrow', 3, '1', 2, (12,)),
                                     ('wide', 2, '1.5', 200, (3,)), ('wide', 1, '4', 200, (3,))):
    command = [sys.executable, 'one_surplus_cluster.py', mode, str(seed), str(sets), rho, *map(str, sizes)]
    text = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    for line in convert(text):
        head, values = line.split(':')
        if head[0] == 'M' and sets < 200:
            continue
        fresh = [float(v) for v in values.split()]
        assert all(abs(a - b) < 0.002 for a, b in zip(fresh, stored[head.strip()])), head
        count[head[0]] += len(fresh)
print(f'{count["J"]} values of J and {count["M"]} medians for single means agree with the stored ones')
