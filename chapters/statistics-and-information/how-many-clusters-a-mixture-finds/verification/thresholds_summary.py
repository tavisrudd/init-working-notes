"""Summarises the stored outputs of thresholds.py in thresholds_runs.txt, for the rule that counts clusters with at least
n^0.6 observations.

1. For each design and n (18 data sets, seeds 1 to 3): the mean posterior probability that the count equals the true r,
   is below r, is above r, and the number of data sets in which its posterior mode is r. Also the first of these for all
   occupied clusters (k = 1).
2. The same data sets split by whether every true group has at least 2k observations, k = ceil(n^0.6).
3. The runs that test the length of the chain and the starting point, beside the main runs on the same data design.
Standard library only.
"""
import re

TRUTH = {'r1': 1, 'r2': 2, 'r3': 3, 'r2small': 2}
runs = []
for line in open('thresholds_runs.txt'):
    if line.startswith('#'):
        w = line.split()
        key = dict(design=w[2], n=int(w[6]), seed=int(w[8]), sweeps=int(w[12]), start=w[-1])
    elif line.startswith('set'):
        counts = [[float(v) for v in re.search(r'k=(\d+) eq (\S+) below (\S+) above (\S+) mode (\d+)', p).groups()]
                  for p in line.split('|')[1:]]
        least = min(int(v) for v in re.search(r'\[(.*?)\]', line)[1].split(','))
        runs.append((key, least, counts[0], counts[2]))


def mean(values):
    values = list(values)
    return sum(values)/len(values)


def main(key):
    return key['start'] == 'truth' and key['sweeps'] == (8000 if key['n'] >= 3000 else 6000)


print('design       n    k  all: P(=r) | count >= k: P(=r)  P(<r)  P(>r)  mode = r')
for design, r in TRUTH.items():
    for n in (100, 300, 1000, 3000, 10000):
        rows = [x for x in runs if main(x[0]) and (x[0]['design'], x[0]['n']) == (design, n)]
        one, big = [x[2] for x in rows], [x[3] for x in rows]
        print(f'{design:8s} {n:5d} {big[0][0]:4.0f}  {mean(b[1] for b in one):11.2f} | {mean(b[1] for b in big):17.2f} '
              f'{mean(b[2] for b in big):6.2f} {mean(b[3] for b in big):6.2f}  {sum(b[4] == r for b in big):2d}/{len(big)}')
for name, test in (('every true group has at least 2k observations', True), ('some true group has fewer', False)):
    rows = [x for x in runs if main(x[0]) and (x[1] >= 2*x[3][0]) == test]
    right = sum(x[3][4] == TRUTH[x[0]['design']] for x in rows)
    print(f'{name}: {len(rows)} data sets, mode = r in {right}, mean P(=r) {mean(x[3][1] for x in rows):.2f}')
print('design r2, seed 1, six data sets, P(=r) for the count above n^0.6')
for n in (1000, 10000):
    for key, value in sorted({(x[0]['sweeps'], x[0]['start']): mean(y[3][1] for y in runs if y[0] == x[0]) for x in runs
                              if (x[0]['design'], x[0]['n'], x[0]['seed']) == ('r2', n, 1)}.items()):
        print(f'  n = {n}, {key[0]} sweeps, start {key[1]}: {value:.2f}')
