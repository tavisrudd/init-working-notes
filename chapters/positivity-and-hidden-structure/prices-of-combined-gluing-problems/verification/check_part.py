#!/usr/bin/env python3
"""A small part of the run of two_triangles.rs, listed again by a second program.

For the first HEADS choices of the first three rows in each case, this program lists the matrices with its own search (the last three
rows are looked up by their column sums) and compares their number with that of two_triangles.rs for the same choices, which must find
an exact combination for each of them. It also runs two_triangles.rs with the bound 2 in place of 4, where combinations must be missing.
Run: python3 -B check_part.py      (standard library and rustc, less than a minute)
"""
import itertools, os, re, subprocess
HEADS = 12
par = [bin(x).count('1') % 2 for x in range(8)]
rows4 = [m for m in range(256) if bin(m).count('1') == 4]
def admissible(x, case):
    """row masks of z at x that agree with the fixed column and the fixed row"""
    out = []
    for m in rows4:
        minus = {v for v in range(8) if (1 if m >> v & 1 else -1) * (-1) ** (par[x] + par[v]) < 0}
        if (0 in minus) != (x in (0, 7)): continue
        if case == 'A' and x == 0 and minus != {0, 7}: continue
        if case == 'B' and x == 1 and minus != {1, 6}: continue
        out.append(m)
    return out
def add(ms): return tuple(sum(m >> v & 1 for m in ms) for v in range(8))
def number(case):
    R = [admissible(x, case) for x in range(8)]
    heads = sorted(h for h in itertools.product(*R[:3]) if case == 'B' or h[1] <= h[2])[:HEADS]
    last = {}
    for t in itertools.product(*R[5:]): last[add(t)] = last.get(add(t), 0) + 1
    return sum(last.get(tuple(4 - q for q in add(h + (a, b))), 0) for h in heads for a in R[3] for b in R[4] if b >= h[2])
def program(bound):
    here = os.path.dirname(os.path.abspath(__file__))
    out = subprocess.run(['bash', os.path.join(here, 'two_triangles.sh'), '4', str(HEADS), str(bound)], capture_output=True, text=True, check=True).stdout
    return {c: (int(n), int(bad)) for c, n, bad in re.findall(r'case (.): heads \d+ certificates (\d+) priced above the bound: (\d+)', out)}, \
           {c: int(n) for c, n in re.findall(r'case (.): without exact solution: (\d+)', out)}
(four, inexact), (two, _) = program(4), program(2)
for case in 'AB':
    n = number(case); assert four[case] == (n, 0) and inexact[case] == 0 and two[case][1] > 0
    print(f'case {case}: {n} matrices in both lists; bound 4: exact combination for each; bound 2: missing for {two[case][1]}')
