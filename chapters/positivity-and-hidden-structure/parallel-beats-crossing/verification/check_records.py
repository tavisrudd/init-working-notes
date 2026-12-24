"""python3 check_records.py   Reads the outputs of the two enumeration programs, runs nothing, and checks that they cover the claims:
for 0 to 4 inner vertices (hyper_faces.txt, inner_vertices.txt) and for 5 (the parts in runs/): every part is there once, the numbers of
triangulations are right, and no forbidden negative coefficient is reported.  Prints the totals."""
import re
from math import factorial as f
from pathlib import Path
HERE = Path(__file__).resolve().parent
def number(m, b):                                  # OEIS A146305, column r = b-3
    r = b - 3
    x, y = 2*f(2*r+3)*f(4*m+2*r+1), f(r)*f(r+2)*f(m)*f(3*m+2*r+3)
    assert x % y == 0
    return x // y
assert [number(m, 4) for m in range(6)] == [2, 5, 20, 100, 570, 3542]
assert [number(m, 3) for m in range(6)] == [1, 1, 3, 13, 68, 399]
def text(name): return (HERE / f'{name}.txt').read_text() + ''.join(p.read_text() for p in sorted((HERE / 'runs').glob(f'{name}_5_*.txt')))
def complete(parts):                               # (key, part, parts) occur once each for all parts
    for key in {k for k, _, _ in parts}:
        mine = sorted((p, n) for k, p, n in parts if k == key)
        assert mine == [(p, mine[0][1]) for p in range(mine[0][1])], key
    return {k for k, _, _ in parts}
head = re.compile(r'inner vertices (\d) triangulations \d+ labelled (\d+) part (\d+) of (\d+)')
line = re.compile(r'  (no|with) hyperedge *: tested (\d+) non-zero (\d+); with a negative coefficient in q (\d+), in q-1 (\d+), value at q=1 negative (\d+)')
seen, tot = [], {}
for l in text('hyper_faces').splitlines():
    if h := head.match(l):
        m, lab, p, n = map(int, h.groups()); assert lab == number(m, 4); seen.append((m, p, n)); continue
    kind, tested, nonzero, neg_q, neg_s, neg_1 = line.match(l).groups()
    assert neg_s == neg_1 == '0' and (kind == 'with' or neg_q == '0')
    a = tot.setdefault((m, kind), [0, 0]); a[0] += int(tested); a[1] += int(nonzero)
assert complete(seen) == set(range(6)) and len(tot) == 12
for (m, kind), (a, b) in sorted(tot.items()): print(f'hyper_faces: {m} inner vertices, {kind} hyperedge: tested {a}, non-zero {b}, no negative coefficient in q-1')
head = re.compile(r'terminals (\d) inner vertices (\d) triangulations \d+ \(labelled (\d+); part (\d+) of (\d+)\) subgraphs visited (\d+)')
line = re.compile(r"  (\S+): nonzero (\d+) with a negative coefficient (\d+) ")
seen, tot, forms = [], {}, {}
for l in text('inner_vertices').splitlines():
    if h := head.match(l):
        b, m, lab, p, n, v = map(int, h.groups()); assert lab == number(m, b); seen.append(((b, m), p, n)); tot[b, m] = tot.get((b, m), 0) + v; continue
    name, nonzero, neg = line.match(l).groups(); assert neg == '0'; k = b, m, name; forms[k] = forms.get(k, 0) + int(nonzero)
assert complete(seen) == {(b, m) for b in (3, 4) for m in range(6)} and len(forms) == 6*(4+3)
for (b, m), v in sorted(tot.items()): print(f'inner_vertices: {b} terminals, {m} inner vertices: subgraphs {v}, no negative coefficient')
