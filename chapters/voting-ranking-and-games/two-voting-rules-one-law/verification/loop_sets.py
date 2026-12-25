"""Input for joins.rs: the essential pointing graphs for n voters with their loop sets, and the second hidden swap.  Standard library only.

A mask has the binary digit with the value 2^k for the vote k; bit v of k is the vote of voter v.
1. All directed graphs on n vertices with two arrows out of and two arrows into each vertex, up to renaming.  Kept are the essential ones of
   the chapter: each component is one voter with two loops, or has no loop, no double arrow and no set of vertices with exactly one arrow out.
   The graph in which every voter has two loops is left out, since its reversal changes nothing.
2. For each kept graph one line: the ends of the arrows of each voter, the number of loop sets, and for each loop set K two masks:
   the votes in the graph whose closed loops are K, and the votes in the reversed graph whose closed loops are K reversed.
3. Last line: the labels A, E, H, B, C of the second hidden swap for the voters a, b, x, d, for n = 5 together with the vote of a fifth
   voter: for each value the mask before and the mask after the exchange of B and C.

Replay: python3 loop_sets.py n      (n = 4, 5; seconds)
"""
import sys
from itertools import permutations, product

n = int(sys.argv[1])


def canonical(rows):
    out = []
    for p in permutations(range(n)):
        t = [None] * n
        for v in range(n):
            t[p[v]] = tuple(sorted(p[w] for w in rows[v]))
        out.append(tuple(t))
    return min(out)


def graphs():
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    raw = set()

    def extend(free, rows):
        if len(rows) == n:
            raw.add(tuple(rows))
            return
        for i, j in pairs:
            free[i] -= 1
            free[j] -= 1
            if free[i] >= 0 and free[j] >= 0:
                extend(free, rows + [(i, j)])
            free[i] += 1
            free[j] += 1

    extend([2] * n, [])
    return sorted({canonical(r) for r in raw})


def essential(g):
    single = {v for v in range(n) if g[v] == (v, v)}
    if any(v not in single and (v in g[v] or g[v][0] == g[v][1]) for v in range(n)):
        return False
    return all(sum(1 for v in range(n) if u >> v & 1 for w in g[v] if not u >> w & 1) != 1 for u in range(1, 1 << n))


def loops(choice, step):
    """The arrows on closed loops, if voter v uses the arrow choice[v] and step(arrow) is the voter it leads to."""
    on = set()
    for v in range(n):
        for _ in range(n):
            v = step(choice[v])
        for _ in range(n):
            on.add(choice[v])
            v = step(choice[v])
    return frozenset(on)


def label(a, b, x, d):
    D, X = d and (a or b), x and (a or not b)
    return "A" if D and X else "E" if D else "H" if X else "C" if b else "B"


every = graphs()
print(len(every), n)
for g in every:
    if not essential(g) or all(r == (v, v) for v, r in enumerate(g)):
        continue
    into = [[(v, i) for v in range(n) for i in (0, 1) if g[v][i] == w] for w in range(n)]
    there, back = {}, {}
    for k in range(1 << n):
        x = [k >> v & 1 for v in range(n)]
        s = loops([(v, x[v]) for v in range(n)], lambda e: g[e[0]][e[1]])
        there[s] = there.get(s, 0) | 1 << k
        s = loops([into[w][x[w]] for w in range(n)], lambda e: e[0])
        back[s] = back.get(s, 0) | 1 << k
    assert there.keys() == back.keys()
    print(*("%d%d" % r for r in g), len(there), *("%x:%x" % (there[s], back[s]) for s in sorted(there, key=sorted)))
swap = {}
for k in range(1 << n):
    v = [k >> i & 1 for i in range(n)]
    name, rest = label(*v[:4]), tuple(v[4:])
    for side, m in enumerate((name, {"B": "C", "C": "B"}.get(name, name))):
        swap.setdefault((m, rest), [0, 0])[side] |= 1 << k
print("second-swap", *["-"] * (n - 1), len(swap), *("%x:%x" % tuple(p) for p in swap.values()))
