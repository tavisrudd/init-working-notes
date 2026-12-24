"""Exact rational check that the stack sampler has no bias, even when rounds with too few samples are thrown away.

For small connected graphs, weights D, pair laws Q and arbitrary positive rescalings p, every filling of finite stacks is enumerated.
A mark at x is "ground" with probability g_x/(g_x + Q(x)/2), g_x = theta p_x, and otherwise a sample at x: the pair {x,y} with
probability Q(x,y)/Q(x); it says "go to y" if y wins (probability D_y/(D_x+D_y)) and an independent coin of chance min(1, p_x/p_y)
shows heads, and "stay" otherwise. For the listed vectors K of stack depths the program computes the exact law of
(round completes within the depths, one single vertex next to the ground, that vertex) and tests that it is proportional to D.
It tests this also given each possible number of marks that are not to the ground, which is what a bound for the number of samples depends on.
As a contrast it does the same for a biased rule: one walk from vertex 0, run until ground, output the last vertex.

Second part: the same for the rule of footnote 2 of arXiv:2211.12868 on a general tree: one duel per edge, accept if all point to one vertex.
Usage: python3 check_exact.py ; about a second; prints one line per case and "ALL EXACT" at the end.
"""
from fractions import Fraction as F
from itertools import product


def marks(x, n, D, Q, p, theta):
    qx = sum(Q.get(frozenset((x, y)), F(0)) for y in range(n) if y != x)
    tot = theta * p[x] + qx / 2
    out = [('g', theta * p[x] / tot)]
    stay = F(1) - theta * p[x] / tot
    for y in range(n):
        q = Q.get(frozenset((x, y)), F(0)) if y != x else F(0)
        if q:
            w = q / 2 / tot * D[y] / (D[x] + D[y]) * min(F(1), p[x] / p[y])
            out.append((y, w))
            stay -= w
    out.append((x, stay))
    return out


def run(n, stacks):
    pos = [0] * n
    done = [False] * n
    parent = [None] * n
    for s in range(n):
        u = s
        while u != 'g' and not done[u]:
            if pos[u] >= len(stacks[u]):
                return None
            parent[u] = stacks[u][pos[u]]
            pos[u] += 1
            u = parent[u]
        u = s
        while u != 'g' and not done[u]:
            done[u] = True
            u = parent[u]
    roots = [x for x in range(n) if parent[x] == 'g']
    return roots


def law(n, D, Q, p, theta, K):
    ms = [marks(x, n, D, Q, p, theta) for x in range(n)]
    slots = [x for x in range(n) for _ in range(K[x])]
    good = [F(0)] * n
    walk = [F(0)] * n
    by_number = {}
    for choice in product(*[ms[x] for x in slots]):
        w = F(1)
        stacks = [[] for _ in range(n)]
        for x, (m, q) in zip(slots, choice):
            stacks[x].append(m)
            w *= q
        if not w:
            continue
        r = run(n, stacks)
        if r is not None and len(r) == 1:
            good[r[0]] += w
            by_number.setdefault(sum(m != 'g' for m in choice), [F(0)] * n)[r[0]] += w
        pos = [0] * n
        u, lastv = 0, 0
        while u != 'g' and pos[u] < K[u]:
            lastv = u
            pos[u] += 1
            u = stacks[u][pos[u] - 1]
        if u == 'g':
            walk[lastv] += w
    return good, walk, by_number


def prop(v, D):
    return sum(v) > 0 and all(v[i] * D[0] == v[0] * D[i] for i in range(len(D)))


E = lambda *e: frozenset(e)
cases = [
    ('path 3', 3, [F(1), F(2), F(5)], {E(0, 1): F(1, 3), E(1, 2): F(2, 3)}, [F(1), F(3), F(2)], F(1, 4),
     [(1, 1, 1), (2, 2, 2), (3, 2, 1), (1, 3, 2), (3, 3, 2)]),
    ('triangle', 3, [F(2), F(3), F(7)], {E(0, 1): F(1, 2), E(1, 2): F(1, 3), E(0, 2): F(1, 6)}, [F(2), F(1), F(5)], F(1, 5),
     [(1, 1, 1), (2, 2, 2), (3, 1, 2), (2, 3, 2)]),
    ('path 4, two modes', 4, [F(4), F(1), F(1), F(3)], {E(0, 1): F(1, 3), E(1, 2): F(1, 3), E(2, 3): F(1, 3)}, [F(3), F(1), F(2), F(3)], F(1, 6),
     [(1, 1, 1, 1), (2, 2, 2, 1), (1, 2, 2, 2), (2, 2, 2, 2)]),
    ('star 4', 4, [F(1), F(2), F(3), F(4)], {E(0, 1): F(1, 2), E(0, 2): F(1, 4), E(0, 3): F(1, 4)}, [F(1), F(1), F(1), F(1)], F(1, 3),
     [(1, 1, 1, 1), (2, 2, 1, 2), (3, 1, 1, 1)]),
]
ok = True
for name, n, D, Q, p, th, Ks in cases:
    for K in Ks:
        good, walk, by_number = law(n, D, Q, p, th, K)
        e = prop(good, D) and all(prop(v, D) for v in by_number.values())
        ok &= e
        print(f'{name:18s} depths {K}: success {float(sum(good)):.4f}, law proportional to D, also given the number of samples: {e}; single walk with the same stacks: {prop(walk, D)}')

print('footnote 2 on trees: one duel per edge, accept if one vertex is reached from all')
for name, n, D, edges in [('path 3', 3, [F(1), F(2), F(5)], [(0, 1), (1, 2)]), ('path 4', 4, [F(4), F(1), F(1), F(3)], [(0, 1), (1, 2), (2, 3)]),
                          ('star 5', 5, [F(1), F(2), F(3), F(4), F(5)], [(0, 1), (0, 2), (0, 3), (0, 4)])]:
    out = [F(0)] * n
    for wins in product((0, 1), repeat=len(edges)):
        w = F(1)
        lost = [0] * n
        for (a, b), k in zip(edges, wins):
            win, lose = (a, b) if k == 0 else (b, a)
            w *= D[win] / (D[a] + D[b])
            lost[lose] += 1
        if max(lost) == 1 and lost.count(0) == 1:
            out[lost.index(0)] += w
    e = prop(out, D)
    ok &= e
    print(f'{name:18s} acceptance {sum(out)}, law proportional to D: {e}')
print('ALL EXACT' if ok else 'FAILURE')
