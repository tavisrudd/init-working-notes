"""All lost boards of side 2 and 3: causes and responsibilities from the definitions, exactly.

Sites are (a, b) with 0 <= a, b < L; neighbours differ by (1,0), (0,1), (1,-1) or the negatives. The board is won when an
open path joins the column a = 0 to the column a = L-1. A configuration is the bit set of its open sites.

Blocks are found as the inclusion-minimal sets of flips that change the outcome (all subsets are tried, so flips of open sites
are included). The least size of a set T with i in T, f(x^T) = 1 and f(x^(T-i)) = 0 is one more than the Hamming distance from
x to the configurations in which i decides the outcome; it is found by breadth-first search.
Checked for every lost board: the sites in blocks are the sites on chordless closed paths from top to bottom; the sites that
have a set T are the closed ones; and 2 * (closed sites) = (L^2 * lost boards) + (but-for causes), summed over the lost boards.
Printed: means over the lost boards as fractions, and the board of the example in the introduction.
Run: python3 -B boards.py     (exact, standard library, a few seconds)
"""
from collections import deque
from fractions import Fraction as F

STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))


def board(L):
    n = L * L
    near = [[(a + x) * L + b + y for x, y in STEPS if 0 <= a + x < L and 0 <= b + y < L] for a in range(L) for b in range(L)]

    def won(x):
        todo = [v for v in range(L) if x >> v & 1]
        seen = set(todo)
        while todo:
            v = todo.pop()
            if v >= n - L:
                return True
            for w in near[v]:
                if x >> w & 1 and w not in seen:
                    seen.add(w)
                    todo.append(w)
        return False
    return n, near, [won(x) for x in range(1 << n)]


def distances(n, f):
    """For each site i and configuration x, the distance from x to the configurations in which i decides f."""
    table = []
    for i in range(n):
        bit = 1 << i
        far = [-1] * (1 << n)
        todo = deque(x for x in range(1 << n) if f[x | bit] and not f[x & ~bit])
        for x in todo:
            far[x] = 0
        while todo:
            x = todo.popleft()
            for j in range(n):
                y = x ^ (1 << j)
                if far[y] < 0:
                    far[y] = far[x] + 1
                    todo.append(y)
        table.append(far)
    return table


def chordless(L, near, closed):
    """The sites on closed paths from top to bottom without chords, with one site at the top and one at the bottom."""
    found = set()

    def extend(path, banned):
        v = path[-1]
        if v % L == 0:
            found.update(path)
            return
        for w in near[v]:
            if closed >> w & 1 and w not in banned and w not in path and w % L != L - 1:
                extend(path + [w], banned | set(near[v]))
    for a in range(L):
        v = a * L + L - 1
        if closed >> v & 1:
            extend([v], set())
    return found


def causes(L, n, f, far, sets, x):
    """Least block size and least size of T for each site, 0 if there is none."""
    blocks = []
    for t in sets:                      # by increasing size, so the minimal sets come first
        if f[x ^ t] and not any(t & s == s for s in blocks):
            blocks.append(t)
    mod = [min((s.bit_count() for s in blocks if s >> i & 1), default=0) for i in range(n)]
    org = [far[i][x] + 1 if not x >> i & 1 else 0 for i in range(n)]
    # an open site has no set T: with i in T it would be open without the flip of i and closed with it
    return mod, org


for L in (2, 3):
    n, near, f = board(L)
    far = distances(n, f)
    sets = sorted(range(1, 1 << n), key=int.bit_count)
    lost = [x for x in range(1 << n) if not f[x]]
    assert 2 * len(lost) == 1 << n
    count = {name: F(0) for name in ('but-for', 'modified', 'original', 'R modified', 'R original')}
    for x in lost:
        mod, org = causes(L, n, f, far, sets, x)
        assert {i for i in range(n) if mod[i]} == chordless(L, near, (1 << n) - 1 & ~x)
        assert all(0 < org[i] and (not mod[i] or org[i] <= mod[i]) for i in range(n) if not x >> i & 1)
        assert not any(mod[i] for i in range(n) if x >> i & 1)
        count['but-for'] += mod.count(1)
        count['modified'] += sum(1 for k in mod if k)
        count['original'] += sum(1 for k in org if k)
        count['R modified'] += sum(F(1, k) for k in mod if k)
        count['R original'] += sum(F(1, k) for k in org if k)
    assert 2 * count['original'] == n * len(lost) + count['but-for']
    print(f'L={L}, {len(lost)} lost boards, means:', ', '.join(f'{name} {value / len(lost)}' for name, value in count.items()))
    if L == 3:
        closed = [(0, 2), (1, 1), (1, 0), (2, 0), (2, 2)]
        x = (1 << n) - 1 - sum(1 << (a * L + b) for a, b in closed)
        mod, org = causes(L, n, f, far, sets, x)
        print('example, closed sites with least block and least T:', ', '.join(f'{(a, b)} {mod[a * L + b] or "none"} {org[a * L + b]}' for a, b in closed))
print('all checks passed')
