"""Controls for the tables and lists that the chapter proves by hand. Standard library, exact integers, some seconds.

1. The tables of the introduction: orders for m = 2 by listing all choices of dividers, the array 5,0,5,0 on five balls, and that it
   cannot be continued to six balls.
2. The complete lists of integer sequences that pass on 20 points, for m = 1 to 4, by adding one point at a time. They are the
   beginnings of the sequences listed in the chapter. Also L(1) = 3 and L(2) = 5.
3. Three labels and m = 4: the thirty systems have nonnegative entries for all counts with sum at most 12 and fit together.
4. The recurrence for the differences b_i, on all sequences of item 2.
5. The bound for the coefficients, on all systems of items 2 and 3."""
from itertools import combinations, product
from math import comb, prod

def order(p, c): return prod(comb(q - 1 + x, x) if q else int(x == 0) for q, x in zip(p, c))
def vectors(total, parts):
    if parts == 1: yield (total,); return
    for x in range(total + 1):
        for rest in vectors(total - x, parts - 1): yield (x,) + rest
def fits(F, m, n, size):
    """nonnegative, F(0) = 1, and (m+|c|+1) F(c) = sum (c_i+1) F(c+e_i) for |c| < size"""
    up = lambda c, i: c[:i] + (c[i] + 1,) + c[i + 1:]
    return F((0,) * (n + 1)) == 1 and all(F(c) >= 0 for s in range(size + 1) for c in vectors(s, n + 1)) and all(
        (m + s + 1) * F(c) == sum((c[i] + 1) * F(up(c, i)) for i in range(n + 1)) for s in range(size) for c in vectors(s, n + 1))

# 1
for red in range(4):                                  # gaps 0..red-1 are red, the others blue
    for balls in range(2, 9):
        count = {}
        for S in combinations(range(balls), 2):
            r = sum(sum(s < b for s in S) < red for b in range(balls) if b not in S)
            count[r, balls - 2 - r] = count.get((r, balls - 2 - r), 0) + 1
        assert all(count.get(c, 0) == order((red, 3 - red), c) for c in vectors(balls - 2, 2))
def table(m, k, I):                                   # h_0..h_I on m+I points
    return [sum((-1) ** (i - j) * comb(i, j) * k[i] * comb(m + I, m + i) for i in range(j, I + 1)) for j in range(I + 1)]
assert [table(2, (1, 1, 1, 0), I) for I in range(4)] == [[1], [2, 1], [3, 2, 1], [5, 0, 5, 0]]
assert all(min(table(2, (1, 1, 1, 0, x), 4)) < 0 for x in range(16))
assert table(2, (1, 1, 1, 1), 3) == [4, 3, 2, 1]
print('1 tables of the introduction: ok')

# 2 and 4
def longer(m, ks):
    out = []
    for k in ks:
        I = len(k); h = table(m, k + (0,), I); lo, hi = 0, comb(m + I, m)
        for j in range(I + 1):
            if (I - j) % 2 == 0: lo = max(lo, -(h[j] // comb(I, j)))
            else: hi = min(hi, h[j] // comb(I, j))
        out += [k + (v,) for v in range(lo, hi + 1)]
    return out
LISTS = {1: [], 2: [], 3: [(1, -1, 1)], 4: [(1, -1, 1, 0), (0, 1, -1, 1)]}
systems = []
for m, extra in LISTS.items():
    ks, last = [(1,)], 0
    for I in range(1, 21 - m):
        ks = longer(m, ks)
        if any(k[1] == 1 and set(k) != {1} for k in ks): last = m + I
    vectors_a = [tuple(int(l == j) for l in range(m)) for j in range(m)] + extra
    n = 21 - m
    want = [(1,) + (0,) * (n - 1), tuple(comb(m + i, i) for i in range(n))]
    want += [tuple(sum(a[l] * comb(l + i, i) for l in range(m)) for i in range(n)) for a in vectors_a]
    assert sorted(ks) == sorted(want)
    systems += [(m, {(l + 1, m - l): x for l, x in enumerate(a) if x}) for a in vectors_a]
    if m < 3: assert last == {1: 3, 2: 5}[m]
    print(f'2 m={m}: {len(ks)} sequences pass on 20 points, the listed ones' + (f'; L({m})={last}' if m < 3 else ''))
    for k in ks:
        for i in range(1, n):
            b = sum((-1) ** (i - l) * comb(m + 1, i - l) * k[l] for l in range(i + 1)); h = table(m, k[:i + 1], i)
            assert i * comb(m + i, m) * b == sum((-1) ** s * s * comb(m + 1, s) * h[i - s] for s in range(1, min(i, m + 1) + 1))
assert all(2 * (1 + 0) + (i - j) ** 2 + i + j == 2 * (order((3, 1), (i, j)) - order((2, 2), (i, j)) + order((1, 3), (i, j)))
           for i, j in product(range(12), repeat=2))
print('4 recurrence: ok')

# 3
three = [{p: 1} for p in vectors(5, 3)]
for i in range(3):
    j, l = (x for x in range(3) if x != i)
    def at(x, y, z): v = [0] * 3; v[j], v[l], v[i] = x, y, z; return tuple(v)
    three.append({at(3, 1, 1): 1, at(2, 2, 1): -1, at(1, 3, 1): 1})
    three += [{at(1, 4, 0): 1, at(2, 3, 0): -1, at(3, 2, 0): 1}, {at(2, 3, 0): 1, at(3, 2, 0): -1, at(4, 1, 0): 1}]
assert len(three) == 30 and all(fits(lambda c: sum(x * order(p, c) for p, x in a.items()), 4, 2, 12) for a in three)
assert sum(all(min(p) > 0 for p in a) for a in three) == 9
print('3 three labels, m=4: 30 systems, 9 of them with all labels: ok')

# 5
for m, a in systems + [(4, a) for a in three]:
    for p, x in a.items(): assert abs(x) <= 2 ** ((len(p) + 1) * (m + 1)) * prod(comb(m + 2, q) for q in p)
print('5 bound for the coefficients: ok')
