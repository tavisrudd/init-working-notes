"""Recount of the census for n = 2, 3, 4 by another method, compared with the recorded output runs/census.txt.

Every labelled machine f: Y x {0,1} -> Y is treated, for n = 4 one from each class under relabelling the states, with its number of
labellings. The equations for theta come from one linear system over Q in theta and a potential on the pairs of distinct states: for
each step (a,b) -> (f_s(a), f_s(b)) inside a strongly connected set of pairs,
    potential(next) - potential(a,b) + sign(s) (theta(a) - theta(b)) = 0,   sign(0) = 1, sign(1) = -1.
Eliminating the potentials leaves the equations of B. Standard library only.
"""
import itertools
import math
from fractions import Fraction


def eliminate(rows):
    basis = []
    for row in rows:
        row = [Fraction(x) for x in row]
        for p, b in basis:
            if row[p]:
                c = row[p]
                row = [x - c * y for x, y in zip(row, b)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is None:
            continue
        row = [x / row[p] for x in row]
        basis = [(q, [x - b[p] * y for x, y in zip(b, row)] if b[p] else b) for q, b in basis] + [(p, row)]
    return basis


def reachable(start, step):
    seen, stack = {start}, [start]
    while stack:
        a = stack.pop()
        for b in step(a):
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return seen


def analyse(f, n):
    pairs = [(a, b) for a in range(n) for b in range(n) if a != b]
    index = {q: i for i, q in enumerate(pairs)}
    nxt = lambda q, s: (f[s][q[0]], f[s][q[1]])
    reach = {q: reachable(q, lambda a: [z for z in (nxt(a, 0), nxt(a, 1)) if z in index]) for q in pairs}
    rows, cycle = [], False
    for q in pairs:
        for s in (0, 1):
            z = nxt(q, s)
            if z in index and q in reach[z]:
                cycle = True
                row = [0] * (len(pairs) + n)
                row[index[z]] += 1
                row[index[q]] -= 1
                row[len(pairs) + q[0]] += 1 - 2 * s
                row[len(pairs) + q[1]] -= 1 - 2 * s
                rows.append(row)
    equations = [(p - len(pairs), r[len(pairs):]) for p, r in eliminate(rows) if p >= len(pairs)]

    def same(x, y):
        v = [Fraction((i == x) - (i == y)) for i in range(n)]
        for p, b in equations:
            c = v[p]
            v = [a - c * d for a, d in zip(v, b)]
        return not any(v)

    classes = [next(x for x in range(y + 1) if x == y or same(x, y)) for y in range(n)]
    while True:
        key = [(classes[y], classes[f[0][y]], classes[f[1][y]]) for y in range(n)]
        new = [key.index(k) for k in key]
        if new == classes:
            break
        classes = new
    sync = all(any(z not in index for q2 in reach[q] for z in (nxt(q2, 0), nxt(q2, 1))) for q in pairs)
    separated = classes == list(range(n))
    return [1, sync, not cycle, separated, len(equations) == n - 1, separated and not sync]


def main():
    recorded = dict(line.split(' ', 1) for line in open('runs/census.txt').read().splitlines())
    names = ['strong', 'sync', 'definite', 'open', 'iidonly', 'open_not_sync']
    for n in (2, 3, 4):
        total = [0] * 6
        relabel = list(itertools.permutations(range(n)))
        for f in itertools.product(itertools.product(range(n), repeat=n), repeat=2):
            images = [tuple(tuple(g[f[s][g.index(y)]] for y in range(n)) for s in (0, 1)) for g in relabel]
            if min(images) != f:
                continue
            if not all(len(reachable(y, lambda a: (f[0][a], f[1][a]))) == n for y in range(n)):
                continue
            weight = math.factorial(n) // images.count(f)
            total = [t + weight * x for t, x in zip(total, analyse(f, n))]
        line = 'labelled: ' + ' '.join(f'{k} {t}' for k, t in zip(names, total))
        print(f'n={n}', line)
        assert recorded[f'n={n}'] == line
    print('agrees with runs/census.txt')


main()
