"""Every set of surveys about three yes/no facts, however many surveys: it always fits if and only if it reduces.

python3 -B three_facts.py           writes one line for each irredundant set of records, up to symmetry
python3 -B three_facts.py --check   reads runs/three_facts.txt and proves the statement from it

A record is a subcube, written with 0, 1 and * for the answers to the three facts.  A set of surveys matters only through its set of records, and a
record that is a disjoint union of others can be left out (first reduction).  What remains is unique, and the remainder of F + T is that of
(remainder of F) + T.  So all sets of surveys are reached by adding one survey at a time to remainders, up to the 48 symmetries of the cube.
A line is one of
  records ; reduces                                 the two reductions lead to disjoint records, so the set always fits
  records ; mu m_000 ... m_111 ; f c_1 ... c_r      a signed law mu, nonnegative on every record, and f = sum of c_i times the i-th record,
                                                    nonnegative on every type, with sum of f*mu negative: no population has the values of mu
The check rebuilds the list by the closure above, compares it with the lines, runs the reductions or tests mu and f.  Integer arithmetic, standard library.
"""
import sys
from fractions import Fraction
from itertools import combinations, permutations, product

OUT = 'runs/three_facts.txt'
CELLS = [''.join(c) for c in product('01*', repeat=3)]
MASK = {c: sum(1 << i for i in range(8) if all(x in ('*', y) for x, y in zip(c, f'{i:03b}'))) for c in CELLS}


def trees(c='***'):
    """the sets of leaves of all decision trees below the record c"""
    out = {frozenset([c])}
    for i in range(3):
        if c[i] == '*':
            out |= {a | b for a in trees(c[:i] + '0' + c[i + 1:]) for b in trees(c[:i] + '1' + c[i + 1:])}
    return out


def tiled(m, parts):
    low = m & -m
    return not m or any(p & low and not p & ~m and tiled(m & ~p, parts) for p in parts)


def remainder(F):
    return frozenset(c for c in F if not tiled(MASK[c], [MASK[d] for d in F if d != c]))


SYMMETRIES = [{c: ''.join(c[p[i]] if c[p[i]] == '*' else str(int(c[p[i]]) ^ s[i]) for i in range(3)) for c in CELLS}
              for p in permutations(range(3)) for s in product((0, 1), repeat=3)]


def closure():
    memo, seen, T = {}, {}, trees()

    def name(F):
        if F not in memo:
            G = remainder(F)
            memo[F] = min(tuple(sorted(g[c] for c in G)) for g in SYMMETRIES)
        return memo[F]
    todo = [name(t) for t in T]
    while todo:
        k = todo.pop()
        if k not in seen:
            seen[k] = True
            todo += {name(frozenset(k) | t) for t in T}
    return sorted(seen, key=lambda k: (len(k), k))


def reduces(F):
    while True:
        F = remainder(F)
        if not any(MASK[c] & MASK[d] for c, d in combinations(F, 2)):
            return True
        for c, i in product(sorted(F), range(3)):
            if c[i] == '0' and (d := c[:i] + '1' + c[i + 1:]) in F:
                whole = c[:i] + '*' + c[i + 1:]
                if all(e[i] == '*' or not MASK[e] & MASK[whole] for e in F - {c, d}):
                    F = F - {c, d} | {whole}
                    break
        else:
            return False


def combination(f, F):
    """integers c and s > 0 with s*f = sum of c_i times the i-th record of F, or None"""
    rows = [[Fraction(MASK[c] >> p & 1) for c in F] + [Fraction(f[p])] for p in range(8)]
    at = []
    for j in range(len(F)):
        k = next((k for k in range(len(at), 8) if rows[k][j]), None)
        if k is None:
            continue
        r = len(at)
        rows[r], rows[k] = rows[k], rows[r]
        rows[r] = [x / rows[r][j] for x in rows[r]]
        rows = [row if n == r else [x - row[j] * y for x, y in zip(row, rows[r])] for n, row in enumerate(rows)]
        at.append(j)
    if any(row[-1] for row in rows[len(at):]):
        return None
    s = 1
    for row in rows:
        s *= row[-1].denominator
    c = [0] * len(F)
    for r, j in enumerate(at):
        c[j] = int(rows[r][-1] * s)
    return c


def conflict(F, laws, candidates):
    fair = [mu for mu, value in laws if all(value[c] >= 0 for c in F)]
    for f in candidates:
        mu = next((mu for mu in fair if sum(x * y for x, y in zip(f, mu)) < 0), None)
        if mu and (c := combination(f, F)):
            return mu, c


if __name__ == '__main__':
    if sys.argv[1:] == ['--check']:
        rows = [t.strip().split(' ; ') for t in open(OUT)]
        assert [tuple(r[0].split()) for r in rows] == closure()
        good = 0
        for r in rows:
            F = r[0].split()
            if r[1] == 'reduces':
                assert reduces(frozenset(F))
                good += 1
                continue
            assert not reduces(frozenset(F))
            mu, c = [int(x) for x in r[1].split()[1:]], [int(x) for x in r[2].split()[1:]]
            f = [sum(a for a, e in zip(c, F) if MASK[e] >> p & 1) for p in range(8)]
            assert all(sum(mu[p] for p in range(8) if MASK[e] >> p & 1) >= 0 for e in F)
            assert min(f) >= 0 and sum(x * y for x, y in zip(f, mu)) < 0
        print(f'{len(trees())} surveys, {len(rows)} irredundant sets of records up to symmetry: {good} reduce and always fit, {len(rows) - good} do neither')
    else:
        laws = sorted((m for m in product((-1, 0, 1), repeat=8) if min(m) < 0), key=lambda m: (sum(map(abs, m)), m))
        laws = [(m, {c: sum(m[p] for p in range(8) if MASK[c] >> p & 1) for c in CELLS}) for m in laws]
        candidates = sorted((f for f in product((0, 1, 2), repeat=8) if any(f)), key=lambda f: (sum(f), f))
        for k in closure():
            if reduces(frozenset(k)):
                print(' '.join(k), '; reduces')
            else:
                mu, c = conflict(k, laws, candidates)
                print(' '.join(k), '; mu', *mu, '; f', *c)
