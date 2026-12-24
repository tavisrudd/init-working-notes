#!/usr/bin/env python3
"""Exact checks of the statements on trading batches and runner-up forests. Standard library only.

example   The table of three owners in the introduction, with the number of trading cycles.
batches   Agents arrive as 1, ..., n and trade as soon as they can; the partition into batches must have the
          law of the cycles of a uniform permutation. Services: the groups obtained by serving 1, ..., n, each
          with the smallest set that clears itself, must have the same law. For three rules: top trading
          cycles, serial dictatorship, and a rule given by random inheritance trees.
chains    The joint law of the largest self-clearing subsets of {1}, {1,2}, ... and the final allocation is
          the same for the three rules.
squares   Top trading cycles: X = number of self-clearing sets has mean n+1; its second moment lies between
          (n+1)^2 and binom(n+3, 3), with equality exactly for equal rankings and for different favourites.
          Two sets that are not nested never have the same joint law for all tables.
tenants   Newcomers with uniformly random vacant houses and tenants with their own: the batches of newcomers.
present   Counterexample: if owners point only at houses of owners who are present, all batches are single.
forest    Women propose along fixed lists; all lists of the men, with Plackett-Luce weights 1, 2, 3, ...
          depending on the man, and with equal weights. The joint law of the matching and the runner-up map.
The program stops with an error if a check fails.
"""
import random
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial


def trading(n):
    return lambda h, m: h if h not in m else min(r for r in range(n) if r not in m)


def dictatorship(n):
    return lambda h, m: min(r for r in range(n) if r not in m)


def inheritance(n, rng):
    """Random inheritance trees: control passes on only when the controller has been matched."""
    memo = {}

    def control(h, m):
        path = ()
        while True:
            if (h, path) not in memo:
                used = {r for r, _ in path}
                memo[h, path] = rng.choice([r for r in range(n) if r not in used])
            r = memo[h, path]
            if r not in m:
                return r
            path += ((r, m[r]),)
    return control


def cycles_inside(inside, left, table, rule, role, matched, visible=None):
    """Current cycles inside a set. visible: agents whose houses may be named, or None for all."""
    agent = {r: i for i, r in enumerate(role)}
    taken, top, point = set(matched.values()), {}, {}
    for i in left if visible is None else left & visible:
        for h in table[i]:
            if h not in taken:
                j = agent[rule(h, matched)]
                if visible is None or j in visible:
                    top[i], point[i] = h, j
                    break
    found = set()
    for i in point:
        path, j = [], i
        while j not in path:
            path.append(j)
            j = point[j]
        cycle = frozenset(path[path.index(j):])
        if cycle <= inside:
            found.add(cycle)
    return found, top


def run(inside, table, rule, role):
    """Execute cycles inside a set until there is none. Returns the agents served, houses, number of cycles."""
    left, got, matched, count = set(range(len(table))), {}, {}, 0
    while left:
        found, top = cycles_inside(inside, left, table, rule, role, matched)
        if not found:
            break
        cycle = min(found, key=sorted)
        for i in cycle:
            got[i] = matched[role[i]] = top[i]
        left -= cycle
        count += 1
    return frozenset(got), got, count


def differences(sets):
    out, last = [], frozenset()
    for s in sets:
        if s != last:
            out.append(tuple(sorted(s - last)))
        last = s
    return tuple(sorted(out))


def permutation_law(n):
    law = Counter()
    for p in permutations(range(n)):
        parts, seen = [], set()
        for i in range(n):
            if i not in seen:
                c, j = set(), i
                while j not in c:
                    c.add(j)
                    j = p[j]
                seen |= c
                parts.append(tuple(sorted(c)))
        law[tuple(sorted(parts))] += 1
    return law


def subsets(n):
    return [frozenset(s) for k in range(n + 1) for s in combinations(range(n), k)]


def family(n, table, rule, role):
    return [s for s in subsets(n) if run(s, table, rule, role)[0] == s]


def representatives(n, m=None):
    """Lists of n agents over m houses: the first is the identity, the others are sorted. This meets every
    class of tables up to renaming houses and permuting the agents."""
    m = m or n
    for rest in combinations_with_replacement(list(permutations(range(m))), n - 1):
        yield (tuple(range(m)), *rest)


def example():
    names = 'ABC'
    tables = ((0, 1, 2), (0, 1, 2), (0, 2, 1)), ((0, 1, 2), (1, 0, 2), (2, 0, 1))
    laws = []
    rows = {role: [] for role in permutations(range(3))}
    for table in tables:
        law = Counter()
        for role in rows:
            sets = [run(set(range(i)), table, trading(3), role) for i in (1, 2, 3)]
            parts = differences([s[0] for s in sets])
            order = sorted(parts, key=max)
            rows[role].append(' | '.join(''.join(names[i] for i in p) for p in order) + f' ({sets[-1][2]} cycles)')
            law[parts] += 1
        laws.append(law)
    for role, row in rows.items():
        print('  houses', *(h + 1 for h in role), '  ', ';  '.join(row))
    assert laws[0] == laws[1] == permutation_law(3)


def batches(n, tables, rng):
    reference, count = permutation_law(n), 0
    for table in tables:
        joint = []
        for rule in (dictatorship(n), trading(n), inheritance(n, rng)):
            arrive, serve, law = Counter(), Counter(), Counter()
            for role in permutations(range(n)):
                largest = [run(set(range(i)), table, rule, role)[0] for i in range(1, n + 1)]
                clear = family(n, table, rule, role)
                smallest = [min((s for s in clear if s.issuperset(range(i))), key=len) for i in range(1, n + 1)]
                assert all(m <= s for m, i in zip(smallest, range(1, n + 1)) for s in clear if s.issuperset(range(i)))
                arrive[differences(largest)] += 1
                serve[differences(smallest)] += 1
                got = run(set(range(n)), table, rule, role)[1]
                law[tuple(largest), tuple(got[i] for i in range(n))] += 1
            assert arrive == reference and serve == reference
            joint.append(law)
        assert joint[0] == joint[1] == joint[2]
        count += 1
    return count


def squares(n, tables):
    count, laws = 0, {}
    for table in tables:
        clear = [family(n, table, trading(n), role) for role in permutations(range(n))]
        sizes = [len(c) for c in clear]
        f = factorial(n)
        second = sum(x * x for x in sizes)
        assert sum(sizes) == f * (n + 1)
        assert f * (n + 1) ** 2 <= second <= f * comb(n + 3, 3)
        assert (second == f * (n + 1) ** 2) == (len(set(table)) == 1)
        assert (second == f * comb(n + 3, 3)) == (len({t[0] for t in table}) == n)
        for u, v in combinations(subsets(n), 2):
            laws.setdefault((u, v), set()).add(sum(u in c and v in c for c in clear))
        count += 1
    for (u, v), values in laws.items():
        assert (len(values) == 1) == (u <= v or v <= u)
    return count


def tenants(n, t, tables):
    count = 0
    for table in tables:
        law = Counter()
        for vacant in permutations(range(n)):
            role = vacant + tuple(range(n, n + t))
            sets = [run(set(range(i)) | set(range(n, n + t)), table, trading(n + t), role)[0] for i in range(1, n + 1)]
            law[differences([s & frozenset(range(n)) for s in sets])] += 1
        assert law == permutation_law(n)
        count += 1
    return count


def present(n):
    count = 0
    for table in representatives(n):
        for role in permutations(range(n)):
            left, matched = set(range(n)), {}
            for i in range(n):
                here = left & set(range(i + 1))
                gone = 0
                while True:
                    found, top = cycles_inside(here, left, table, trading(n), role, matched, here)
                    if not found:
                        break
                    for c in found:
                        gone += len(c)
                        for j in c:
                            matched[role[j]] = top[j]
                        left -= c
                        here = here - c
                assert gone == 1
        count += 1
    return count


def propose(women, men):
    """Women propose. Returns the wife of each man and his second best proposer."""
    nxt, got, held, free = [0] * len(women), [[] for _ in men], [None] * len(men), list(range(len(women)))
    while free:
        w = free.pop()
        if nxt[w] == len(men):
            continue
        i = women[w][nxt[w]]
        nxt[w] += 1
        got[i].append(w)
        best = min(got[i], key=men[i].index)
        if best == w:
            if held[i] is not None:
                free.append(held[i])
            held[i] = w
        else:
            free.append(w)
    second = tuple(sorted(g, key=men[i].index)[1] if len(g) > 1 else None for i, g in enumerate(got))
    return tuple(held), second


def forest(nw, nm, weights, tables):
    lists = list(permutations(range(nw)))

    def chance(p, order):
        out = Fraction(1)
        for k, w in enumerate(order):
            out *= Fraction(p[w], sum(p[x] for x in order[k:]))
        return out
    prob = [{o: chance(p, o) for o in lists} for p in weights]
    count = 0
    for women in tables:
        law = Counter()
        for men in product(lists, repeat=nm):
            q = Fraction(1)
            for i, o in enumerate(men):
                q *= prob[i][o]
            law[propose(women, men)] += q
        total = Fraction(0)
        for wives in product([None, *range(nw)], repeat=nm):
            married = [w for w in wives if w is not None]
            if len(set(married)) < len(married) or len(married) != min(nw, nm):
                continue
            husband = {w: i for i, w in enumerate(wives) if w is not None}
            r = [[w for w in range(nw) if w != wives[i] and (
                w not in husband or women[w].index(i) < women[w].index(husband[w]))] for i in range(nm)]
            if any(wives[i] is None and r[i] for i in range(nm)):
                continue
            for s in product(*[x or [None] for x in r]):
                def ends(i):
                    for _ in range(nm + 1):
                        if i is None or s[i] is None:
                            return True
                        i = husband.get(s[i])
                    return False
                q = Fraction(0)
                if all(ends(i) for i in range(nm)):
                    q = Fraction(1)
                    for i in range(nm):
                        if r[i]:
                            p, sr = weights[i], sum(weights[i][w] for w in r[i])
                            q *= Fraction(p[wives[i]], p[wives[i]] + sr) * Fraction(p[s[i]], sr)
                assert law.get((wives, s), 0) == q
                total += q
        assert total == 1
        count += 1
    return count


if __name__ == '__main__':
    rng = random.Random(20261223)
    print('three owners, rankings 123 123 132, and 123 213 312:')
    example()
    for n in (1, 2, 3):
        print(f'batches, services and chains, n={n}, tables up to renaming, three rules:', batches(n, representatives(n), rng))
    some = [tuple(tuple(rng.sample(range(4), 4)) for _ in range(4)) for _ in range(60)]
    print('batches, services and chains, n=4, random tables, three rules:', batches(4, some, rng))
    for n in (2, 3):
        every = product(permutations(range(n)), repeat=n)
        print(f'squares and pairs of sets, n={n}, all tables:', squares(n, every))
    print('tenants, 2 newcomers and 1 tenant, all tables:', tenants(2, 1, product(permutations(range(3)), repeat=3)))
    print('tenants, 3 newcomers and 1 tenant, random tables:', tenants(3, 1, some))
    print('pointing at present owners only, all batches single, n=3, tables up to renaming:', present(3))
    ones = [[1] * 4] * 4
    mixed = [[1, 2, 3, 5], [4, 1, 1, 2], [1, 7, 2, 3], [2, 2, 5, 1]]
    for nw, nm in ((3, 3), (2, 3), (3, 2)):
        tables = list(representatives(nw, nm))
        for name, weights in (('equal', ones), ('unequal', mixed)):
            print(f'forest, {nw} women, {nm} men, {name} weights, lists of the women up to renaming:',
                  forest(nw, nm, weights[:nm], tables))
    print('all checks passed')
