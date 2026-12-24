#!/usr/bin/env python3
"""Exact checks of the statements on self-clearing sets under top trading cycles. Standard library only.

definition  n = 3, all 216 tables: the sets that clear themselves, found by trying every order of
            execution from the definition, are those that a greedy run inside the set removes.
both laws   n = 1..4, every table up to renaming owners and houses, all endowments: every set of k
            owners clears itself for n!/C(n,k) endowments, and for every owner a the number left
            once all cycles avoiding a are executed takes each value 1..n for (n-1)! endowments.
            n = 5: the same for a few random tables.
example     the table of three owners who want the same house, and the counterexample for unions of
            trading cycles.
The program stops with an error if a check fails.
"""
import random
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial


def current_cycles(left, lists, owner):
    """Current cycles, as sorted tuples of owners, of the market with the owners in left."""
    point = {i: next(owner[h] for h in lists[i] if owner[h] in left) for i in left}
    found = set()
    for i in left:
        path, j = [], i
        while j not in path:
            path.append(j)
            j = point[j]
        found.add(tuple(sorted(path[path.index(j):])))
    return found


def run(inside, lists, owner):
    """Execute cycles contained in inside until there is none. Returns the cycles, in order."""
    left, done = set(range(len(lists))), []
    while left:
        now = [c for c in current_cycles(left, lists, owner) if inside.issuperset(c)]
        if not now:
            break
        done.append(min(now))
        left -= set(done[-1])
    return done


def reachable(left, lists, owner, gone, out):
    """From the definition: every set that some sequence of cycles removes."""
    out.add(gone)
    for c in current_cycles(left, lists, owner) if left else ():
        reachable(left - set(c), lists, owner, gone | set(c), out)


def subsets(n):
    return [frozenset(s) for k in range(n + 1) for s in combinations(range(n), k)]


def owners_of(endowment):
    return {h: i for i, h in enumerate(endowment)}


def definition():
    count = 0
    for lists in product(permutations(range(3)), repeat=3):
        for endowment in permutations(range(3)):
            owner, out = owners_of(endowment), set()
            reachable(frozenset(range(3)), lists, owner, frozenset(), out)
            greedy = {s for s in subsets(3) if sum(map(len, run(s, lists, owner))) == len(s)}
            assert out == greedy
        count += 1
    return count


def both_laws(n, tables):
    count = 0
    for lists in tables:
        clears, left = Counter(), Counter()
        for endowment in permutations(range(n)):
            owner = owners_of(endowment)
            for s in subsets(n):
                removed = sum(map(len, run(s, lists, owner)))
                clears[s] += removed == len(s)
                if len(s) == n - 1:
                    left[s, n - removed] += 1
        assert all(clears[s] * comb(n, len(s)) == factorial(n) for s in subsets(n))
        assert all(left[s, k] == factorial(n - 1)
                   for s in subsets(n) if len(s) == n - 1 for k in range(1, n + 1))
        count += 1
    return count


def representatives(n):
    """One table at least from each class: the first list is the identity, the others are sorted."""
    first = tuple(range(n))
    for rest in combinations_with_replacement(list(permutations(range(n))), n - 1):
        yield (first, *rest)


def example():
    lists, names = ((0, 1, 2), (0, 1, 2), (0, 2, 1)), 'ABC'
    alone = 0
    for endowment in permutations(range(3)):
        owner = owners_of(endowment)
        groups = [''.join(names[i] for i in sorted(s)) for s in subsets(3)
                  if 0 < len(s) < 3 and sum(map(len, run(s, lists, owner))) == len(s)]
        left = [3 - sum(map(len, run(set(range(3)) - {a}, lists, owner))) for a in range(3)]
        alone += (0,) in run(set(range(3)), lists, owner)
        print('  houses', *(h + 1 for h in endowment), ' groups', ' '.join(groups), ' left', *left)
    print('  Ann is a trading cycle by herself in', alone, 'of 6')
    union = clears = 0
    for endowment in permutations(range(2)):
        owner = owners_of(endowment)
        union += (0,) in run({0, 1}, ((0, 1), (0, 1)), owner)
        clears += bool(run({0}, ((0, 1), (0, 1)), owner))
    assert (union, clears) == (2, 1)
    print('two owners, equal rankings: owner 1 is a trading cycle in', union, 'of 2, clears herself in', clears)


if __name__ == '__main__':
    print('definition, n=3, tables:', definition())
    for n in range(1, 5):
        print(f'both laws, n={n}, tables up to renaming:', both_laws(n, representatives(n)))
    rng = random.Random(20261223)
    print('both laws, n=5, random tables:',
          both_laws(5, [tuple(tuple(rng.sample(range(5), 5)) for _ in range(5)) for _ in range(20)]))
    print('three owners, rankings 123, 123, 132:')
    example()
    print('all checks passed')
