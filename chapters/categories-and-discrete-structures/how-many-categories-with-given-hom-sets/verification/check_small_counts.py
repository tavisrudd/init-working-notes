"""Exact number of categories in which every hom-set has two elements and no two distinct objects are isomorphic, for N = 2,...,5.

By a theorem of S. Allouch (arXiv:1205.5332, Theorem 3.4) such categories with ordered objects 1..N, up to isomorphisms that fix the
objects, correspond to the sets T of ordered triples of distinct objects with
  (1) (i,j,k) in T excludes (i,k,j) in T and (j,i,k) in T;
  (2) for distinct i,j,k,l:  (i,j,l) and (i,l,k) are in T  if and only if  (j,l,k) and (i,j,k) are in T.
Printed: the number of such T, the main term of the asymptotic formula, their quotient, and the number of isomorphism classes, by Burnside's
lemma over the permutations of the objects. For N = 5 the sets are counted as extensions of those for N = 4, one representative per orbit.
Every count is a complete backtracking search with integers. Standard library only.      usage: check_small_counts.py"""
from itertools import permutations
from math import comb, factorial


def equations(n):
    """Pairs (p, q) of sets of triples: all of p lies in T if and only if all of q does; q = None means that p does not lie in T."""
    found = []
    for i, j, k in permutations(range(n), 3):
        found += [(((i, j, k), (i, k, j)), None), (((i, j, k), (j, i, k)), None)]
    for i, j, k, l in permutations(range(n), 4):
        found.append((((i, j, l), (i, l, k)), ((j, l, k), (i, j, k))))
    return found


def solve(n, fixed, merge, collect=None):
    """Number of T that agree with the dictionary fixed {triple: bool}, where merge maps each triple to the representative that decides it."""
    order = []
    for t in sorted(permutations(range(n), 3), key=lambda t: (max(t), t)):
        if merge(t) not in order and t not in fixed:
            order.append(merge(t))
    place = {v: k for k, v in enumerate(order)}
    todo = [[] for _ in order]
    for p, q in equations(n):
        sides = []
        for side in (p, q):
            mask = 0
            if side is None:
                sides.append(None)
                continue
            for t in side:
                if t in fixed:
                    if not fixed[t]:
                        mask = None
                        break
                else:
                    mask |= 1 << place[merge(t)]
            sides.append(mask)
        a, b = sides
        if a == b:
            continue
        if a is None:
            a, b = b, a
        last = max(m.bit_length() for m in (a, b) if m is not None) - 1
        if last < 0:                       # a fixed contradiction
            return 0
        if (a, b) not in todo[last]:
            todo[last].append((a, b))
    end = len(order)

    def search(k, state):
        if k == end:
            if collect is not None:
                collect.append({t: bool(state >> place[merge(t)] & 1) for t in permutations(range(n), 3)})
            return 1
        total = 0
        for new in (state, state | 1 << k):
            for a, b in todo[k]:
                if (new & a == a) != (b is not None and new & b == b):
                    break
            else:
                total += search(k + 1, new)
        return total
    return search(0, 0)


def orbits(n, solutions):
    """One representative of each orbit of the permutations of the objects, with the size of the orbit."""
    left, found = {frozenset(t for t in s if s[t]) for s in solutions}, []
    while left:
        one = min(left, key=sorted)
        orbit = {frozenset(tuple(p[x] for x in t) for t in one) for p in permutations(range(n))}
        assert orbit <= left
        left -= orbit
        found.append((one, len(orbit)))
    return found


def ordered(n):
    if n < 5:
        return solve(n, {}, lambda t: t)
    smaller = []
    solve(n - 1, {}, lambda t: t, smaller)
    return sum(size * solve(n, {t: t in one for t in permutations(range(n - 1), 3)}, lambda t: t)
               for one, size in orbits(n - 1, smaller))


def classes(n, identity):
    """Burnside: mean number of T fixed by a permutation; one permutation for each cycle type."""
    types = {}
    for p in permutations(range(n)):
        seen, lengths = set(), []
        for x in range(n):
            size = 0
            while x not in seen:
                seen.add(x)
                x, size = p[x], size + 1
            lengths += [size] if size else []
        types.setdefault(tuple(sorted(lengths)), []).append(p)
    total = 0
    for lengths, perms in types.items():
        p = perms[0]

        def merge(t):
            orbit = [t]
            while (t := tuple(p[x] for x in t)) != orbit[0]:
                orbit.append(t)
            return min(orbit)
        total += len(perms) * (identity if max(lengths) == 1 else solve(n, {}, merge))
    assert total % factorial(n) == 0
    return total // factorial(n)


for n in range(2, 6):
    k, number = n // 2, ordered(n)
    main = comb(n, k) * 2 ** (k * (n - k) * (n - 2)) // (2 if n % 2 == 0 else 1)
    print(f'N={n}: {number} with ordered objects, main term {main}, quotient {number / main:.3f}, {classes(n, number)} isomorphism classes')
print('all counts complete')
