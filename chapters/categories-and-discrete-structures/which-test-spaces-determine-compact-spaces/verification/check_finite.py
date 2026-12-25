"""Exact check of the finite form (the chain 0 < 1 < 2) and of the finite test spaces. Standard library only. No proof uses it.

A functional is a function phi: K^n -> K with phi(m o f) = m(phi(f)) for all m in a set M of self-maps of K. All functionals are found by
exhaustive search with propagation: fixing phi(f) fixes phi(m o f) for all m in M.
1. K = 3, M the ten increasing maps, n = 0..4. For every set M of self-maps of 3 that is closed under composition and contains the ten,
   the functionals that commute with M are selected. Their number is compared with the number of families of subsets named in the
   proposition, which are enumerated separately, and the map from functionals to families is checked to be a bijection.
2. M all self-maps of a set K with 1, 2, 3 or 4 points, n = 0..3: the values of the finite test spaces.
Exit code 1 if a check fails."""
import itertools
import sys

failures = 0


def claim(text, ok):
    global failures
    failures += not ok
    print('ok ' if ok else 'BAD', text, flush=True)


def functionals(k, M, n):
    """all phi: k^n -> k that commute with M, as dictionaries"""
    maps = list(itertools.product(range(k), repeat=n))
    images = {f: [(m, tuple(m[a] for a in f)) for m in M] for f in maps}

    def assign(phi, f, value):
        """extend phi by phi(f) = value and its consequences; None on a contradiction"""
        phi, todo = dict(phi), [(f, value)]
        while todo:
            g, a = todo.pop()
            if g in phi:
                if phi[g] != a:
                    return None
                continue
            phi[g] = a
            todo += [(h, m[a]) for m, h in images[g]]
        return phi

    found, stack = [], [{}]
    while stack:
        phi = stack.pop()
        free = next((f for f in maps if f not in phi), None)
        if free is None:
            found.append(phi)
        else:
            stack += [new for a in range(k) if (new := assign(phi, free, a)) is not None]
    return found


def closure(S):
    S = set(S)
    while True:
        more = {tuple(a[b[i]] for i in range(3)) for a in S for b in S} - S
        if not more:
            return frozenset(S)
        S |= more


def families(n):
    """nonempty families of nonempty subsets of n points, closed under enlargement; subsets and families are bit masks"""
    N, out = 1 << n, []

    def grow(family, a):                        # decide subsets from the largest mask down
        if a == 0:
            if family >> (N - 1) & 1:
                out.append(family)              # the empty set stays out
            return
        grow(family, a - 1)
        if all(family >> (a | 1 << i) & 1 for i in range(n) if not a >> i & 1):
            grow(family | 1 << a, a - 1)
    if n:
        grow(0, N - 1)
    return out


def selfdual(F, n):
    N = 1 << n
    return all((F >> a & 1) != (F >> (N - 1 - a) & 1) for a in range(N))


def ultrafilter(F, n):
    N = 1 << n
    return selfdual(F, n) and all(F >> (a & b) & 1 for a in range(N) for b in range(N) if F >> a & 1 and F >> b & 1)


every = list(itertools.product(range(3), repeat=3))
increasing = [m for m in every if m[0] <= m[1] <= m[2]]
decreasing = [m for m in every if m[0] >= m[1] >= m[2]]
monotone = set(increasing) | set(decreasing)

monoids, todo = set(), [closure(increasing)]
while todo:
    M = todo.pop()
    if M not in monoids:
        monoids.add(M)
        todo += [closure(M | {m}) for m in every if m not in M]
kind = {M: 1 if M <= set(increasing) else 2 if M <= monotone else 3 for M in monoids}
claim(f'{len(increasing)} increasing maps; monoids that contain them, by case: ' + ', '.join(str(sum(v == c for v in kind.values())) for c in (1, 2, 3)),
      len(increasing) == 10 and set(kind.values()) == {1, 2, 3})

for n in range(5):
    base = functionals(3, increasing, n)
    fam = families(n)
    wanted = {1: set(fam), 2: {F for F in fam if selfdual(F, n)}, 3: {F for F in fam if ultrafilter(F, n)}}

    def family(phi):
        return sum(1 << a for a in range(1 << n) if phi[tuple(2 * (a >> i & 1) for i in range(n))] == 2)
    ok = True
    for M in monoids:
        good = [phi for phi in base if all(phi[tuple(m[a] for a in f)] == m[phi[f]] for f in phi for m in M)]
        got = {family(phi) for phi in good}
        ok &= len(got) == len(good) and got == wanted[kind[M]]
    claim(f'n = {n}: ' + ', '.join(str(len(wanted[c])) for c in (1, 2, 3)) + ' functionals in the three cases', ok)

for k, expected in ((1, [1, 1, 1, 1]), (2, [0, 1, 2, 8]), (3, [0, 1, 2, 3]), (4, [0, 1, 2, 3])):
    got = [len(functionals(k, list(itertools.product(range(k), repeat=k)), n)) for n in range(4)]
    claim(f'test space with {k} points, on 0, 1, 2, 3 points: ' + ', '.join(map(str, got)), got == expected)
print('failures', failures)
sys.exit(failures > 0)
