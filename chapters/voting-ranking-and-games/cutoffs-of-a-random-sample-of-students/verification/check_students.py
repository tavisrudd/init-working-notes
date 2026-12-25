#!/usr/bin/env python3
"""Exact checks of small cases for the chapter on the cutoffs of a random sample of students.
Integers and fractions only, standard library, fixed seeds. No proof uses them.
usage: python3 -B check_students.py          all tests, a few seconds
       python3 -B check_students.py NAME     one of: table cutoffs changes rankings turns image

table     ex:by-hand: both tables, and that the six samples have the six different vectors of picks.
cutoffs   thm:finite-cutoffs, for EVERY m-subset S: Y(S,q) = Y(U,q+K) with K from the picks in the completed market, the
          statements on picks and filled seats in (3), and the number of S for each vector of picks. All markets with 4
          students and two colleges with one seat, up to renaming, one drawn ranking for the completion each; and 4000 drawn
          markets with 5 or 6 students and two or three colleges. Empty lists allowed.
changes   cor:cutoff-changes: 60 drawn sets of 5 or 6 students in all orders, Q = 2: the events E_m have the product law
          with Pr(E_m) = Q/m, the matching stays unless E_m, and for complete lists the set of admitted students changes
          exactly at E_m.
rankings  thm:rankings-decide, all path-independent choice functions that fill 2 seats on 4 and on 5 students: the
          replacement does not depend on who leaves exactly for the best two of a ranking, and for every other one the
          market of the proof has a count strictly between 0 and 2.
turns     prop:two-ends: laws of the picks of one and two further students on the event that all seats are filled, against
          the integrals of the density 6 min(x1, (g-x2)_+).
image     ex:rankings-matter: chance that all seats are filled against the Dirichlet mass of the image of the demand map.
"""
import random
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def optimal(U, seats, rank):
    """College-optimal matching, colleges propose. U: names. rank[j]: names acceptable to j, best first. lists via PREF."""
    alive = [[r for r in rank[j] if r in U] for j in range(len(seats))]
    while True:
        offers = {}
        for j, s in enumerate(seats):
            for r in alive[j][:s]:
                offers.setdefault(r, []).append(j)
        bad = [(r, j) for r, js in offers.items() if len(js) > 1 for j in js if j != min(js, key=PREF[r].index)]
        if not bad:
            return [alive[j][:s] for j, s in enumerate(seats)]
        for r, j in bad:
            alive[j].remove(r)


def cutoff(nu, seats, rank):
    """Position of the worst student among those who accept j, or None (cutoff 1) if a seat is empty."""
    return tuple(rank[j].index(h[-1]) if len(h) == s else None for j, (h, s) in enumerate(zip(nu, seats)))


def pick(r, nu, seats, rank, pref):
    for j in pref[r]:
        if r in rank[j] and (len(nu[j]) < seats[j] or rank[j].index(r) < rank[j].index(nu[j][-1])):
            return j
    return None


PREF = {}


def market(lists, orders, succ):
    n = len(orders)
    given = [[r for r in o if j in lists[r]] for j, o in enumerate(orders)]
    full = [g + [r for r in succ if r not in g] for g in given]
    longer = {r: list(L) + [j for j in range(n) if j not in L] for r, L in lists.items()}
    return given, full, longer


def test_market(lists, orders, succ, q, m):
    global PREF
    n, Q, names = len(q), sum(q), list(lists)
    given, full, longer = market(lists, orders, succ)
    count, saw_unfilled = {}, False
    for S in combinations(names, m):
        PREF = longer
        nuh = optimal(S, q, full)
        out = [r for r in names if r not in S]
        c = [0] * n
        for r in out:
            j = pick(r, nuh, q, full, longer)
            if j is not None:
                c[j] += 1
        more = tuple(a + b for a, b in zip(q, c))
        PREF = lists
        nu, big = optimal(S, q, given), optimal(names, more, given)
        y = cutoff(nu, q, given)
        assert y == cutoff(big, more, given), (lists, orders, succ, S)
        for j in range(n):
            real = sum(pick(r, nu, q, given, lists) == j for r in out)
            assert real <= c[j] and (y[j] is None or real == c[j])
            saw_unfilled |= y[j] is None
        count[tuple(c)] = count.get(tuple(c), 0) + 1
    N = len(names) - m
    for c in product(range(N + 1), repeat=n):
        if sum(c) <= N:
            c0 = N - sum(c)
            assert count.get(c, 0) == comb(m - Q + c0, c0) * prod(comb(a + b - 1, b) for a, b in zip(q, c))
    return saw_unfilled


def all_lists(n):
    return [p for k in range(n + 1) for p in permutations(range(n), k)]


def cutoffs():
    rng, done, holes = random.Random(1), 0, 0
    for L in product(all_lists(2), repeat=4):
        for o in permutations(range(4)):
            succ = rng.sample(range(4), 4)
            for m in (2, 3):
                holes += test_market(dict(enumerate(L)), [list(range(4)), list(o)], succ, (1, 1), m)
                done += 1
    print(f'cutoffs: all 4-student markets, two one-seat colleges: {done} cases, {holes} with an unfilled college, equality for every subset')
    done = holes = 0
    for _ in range(4000):
        size, q = rng.choice([(5, (1, 1)), (5, (2, 1)), (6, (2, 1)), (6, (2, 2)), (5, (1, 1, 1)), (6, (1, 1, 1)), (6, (2, 1, 1))])
        L = {r: rng.choice(all_lists(len(q))) for r in range(size)}
        m = rng.randint(sum(q), size)
        holes += test_market(L, [rng.sample(range(size), size) for _ in q], rng.sample(range(size), size), q, m)
        done += 1
    print(f'cutoffs: 5 and 6 students, two and three colleges: {done} markets, {holes} with an unfilled college, equality for every subset')


def changes():
    global PREF
    rng = random.Random(2)
    for trial in range(60):
        size, q, full_lists = rng.choice([5, 5, 6]), rng.choice([(1, 1), (2,)]), trial % 3 == 0
        n = len(q)
        kinds = [p for p in all_lists(n) if len(p) == n] if full_lists else all_lists(n)
        lists = {r: rng.choice(kinds) for r in range(size)}
        given, full, longer = market(lists, [rng.sample(range(size), size) for _ in q], rng.sample(range(size), size))
        memo, law = {}, {}

        def both(S):
            global PREF
            if S not in memo:
                PREF = longer
                a = optimal(S, q, full)
                PREF = lists
                memo[S] = a, optimal(S, q, given)
            return memo[S]
        for order in permutations(range(size)):
            events = []
            for m in range(3, size + 1):          # Q = 2, students 3, ..., size arrive
                hat, nu = both(frozenset(order[:m - 1]))
                new = both(frozenset(order[:m]))[1]
                e = pick(order[m - 1], hat, q, full, longer) is not None
                assert e or new == nu
                if full_lists:
                    assert e == (set(sum(new, [])) != set(sum(nu, [])))
                events.append(e)
            law[tuple(events)] = law.get(tuple(events), 0) + 1
        for ev in product((False, True), repeat=size - 2):
            want = prod((F(2, m) if e else 1 - F(2, m)) for m, e in zip(range(3, size + 1), ev))
            assert F(law.get(ev, 0), factorial(size)) == want
    print('changes: 60 sets of 5 or 6 students in all orders, product law with Pr(E_m) = 2/m, no change outside E_m')


def table():
    """The market of the introduction. Colleges 0 and 1 here are 1 and 2 there."""
    global PREF
    score = [{'b': .1, 'd': .3, 'a': .5, 'c': .8}, {'a': .2, 'd': .4, 'b': .6}]
    lists, q, names = {'a': (0, 1), 'b': (1, 0), 'c': (0,), 'd': (1, 0)}, (1, 1), 'abcd'
    given, full, longer = market(lists, [sorted(names, key=lambda r: s.get(r, 1)) for s in score], names)
    seen = set()
    for S in combinations(names, 2):
        PREF = longer
        hat, out = optimal(S, q, full), [r for r in names if r not in S]
        picks = [pick(r, hat, q, full, longer) for r in out]
        more = tuple(1 + picks.count(j) for j in (0, 1))
        PREF = lists
        nu, big = optimal(S, q, given), optimal(names, more, given)
        assert picks == [pick(r, nu, q, given, lists) for r in out]
        y = [[score[j][h[-1]] if len(h) == k[j] else 1 for j, h in enumerate(x)] for x, k in ((nu, q), (big, more))]
        assert y[0] == y[1]
        seen.add(more)
        name = {0: '1', 1: '2', None: 'none'}
        print('table:', ''.join(S), 'cutoffs', *y[0], '|', ', '.join(f'{r}: {name[p]}' for r, p in zip(out, picks)),
              '| seats', *more, '| all four:', ' / '.join(''.join(sorted(h)) for h in big))
    assert len(seen) == 6


def path_independent(X, q):
    """All path-independent choice functions on subsets of X that fill q seats, as dictionaries."""
    sets = [frozenset(c) for k in range(len(X), q, -1) for c in combinations(X, k)]

    def extend(i, C):
        if i == len(sets):
            yield dict(C)
            return
        Z = sets[i]
        for c in combinations(sorted(Z), q):
            c = frozenset(c)
            ok = True
            for x in X:                    # rules (a) and (b) for one element more
                if x not in Z and Z | {x} in C:
                    big = C[Z | {x}]
                    if not (big - {x} <= c) or (x not in big and big != c):
                        ok = False
                        break
            if ok:
                C[Z] = c
                yield from extend(i + 1, C)
                del C[Z]
    yield from extend(0, {})


def rankings():
    for size in (4, 5):
        X, q = tuple(range(size)), 2
        ranked = {tuple(sorted((tuple(sorted(Z)), tuple(sorted(Z, key=r.index)[:q])) for k in range(q + 1, size + 1)
                               for Z in map(frozenset, combinations(X, k)))) for r in permutations(X)}
        ranked = {tuple((Z, tuple(sorted(c))) for Z, c in R) for R in ranked}
        n_all = n_rank = 0
        for C in path_independent(X, q):
            n_all += 1
            key = tuple(sorted((tuple(sorted(Z)), tuple(sorted(c))) for Z, c in C.items()))
            bad = None
            for Z, c in C.items():
                if len(Z) < q + 2:
                    continue
                rep = {r: next(iter(C[Z - {r}] - c)) for r in c}
                if len(set(rep.values())) > 1:
                    bad = Z, rep
            assert (bad is None) == (key in ranked)
            n_rank += bad is None
            if bad:
                Z, rep = bad
                s = next(iter(rep.values()))
                # market of the proof: s prefers C to a college B with one seat, all others in Z accept C only.
                # t left out picks C and all seats stay filled iff t is in C(Z) and s is not her replacement.
                count = 0
                for t in Z:
                    chosen = C[Z - {t}] if len(Z) - 1 > q else Z - {t}
                    filled = t != s and s not in chosen
                    # college-optimal matching of Z - t: C has `chosen`, B has s; t picks C iff t is chosen from chosen + t
                    pick = t in C[chosen | {t}]
                    count += filled and pick
                assert 0 < count < q, (C, Z, count)
        print(f'rankings: {size} points, {n_all} choice functions that fill 2 seats, {n_rank} from rankings, '
              f'{n_all - n_rank} others, each with a count strictly between 0 and 2')


def turns():
    """College a: two seats, takes the leftmost and then the rightmost point. College b: one seat, ranks by a score.
    Group g (mass g, left of all others) prefers a to b, the others accept a only. m = 3.
    Exact chance that N further students pick a (N1 times) and b (N2 times) and all seats are filled, as polynomial in g,
    against N!/(N1! N2! N0!) times the integral of A^N1 B^N2 (1-A-B)^N0 6 min(A, g-B)_+ ."""
    for N in (1, 2):
        M = 3 + N
        for g in (F(1, 3), F(1, 2), F(4, 5), F(1)):
            exact = {}
            for k in range(M + 1):
                weight = comb(M, k) * g ** k * (1 - g) ** (M - k)
                if not weight:
                    continue
                # positions are 0..M-1 from the left, group = the first k; scores of the group: a random order
                tot = {}
                orders = list(permutations(range(k)))
                for sc in orders:
                    for S in combinations(range(M), 3):
                        left, right = S[0], S[-1]
                        mid = S[1]
                        # student-proposing: a holds left and right, the middle one goes to b if she accepts b
                        if mid >= k:
                            continue                         # b stays empty
                        # all stable matchings fill the seats; college-optimal: the group prefers a, so left and right stay at a
                        c = [0, 0, 0]
                        for r in range(M):
                            if r in S:
                                continue
                            if r < left or r > right:
                                c[0] += 1
                            elif r < k and sc[r] < sc[mid]:
                                c[1] += 1
                            else:
                                c[2] += 1
                        tot[tuple(c)] = tot.get(tuple(c), 0) + 1
                for c, x in tot.items():
                    exact[c] = exact.get(c, 0) + weight * F(x, len(orders) * comb(M, 3))
            for n1 in range(N + 1):
                for n2 in range(N - n1 + 1):
                    n0 = N - n1 - n2
                    val = F(factorial(N), factorial(n1) * factorial(n2) * factorial(n0)) * integral(n1, n2, n0, g)
                    assert exact.get((n1, n2, n0), 0) == val, (N, g, n1, n2, n0, exact.get((n1, n2, n0), 0), val)
    print('turns: all pick laws for one and two further students, four group sizes, equal to the integrals of 6 min(A, g-B)_+')


def padd(p, q, s=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + s * v
    return r


def pmul(p, q):
    r = {}
    for (a, b), v in p.items():
        for (c, d), w in q.items():
            r[a + c, b + d] = r.get((a + c, b + d), 0) + v * w
    return r


def ppow(p, n):
    r = {(0, 0): F(1)}
    for _ in range(n):
        r = pmul(r, p)
    return r


def integral(n1, n2, n0, g):
    """Integral over 0 <= B <= g, 0 <= A <= 1-B of A^n1 B^n2 (1-A-B)^n0 6 min(A, g-B): split at A = g-B. Polynomials in (A,B)."""
    base = pmul(pmul({(n1, 0): F(6)}, {(0, n2): F(1)}), ppow({(0, 0): F(1), (1, 0): F(-1), (0, 1): F(-1)}, n0))
    low, high = pmul(base, {(1, 0): F(1)}), pmul(base, {(0, 0): g, (0, 1): F(-1)})
    gb, ob, zero = {(0, 0): g, (0, 1): F(-1)}, {(0, 0): F(1), (0, 1): F(-1)}, {}

    def inner(poly, lo, hi):
        out = {}
        for (a, b), v in poly.items():
            term = padd(ppow(hi, a + 1), ppow(lo, a + 1) if lo else {}, -1)
            for (c, d), w in term.items():
                out[c, d + b] = out.get((c, d + b), 0) + v * w / (a + 1)
        return out
    tot = padd(inner(low, zero, gb), inner(high, gb, ob))
    assert all(a == 0 for (a, b), v in tot.items() if v)
    return sum(v * g ** (b + 1) / (b + 1) for (a, b), v in tot.items())


def image():
    """Two colleges, one seat each. Group a (mass a) accepts college 1 only, group b prefers 1 to 2.
    College 1 ranks b above a: image {x1+x2 <= b} up to a null set. a above b: image {x2 <= b, x1+x2 <= 1}."""
    for m in (2, 3):
        for b in (F(1, 4), F(1, 2), F(2, 3), F(1)):
            a = 1 - b
            for bfirst in (True, False):
                pr = F(0)
                for S in product('ab', repeat=m):
                    k = S.count('b')
                    # student-proposing: all propose to 1; 1 keeps one of its preferred group; a refused b goes to 2
                    top_b = k > 0 and (bfirst or k == m)
                    filled = k - top_b >= 1
                    if filled:
                        pr += prod({'a': a, 'b': b}[s] for s in S)
                # Dirichlet(1,1,m-1): X1+X2 ~ Beta(2,m-1), X2 ~ Beta(1,m)
                want = sum(comb(m, i) * b ** i * a ** (m - i) for i in range(2, m + 1)) if bfirst else 1 - (1 - b) ** m
                assert pr == want, (m, b, bfirst, pr, want)
    print('image: chance that all seats are filled = Dirichlet mass of the image, both rankings, m = 2, 3, four group sizes')


if __name__ == '__main__':
    tests = ('table', 'cutoffs', 'changes', 'rankings', 'turns', 'image')
    wanted = sys.argv[1:] or tests
    for name in wanted:
        if name not in tests:
            sys.exit(__doc__)
        globals()[name]()
