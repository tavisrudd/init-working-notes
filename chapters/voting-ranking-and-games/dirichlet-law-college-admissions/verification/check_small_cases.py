"""Exact checks of the chapter in small cases, in integers and rationals. Standard library only.

1. The counting theorem: for fixed rankings of m+N students, the number of m-subsets whose outsiders pick the colleges with
   counts c, at the college-optimal cutoffs, is C(m-Q+c_0,c_0) prod C(q_i-1+c_i,c_i).
2. The other end: the table of picks for the three students of the text, and the probability that a new student is refused
   everywhere for two colleges, two students and independent uniform scores and lists, at both ends.
3. The mixed discriminant for n=3 and all 216 fixed lists of the receivers: its terms, grouped by variable and by output,
   against enumeration of the proposers' lists; and the count of spanning forests.
4. The integral of det DD over the cube for uniform lists is 1/n!.
5. The law of the number of proposals, from the determinant and by enumeration.

Usage: python3 check_small_cases.py
"""
import itertools
import random
from collections import Counter
from fractions import Fraction as Fr
from math import comb, factorial


def propose(lists, ranks, quota, active):
    """Deferred acceptance. lists[i] is the list of proposer i, who fills quota[i] places; ranks[r][i] is the rank that
    receiver r gives i. Returns receiver -> proposer. Only receivers in active take part."""
    position, held, todo = [0] * len(lists), {}, [i for i, q in enumerate(quota) for _ in range(q)]
    while todo:
        i = todo.pop()
        while position[i] < len(lists[i]):
            r = lists[i][position[i]]
            position[i] += 1
            if r not in active:
                continue
            j = held.get(r)
            if j is None or ranks[r][i] < ranks[r][j]:
                held[r] = i
                if j is not None:
                    todo.append(j)
                break
    return held


def inverse(order):
    out = [0] * len(order)
    for place, x in enumerate(order):
        out[x] = place
    return out


def picks(colleges, students, held, quota, active):
    """What each student outside active picks at the cutoffs of the matching held; n stands for nothing."""
    rank = [inverse(c) for c in colleges]
    worst = [max(rank[i][r] for r, j in held.items() if j == i) for i in range(len(quota))]
    return {r: next((i for i in students[r] if rank[i][r] < worst[i]), len(quota))
            for r in range(len(students)) if r not in active}


def counting(colleges, students, quota, m):
    n, total = len(quota), len(students)
    ranks, found = [inverse(s) for s in students], Counter()
    for active in itertools.combinations(range(total), m):
        held = propose(colleges, ranks, quota, set(active))
        c = Counter(picks(colleges, students, held, quota, set(active)).values())
        found[tuple(c[i] for i in range(n + 1))] += 1
    for c in itertools.product(range(total - m + 1), repeat=n + 1):
        if sum(c) == total - m:
            wanted = comb(m - sum(quota) + c[n], c[n])
            for q, k in zip(quota, c):
                wanted *= comb(q - 1 + k, k)
            assert found[c] == wanted, (colleges, students, quota, c)


print('1. counting theorem')
for total in (3, 4):
    profiles = 0
    for colleges in itertools.product(itertools.permutations(range(total)), repeat=2):
        for students in itertools.product(itertools.permutations(range(2)), repeat=total):
            counting(colleges, students, (1, 1), 2)
            profiles += 1
    print(f'   quotas (1, 1), m=2, m+N={total}: all {profiles} profiles, 0 failures')
random.seed(1)
for quota, m, extra, trials in (((2, 1), 3, 2, 100), ((2, 1), 4, 2, 100), ((2, 2), 4, 3, 60), ((1, 2, 1), 5, 2, 60),
                                ((1, 1, 1, 1), 4, 3, 60), ((3, 1, 2), 6, 2, 40)):
    n, total = len(quota), m + extra
    for _ in range(trials):
        counting([random.sample(range(total), total) for _ in range(n)],
                 [random.sample(range(n), n) for _ in range(total)], quota, m)
    print(f'   quotas {quota}, m={m}, m+N={total}: {trials} random profiles, 0 failures')

print('2. the two ends')


def both_ends(colleges, students, active):
    """The college-optimal and the student-optimal matching of two seats, as student -> college."""
    top = propose(colleges, [inverse(s) for s in students], (1, 1), set(active))
    rank, best = [inverse(c) for c in colleges], None
    for pair in (active, active[::-1]):          # pair[i] goes to college i
        matching = {pair[0]: 0, pair[1]: 1}
        blocked = any(students[r].index(i) < students[r].index(matching[r]) and rank[i][r] < rank[i][pair[i]]
                      for r in active for i in (0, 1))
        if not blocked and (best is None or all(students[r].index(matching[r]) <= students[r].index(best[r]) for r in active)):
            best = matching
    return top, best


names = 'abc'
colleges, students = [[0, 2, 1], [1, 2, 0]], [[1, 0], [0, 1], [0, 1]]
for active in itertools.combinations(range(3), 2):
    row = []
    for held in both_ends(colleges, students, active):
        (r, i), = picks(colleges, students, held, (1, 1), set(active)).items()
        row.append(('college 1', 'college 2', 'nothing')[i])
    print(f'   admitted {names[active[0]]}, {names[active[1]]}: {names[r]} picks {row[0]} at the college end, {row[1]} at the student end')
refused, cases = [0, 0], 0
for colleges in itertools.product(itertools.permutations(range(3)), repeat=2):
    for students in itertools.product(itertools.permutations(range(2)), repeat=3):
        for active in itertools.combinations(range(3), 2):
            cases += 1
            for end, held in enumerate(both_ends(colleges, students, active)):
                refused[end] += 2 in picks(colleges, students, held, (1, 1), set(active)).values()
print('   n=m=2, uniform: P(new student refused)', Fr(refused[0], cases), 'at the college end,', Fr(refused[1], cases), 'at the student end')


# Polynomials are dictionaries from exponent tuples to coefficients.
def mul(a, b):
    out = {}
    for e, c in a.items():
        for f, d in b.items():
            g = tuple(x + y for x, y in zip(e, f))
            out[g] = out.get(g, 0) + c * d
    return out


def add(a, b, s=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + s * c
    return out


def diff(a, i):
    return {e[:i] + (e[i] - 1,) + e[i + 1:]: c * e[i] for e, c in a.items() if e[i]}


def integral(a):
    total = Fr(0)
    for e, c in a.items():
        term = Fr(c)
        for x in e:
            term /= x + 1
        total += term
    return total


def variable(n, i=None):
    return {tuple(int(j == i) for j in range(n)): 1}


def sign(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))


def determinant(rows, size):
    out = {}
    for p in itertools.permutations(range(len(rows))):
        term = {(0,) * size: sign(p)}
        for i, j in enumerate(p):
            term = mul(term, rows[i][j])
        out = add(out, term)
    return out


def order_map(order, n):
    """x_i times the product of 1-x_l over the l above i."""
    phi, free = [None] * n, variable(n)
    for i in order:
        phi[i] = mul(free, variable(n, i))
        free = mul(free, add(variable(n), variable(n, i), -1))
    return phi


def matched(lists, ranks):
    n = len(lists)
    held = propose(lists, ranks, (1,) * n, set(range(n)))
    return tuple(held[r] for r in range(n))


def forests(sigma, receivers):
    """Out-degrees b_j and the number of spanning forests directed to the vertices with b_j = 0."""
    n = len(sigma)
    out = [[sigma[k] for k in range(n) if sigma[k] != j and receivers[k].index(j) < receivers[k].index(sigma[k])] for j in range(n)]
    moving, count = [j for j in range(n) if out[j]], 0
    for choice in itertools.product(*(out[j] for j in moving)):
        f, good = dict(zip(moving, choice)), True
        for j in moving:
            seen = set()
            while j in f and j not in seen:
                seen.add(j)
                j = f[j]
            good &= j not in f
        count += good
    return [len(o) for o in out], count


print('3. mixed discriminant')
n = 3
orders = list(itertools.permutations(range(n)))
failures = 0
for receivers in itertools.product(orders, repeat=n):
    jacobian = [[[diff(p, a) for a in range(n)] for p in order_map(order, n)] for order in receivers]
    by_variable, by_output = Counter(), Counter()
    for sigma in orders:
        for tau in orders:
            term = {(0,) * n: sign(sigma) * sign(tau)}
            for k in range(n):
                term = mul(term, jacobian[k][sigma[k]][tau[k]])
            value = integral(term)
            by_variable[tau] += value
            by_output[sigma] += value
    first, last, ranks = Counter(), Counter(), [inverse(r) for r in receivers]
    for proposers in itertools.product(orders, repeat=n):
        first[matched(proposers, ranks)] += Fr(1, 216)
        last[tuple(inverse(matched(receivers, [inverse(p) for p in proposers])))] += Fr(1, 216)
    for s in orders:
        b, count = forests(s, receivers)
        weight = Fr(count)
        for d in b:
            weight /= d * (d + 1) if d else 1
        failures += by_variable[s] != first[s] or by_output[s] != last[s] or weight != last[s]
    failures += sum(by_output.values()) != 1
print('   n=3, all 216 lists of the receivers, both groupings and the forest count:', failures, 'failures')

print('4. integral of det DD for uniform lists')
for n in (1, 2, 3, 4):
    demand = [{} for _ in range(n)]
    for order in itertools.permutations(range(n)):
        for i, p in enumerate(order_map(order, n)):
            demand[i] = add(demand[i], {e: Fr(c, factorial(n)) for e, c in p.items()})
    value = integral(determinant([[diff(d, a) for a in range(n)] for d in demand], n))
    print(f'   n={n}: {value}')
    assert value == Fr(1, factorial(n))

print('5. number of proposals')


def proposals(n):
    """Coefficients of n! z^n int det A(y;z) dy. The variables are y_1..y_n, x, z."""
    size, x, z = n + 2, n, n + 1
    one, v = variable(size), [variable(size, i) for i in range(n + 2)]
    h = [add(add(one, v[k], -1), mul(v[z], mul(v[k], add(one, v[x], -1)))) for k in range(n)]
    rows = []
    for j in range(n):
        rows.append([])
        for i in range(n):
            p = one
            for l in range(n):
                if l not in (i, j):
                    p = mul(p, h[l])
            if i != j:
                p = {e: -c for e, c in mul(p, mul(v[x], mul(v[z], v[i]))).items()}
            integrated = {}
            for e, c in p.items():
                g = e[:x] + (0,) + e[x + 1:]
                integrated[g] = integrated.get(g, 0) + Fr(c, e[x] + 1)
            rows[-1].append(integrated)
    law = Counter()
    for e, c in determinant(rows, size).items():
        law[e[z] + n] += integral({e[:n]: c}) * factorial(n)
    return {k: p for k, p in sorted(law.items()) if p}


for n in (1, 2, 3, 4):
    law = proposals(n)
    assert sum(law.values()) == 1
    if n < 4:
        orders, seen = list(itertools.permutations(range(n))), Counter()
        for proposers in itertools.product(orders, repeat=n):
            for receivers in itertools.product(orders, repeat=n):
                partner = matched(proposers, [inverse(r) for r in receivers])
                seen[sum(proposers[i].index(k) + 1 for k, i in enumerate(partner))] += Fr(1, factorial(n) ** (2 * n))
        assert law == dict(seen)
    print(f'   n={n}:', ', '.join(f'{k}: {p}' for k, p in law.items()), '| mean', sum(k * p for k, p in law.items()))
print('all checks passed')
