#!/usr/bin/env python3
"""Exact checks of two small cases. No proof uses them; both are proved in the text by hand.

  python3 -B small_cases.py

1. A fair coin beside a die that shows six with probability 3/4, for a question with three equally likely answers. The joint
   law of the last observer of the introduction is written out in fractions. Every pool of two of the three observers is
   independent of the question, the coin and the die are independent with the right laws, and the information of the full
   pool is half the binary entropy of 1/3.
2. The theorem on the sharp number of values, part (2): question 1/2, 3/10, 1/5 and record 1/2, 1/3, 1/6. The dual table is
   tight on exactly five of the 27 functions and strictly slack on the others (rational enclosures of the logarithms). The
   only admissible law on the five is 1/3, 1/6, 1/6, 1/6, 1/6. A uniform record with five values keeps the price: the scheme
   is written out over all 120 bijections.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import log2


def coin_and_die():
    answers = range(3)
    die = {6: Fr(3, 4), **{j: Fr(1, 20) for j in range(1, 6)}}
    sets = [set(s) for k in (1, 2) for s in combinations(answers, k)]  # each answer is in three of the six sets
    law = {}  # (answer, coin, die, last observer) -> probability

    def put(x, coin, face, shown, weight):
        key = (x, coin, face, shown)
        law[key] = law.get(key, 0) + Fr(1, 3) * weight

    for x in answers:
        for coin in (0, 1):
            put(x, coin, 6, 'six', Fr(1, 2) * Fr(1, 2))
        for j in range(1, 6):
            for n, s in enumerate(sets):
                for coin, small in product((0, 1), repeat=2):
                    if (coin + small) % 2 == (0 if x in s else 1):
                        put(x, coin, j if small else 6, (j, n), Fr(1, 2) * Fr(1, 5) * Fr(1, 6) * Fr(1, 2))
    assert sum(law.values()) == 1

    def marginal(keep):
        out = {}
        for (x, *rest), weight in law.items():
            out.setdefault(tuple(rest[i] for i in keep), [Fr(0)] * 3)[x] += weight
        return out

    for keep in ((0, 1), (0, 2), (1, 2)):
        assert all(row[0] == row[1] == row[2] for row in marginal(keep).values())
    assert all(sum(row) == Fr(1, 2) * die[face] for (coin, face), row in marginal((0, 1)).items())
    assert len(marginal((0, 1))) == 12
    profile = {}  # for each posterior law of Q given the full pool, its total weight
    for row in marginal((0, 1, 2)).values():
        post = tuple(sorted(e / sum(row) for e in row))
        profile[post] = profile.get(post, 0) + sum(row)
    half, third = Fr(1, 2), Fr(1, 3)
    assert profile == {(third, third, third): half, (0, 0, 1): half * third, (0, half, half): half * 2 * third}
    print('coin and die: every pool of two is independent of Q; the full pool leaves')
    for post, weight in sorted(profile.items()):
        print(f'  the law {" ".join(map(str, post))} with probability {weight}')
    value = log2(3) - sum(float(w) * -sum(float(t) * log2(t) for t in post if t) for post, w in profile.items())
    print(f'  information {value:.4f} bits')


def ln(r, terms=60):
    """Lower and upper bound of the natural logarithm of a positive fraction."""
    z = (r - 1) / (r + 1)
    s, t = Fr(0), z
    for k in range(terms):
        s += t / (2 * k + 1)
        t *= z * z
    e = abs(t) / ((2 * terms + 1) * (1 - z * z))
    return 2 * (s - e), 2 * (s + e)


LN2 = ln(Fr(2))


def entropy(law):
    """Lower and upper bound in bits."""
    bounds = [ln(t) for t in law if t not in (0, 1)]
    law = [t for t in law if t not in (0, 1)]
    low = sum((-t * b[1] for t, b in zip(law, bounds)), Fr(0))
    high = sum((-t * b[0] for t, b in zip(law, bounds)), Fr(0))
    return low / LN2[1], high / LN2[0]


def five_functions():
    p, alpha = [Fr(1, 2), Fr(3, 10), Fr(1, 5)], dict(a=Fr(1, 2), b=Fr(1, 3), c=Fr(1, 6))
    whole = entropy(p)
    c = [(whole[0] - entropy([t, 1 - t])[1], whole[1] - entropy([t, 1 - t])[0]) for t in p]
    # A number is a vector of coefficients of c_1, c_2, c_3, H, 1, so that equalities are exact.
    unit = [tuple(int(i == j) for j in range(5)) for i in range(5)]
    fifth, zero = (0, 0, 0, 0, Fr(1, 5)), (0,) * 5

    def combine(plus, minus=()):
        return tuple(sum(v[i] for v in plus) - sum(v[i] for v in minus) for i in range(5))

    u = [dict(a=combine([unit[1]], [fifth]), b=zero, c=combine([fifth], [unit[0]])),
         dict(a=combine([unit[0]], [fifth]), b=zero, c=combine([fifth], [unit[1]])),
         dict(a=fifth, b=zero, c=combine([fifth], [unit[1]]))]
    enclosures = [*c, whole, (Fr(1), Fr(1))]
    tight = []
    for f in product('abc', repeat=3):
        values = len(set(f))
        cost = zero if values == 3 else unit[3] if values == 1 else unit[next(i for i in range(3) if f.count(f[i]) == 1)]
        slack = combine([cost], [u[x][f[x]] for x in range(3)])
        if any(slack):
            assert sum(s * e[0 if s > 0 else 1] for s, e in zip(slack, enclosures)) > 0, f
        else:
            tight.append(''.join(f))
    assert sorted(tight) == ['aba', 'abc', 'acb', 'baa', 'cab']
    print('five functions: the dual table is tight on', *tight, 'and strictly slack on the other 22')

    law = dict(baa=Fr(1, 3), aba=Fr(1, 6), abc=Fr(1, 6), acb=Fr(1, 6), cab=Fr(1, 6))
    for x in range(3):
        for value in 'abc':
            assert sum(w for f, w in law.items() if f[x] == value) == alpha[value]
    # The law is the only one: the equations for it have rank 5.
    rows = [[1] * 5] + [[(f[x] == v) - (f[0] == v) for f in law] for x in (1, 2) for v in 'abc']
    rank, rows = 0, [[Fr(e) for e in r] for r in rows]
    for col in range(5):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for r in range(rank + 1, len(rows)):
            q = rows[r][col] / rows[rank][col]
            rows[r] = [s - q * t for s, t in zip(rows[r], rows[rank])]
        rank += 1
    assert rank == 5
    price = [sum(w * entropy([sum(p[x] for x in range(3) if f[x] == v) for v in set(f)])[k] for f, w in law.items())
             for k in (0, 1)]
    assert price[1] - price[0] < Fr(1, 10**12)
    print('  the only admissible law on them:', *(f'{f} {w}' for f, w in law.items()), f'; price {float(price[0]):.6f} bits')

    # Given a bijection s from five values to the functions, F = j has the probability law[s(j)] and A = s(j)(Q).
    total = [{} for _ in range(3)]
    for s in permutations(law):
        for x in range(3):
            table = {(s[j][x], j): law[s[j]] for j in range(5)}
            assert [sum(w for (v, _), w in table.items() if v == value) for value in 'abc'] == list(alpha.values())
            for key, w in table.items():
                total[x][key] = total[x].get(key, 0) + w / 120
    assert all(total[x].get((v, j), 0) == alpha[v] / 5 for x in range(3) for v in 'abc' for j in range(5))
    print('  a uniform record with five values: the 120 bijections average to the product law for each answer')


coin_and_die()
five_functions()
print('OK')
