"""Small cases of the chapter, in exact integers and rationals, with a fixed seed. No proof uses them.
1. The probabilities of the example with three candidates and three ballots.
2. Two rules and unanimity: weighted pluralities without ties, all n^m ballots, with the equality condition for two rules.
3. The constant W_n and the bound W_n/(W_n+C(n,2)) for n = 2..20, and the bound for all-different winners on the rules of part 2.
4. The three rules with ballots of law (1/10,1/10,8/10).
5. Envy-free allocations for m = n and m = n+1: the maximum over random valuations, and the profile that attains n.
6. The product bound for proportional allocations, uniform owners.
7. Two agents: at most 2^(m-2) envy-free allocations, with equality exactly if no good is pivotal for both.
Usage: python3 check_small_cases.py   (standard library, a few seconds)"""
import itertools, random
from fractions import Fraction as F
from math import comb

random.seed(1)


def allocations(n, m):
    return list(itertools.product(range(n), repeat=m))


def values(w, x, n):
    s = [0] * n
    for weight, label in zip(w, x):
        s[label] += weight
    return s


def winners(w, xs, n):
    out = []
    for x in xs:
        s = values(w, x, n)
        top = max(s)
        assert s.count(top) == 1
        out.append(s.index(top))
    return out


def strict(m):
    """Positive integer weights, pairwise different subset sums: a large random part times 2^m plus a binary tie-breaker."""
    shape = random.choice([1, 3, 40])
    return [random.randint(0, shape) * 2**m + 2**g for g in range(m)]


def influences(f, xs, index, n, m):
    """For the pair of labels 0,1: the set of (cube, free ballot) at which 1{f=0}-1{f=1} changes."""
    sign = {0: 1, 1: -1}
    found = set()
    for x in xs:
        for g in range(m):
            if x[g] == 1:
                y = x[:g] + (0,) + x[g + 1:]
                if sign.get(f[index[x]], 0) != sign.get(f[index[y]], 0):
                    found.add((tuple(-1 if l < 2 else l for l in x), g))
    return found


def example():
    xs = allocations(3, 3)
    f, h = (lambda x: x[0]), (lambda x: x[1])
    g = lambda x: next((l for l in x if x.count(l) >= 2), x[2])
    count = lambda event: sum(map(event, xs))
    row = [count(lambda x: f(x) == h(x)), count(lambda x: f(x) == g(x)), count(lambda x: (f(x), g(x)) == (0, 1)),
           count(lambda x: f(x) == g(x) == h(x))]
    assert row == [9, 15, 2, 9]
    print('1. example, counts out of 27: f=h, f=g, (f,g)=(1,2), all three:', *row)


def partitions(n, k=None):
    k = k or n
    if n == 0:
        yield ()
        return
    for a in range(min(n, k), 0, -1):
        for rest in partitions(n - a, a):
            yield (a,) + rest


def bound(n):
    w = max(F(len(p) * (n - len(p))) + sum(1 - F(4 * a * b, (a + b) * (a + b - 1)) for i, a in enumerate(p) for b in p[i + 1:])
            for p in partitions(n) if len(p) < n)
    return w, w / (w + comb(n, 2))


def rules():
    for n, m, runs in ((2, 5, 60), (3, 4, 60), (3, 5, 40), (4, 4, 40)):
        xs = allocations(n, m)
        index, equal, d_bound = {x: i for i, x in enumerate(xs)}, 0, bound(n)[1]
        for _ in range(runs):
            fs = []
            for _ in range(4):
                w = strict(m)
                if random.random() < .4:        # weights that matter on a random part of the ballots only
                    w = [a if random.random() < .5 else 2**g for g, a in enumerate(w)]
                fs.append(winners(w, xs, n))
            a, b = fs[:2]
            agree = sum(p == q for p, q in zip(a, b))
            differ = sum((p, q) == (0, 1) for p, q in zip(a, b))
            assert n * agree >= n**m and n * n * differ <= n**m
            shared = influences(a, xs, index, n, m) & influences(b, xs, index, n, m)
            assert (n * agree == n**m) == (n * n * differ == n**m) == (not shared)
            equal += not shared
            for k in (3, 4):
                assert n**(k - 1) * sum(len(set(t)) == 1 for t in zip(*fs[:k])) >= n**m
            assert F(sum(len(set(t)) == n for t in zip(*fs[:n])), n**m) <= d_bound
        print(f'2. n={n} m={m}: {runs} draws of 4 rules, {equal} pairs with equality, 0 violations')


def constants():
    table = {n: bound(n) for n in range(2, 21)}
    assert table[2] == (1, F(1, 2)) and table[3] == (2, F(2, 5))
    assert all(F(32, 100) < table[n][1] < F(41, 100) for n in range(3, 21))
    print('3. bound for all-different winners:', ' '.join(f'{n}:{float(table[n][1]):.4f}' for n in table))


def biased():
    law = [F(1, 10), F(1, 10), F(8, 10)]
    f = lambda i, x: next((l for l in x if x.count(l) >= 2), x[i])
    prob = lambda event: sum((law[x[0]] * law[x[1]] * law[x[2]] for x in allocations(3, 3) if event(x)), F(0))
    single = [prob(lambda x: f(i, x) == i) for i in range(3)]
    pair = prob(lambda x: f(0, x) == 0 and f(1, x) == 1)
    triple = prob(lambda x: all(f(i, x) == i for i in range(3)))
    products = single[0] * single[1], single[0] * single[1] * single[2]
    assert (pair, triple, *products) == (F(1, 125), F(1, 125), F(121, 62500), F(6897, 3906250))
    print('4. law (1,1,8)/10: joint', pair, triple, 'products', *products)


def envy_free(ws, xs, n):
    return sum(all(s[i] == max(s) for i, s in enumerate(values(w, x, n) for w in ws)) for x in xs)


def few_goods():
    for n, runs in ((2, 100), (3, 100), (4, 15)):
        best = [max(envy_free([strict(m) for _ in range(n)], xs, n) for _ in range(runs)) for m, xs in ((m, allocations(n, m)) for m in (n, n + 1))]
        favourite = [[4 * n * 2**(n + 1) if g == i else 2**g for g in range(n + 1)] for i in range(n)]
        attained = envy_free(favourite, allocations(n, n + 1), n)
        assert best[0] <= 1 and best[1] <= n and attained == n
        print(f'5. n={n}: largest number found for m=n: {best[0]}, for m=n+1: {best[1]}; the profile with favourites: {attained}')


def proportional():
    for n, m, runs in ((3, 5, 40), (4, 4, 20)):
        xs = allocations(n, m)
        for _ in range(runs):
            ws = [[random.randint(0, 9) for _ in range(m)] for _ in range(n)]
            good = [[n * sum(a for a, l in zip(w, x) if l == i) >= sum(w) for x in xs] for i, w in enumerate(ws)]
            product = F(n**m)
            for row in good:
                product *= F(sum(row), n**m)
            assert sum(map(all, zip(*good))) <= product
        print(f'6. n={n} m={m}: {runs} profiles, 0 violations')


def two_agents():
    m, equal = 5, 0
    xs = allocations(2, m)
    for _ in range(150):
        ws = [[a if random.random() < .5 else 2**g for g, a in enumerate(strict(m))] for _ in range(2)]
        pivotal = []
        for w in ws:
            f = dict(zip(xs, winners(w, xs, 2)))
            pivotal.append({g for x in xs for g in range(m) if f[x[:g] + (0,) + x[g + 1:]] != f[x[:g] + (1,) + x[g + 1:]]})
        count = envy_free(ws, xs, 2)
        assert count <= 2**(m - 2) and (count == 2**(m - 2)) == (not pivotal[0] & pivotal[1])
        equal += count == 2**(m - 2)
    print(f'7. two agents, {m} goods: 150 profiles, {equal} with equality, 0 violations')


for part in (example, rules, constants, biased, few_goods, proportional, two_agents):
    part()
