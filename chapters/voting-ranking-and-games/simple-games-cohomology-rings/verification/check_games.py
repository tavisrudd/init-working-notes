"""Exact checks of the chapter on small games, in integers and fractions. Standard library only.

A game on m voters is a list f of 2^m signs; bit i of the index S is set when voter i votes yes.
Part 1, examples   simple majority of three and of five voters: counts, Walsh coefficients, integrals.
Part 2, profiles   m=5,6: all games, listed by flips from a dictator. The sequences h_0..h_K are exactly the face counts of
                   complexes on at most m-1 vertices. m=7,8: a game is built from every face count and tested.
Part 3, ring       rank of the pairing = b_r in every degree r, and the functions a_S lie in the relations, are independent and have
                   the right number (ranks modulo the prime 1000003): all games with m=5, 150 games with m=6, 12 with m=7.
Part 4, signature  m=5 (all games), m=7 (12 games): the signature of the middle form by rational elimination.
Part 5, ties       the forms Q_k for games that break the ties of (1,..,1) or (2,1,..,1): rank and signature as in the theorem.
                   m=6: all 1024 games. m=5: all 16. m=7, 8: 6 random games each.
Part 6, segre      the evidence for the counts in the example on the Segre cubic. m=6: the 1024 games that break the ties of
                   (1,..,1). For a weighted game integer weights are found, for every other game four winning triples that
                   contain each voter exactly twice, which excludes weights. So each of the 1024 verdicts has a witness.
Random choices use a fixed seed. Usage: python3 check_games.py
"""
import random
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb

Q = 1000003
rng = random.Random(2131)
size = lambda S: bin(S).count('1')


def is_game(f, m):
    full = (1 << m) - 1
    return all(f[S] == -f[full ^ S] for S in range(full + 1)) and all(
        f[S] <= f[S | 1 << i] for S in range(full + 1) for i in range(m))


def weighted(u):
    total = sum(u)
    f = []
    for S in range(1 << len(u)):
        x = 2 * sum(w for i, w in enumerate(u) if S >> i & 1) - total
        if x == 0:
            return None
        f.append(1 if x > 0 else -1)
    return f


def wins(f, m):
    w = [0] * (m + 1)
    for S, x in enumerate(f):
        w[size(S)] += x > 0
    return w


def betti(f, m):
    w, b, run = wins(f, m), [], 0
    for k in range(m - 2):
        run += comb(m - 1, k) - w[k + 1]
        b.append(run)
    return b


def flips(f, m):
    full = (1 << m) - 1
    for S in range(1, full + 1):
        if f[S] > 0 and all(f[S ^ 1 << i] < 0 for i in range(m) if S >> i & 1):
            g = list(f)
            g[S], g[full ^ S] = -1, 1
            yield tuple(g)


def all_games(m):
    start = tuple(1 if S & 1 else -1 for S in range(1 << m))
    seen, todo = {start}, [start]
    while todo:
        for g in flips(todo.pop(), m):
            if g not in seen:
                seen.add(g)
                todo.append(g)
    return sorted(seen)


def random_game(m, steps=60):
    f = tuple(1 if S & 1 else -1 for S in range(1 << m))
    while True:
        for _ in range(steps):
            f = rng.choice(list(flips(f, m)))
        if all(f[1 << i] < 0 for i in range(m)):
            return f


def walsh(f, T):
    """2^m times the coefficient at T."""
    return sum(x * (-1) ** size(T & ~S) for S, x in enumerate(f))


def level(m, d):
    return [O for O in range(1 << m) if size(O) <= d and (size(O) - d) % 2 == 0]


def rank(rows):
    rows, k = [[x % Q for x in r] for r in rows], 0
    for c in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(k, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        inverse = pow(rows[k][c], -1, Q)
        rows[k] = [x * inverse % Q for x in rows[k]]
        for i in range(k + 1, len(rows)):
            if rows[i][c]:
                z = rows[i][c]
                rows[i] = [(a - z * b) % Q for a, b in zip(rows[i], rows[k])]
        k += 1
    return k


def signature(M):
    """Numbers of positive and negative squares of a symmetric integer matrix, by congruences over the rationals."""
    M, plus, minus = [[Fraction(x) for x in r] for r in M], 0, 0
    while M:
        n = len(M)
        p = next((i for i in range(n) if M[i][i]), None)
        if p is None:
            pair = next(((i, j) for i in range(n) for j in range(i) if M[i][j]), None)
            if pair is None:
                break
            i, j = pair
            for c in range(n):
                M[i][c] += M[j][c]
            for r in range(n):
                M[r][i] += M[r][j]
            p = i
        d = M[p][p]
        plus, minus = plus + (d > 0), minus + (d < 0)
        M = [[M[i][j] - M[i][p] * M[p][j] / d for j in range(n) if j != p] for i in range(n) if i != p]
    return plus, minus


def form(f, m, weights, k):
    """Matrix of a -> integral of (weights)^(m-3-2k) a^2 on the products of coordinates in A_k."""
    basis = level(m, k)
    sign = lambda S, i: 1 if S >> i & 1 else -1
    weight = [-f[S] * (-1) ** (m - size(S)) * sum(l * sign(S, i) for i, l in enumerate(weights)) ** (m - 3 - 2 * k) for S in range(1 << m)]
    value = [[(-1) ** size(O & ~S) for S in range(1 << m)] for O in basis]
    out = []
    for a in value:
        wa = [x * y for x, y in zip(weight, a)]
        row = [sum(x * y for x, y in zip(wa, b)) for b in value]
        assert all(x % 4 == 0 for x in row)
        out.append([x // 4 for x in row])
    return out


def face_counts(n, K):
    """All (h_0,...,h_K) of non-void complexes on at most n vertices, by the Kruskal-Katona bound."""
    def bound(a, k):
        r = 0
        while a > 0 and k > 0:
            x = k
            while comb(x + 1, k) <= a:
                x += 1
            a, r, k = a - comb(x, k), r + comb(x, k + 1), k - 1
        return r
    out = [(1,)]
    for k in range(1, K + 1):
        out = [h + (a,) for h in out for a in range((n if k == 1 else bound(h[-1], k - 1)) + 1)]
    return out


def game_from(h, m):
    """The construction in the proof, from the complex whose k-sets are the first h_k in colexicographic order."""
    faces = {0}
    for k, a in enumerate(h):
        faces |= set(sorted(sum(1 << i for i in T) for T in combinations(range(1, m), k))[:a])
    f, full = [0] * (1 << m), (1 << m) - 1
    for S in range(1 << m):
        if 2 * size(S) < m:
            f[S] = 1 if S & 1 and S ^ 1 not in faces else -1
        elif 2 * size(S) == m:
            f[S] = 1 if S & 1 else -1
    for S in range(1 << m):
        if 2 * size(S) > m:
            f[S] = -f[full ^ S]
    return f


def part1():
    for m in (3, 5):
        f = weighted([1] * m)
        full = (1 << m) - 1
        print('majority of', m, 'wins by size', wins(f, m), 'betti', betti(f, m),
              'Walsh coefficients by level', [str(Fraction(walsh(f, (1 << t) - 1), 1 << m)) for t in range(1, m + 1, 2)])
        print('  integrals: exponents even at 3 voters', Fraction(-walsh(f, 7), 4), ', at all voters', Fraction(-walsh(f, full), 4))


def part2(games):
    for m in (5, 6):
        K = (m - 3) // 2
        proper = [f for f in games[m] if all(f[1 << i] < 0 for i in range(m))]
        bad = sum(not is_game(f, m) for f in proper)
        found = {tuple(comb(m - 1, k) - wins(f, m)[k + 1] for k in range(K + 1)) for f in proper}
        print('profiles m', m, 'games without dictator', len(proper), 'not games', bad, 'sequences', len(found),
              'equal to the face counts', found == set(face_counts(m - 1, K)))
    for m in (7, 8):
        K, bad = (m - 3) // 2, 0
        sequences = face_counts(m - 1, K)
        for h in sequences:
            f = game_from(h, m)
            w = wins(f, m)
            bad += not is_game(f, m) or w[1] != 0 or any(w[k + 1] != comb(m - 1, k) - h[k] for k in range(K + 1))
        print('profiles m', m, 'games built from', len(sequences), 'face counts, failures', bad)


def ring_fails(f, m):
    b, full = betti(f, m), (1 << m) - 1
    hat = [walsh(f, T) for T in range(1 << m)]
    for r in range(m - 2):
        domain, dual = level(m, r), level(m, m - 3 - r)
        pairing = [[hat[full ^ O ^ P] for P in dual] for O in domain]
        relations = []
        for S in range(1, 1 << m):
            if f[S] > 0 and size(S) <= r + 1:
                # 2^|S| a_S has coefficient 1 at the subsets of S of the parity of r
                relations.append([int(O & ~S == 0) for O in domain])
        if rank(pairing) != b[r] or len(relations) != len(domain) - b[r] or rank(relations) != len(relations):
            return True
        if any(sum(x * pairing[i][j] for i, x in enumerate(row)) for row in relations for j in range(len(dual))):
            return True
    return False


def part34(games):
    proper = {m: [f for f in games[m] if all(f[1 << i] < 0 for i in range(m))] for m in (5, 6)}
    samples = {5: proper[5], 6: rng.sample(proper[6], 150), 7: [random_game(7) for _ in range(12)]}
    for m, sample in samples.items():
        print('ring m', m, 'games', len(sample), 'failures', sum(ring_fails(f, m) for f in sample))
    for m in (5, 7):
        bad = 0
        for f in samples[m]:
            p, n = signature(form(f, m, [0] * m, (m - 3) // 2))
            b = betti(f, m)
            alternating = sum((-1) ** size(S) for S in range(1 << m) if f[S] > 0)
            bad += not (p - n == sum((-1) ** k * x for k, x in enumerate(b)) == Fraction(alternating, 2) == Fraction(-walsh(f, (1 << m) - 1), 4))
            bad += p + n != b[(m - 3) // 2]
        print('signature m', m, 'games', len(samples[m]), 'failures', bad)


def breakings(l):
    """The pairs of complementary ties, and the function that breaks them as told."""
    m, total = len(l), sum(l)
    margin = [2 * sum(w for i, w in enumerate(l) if S >> i & 1) - total for S in range(1 << m)]
    ties = [S for S in range(1 << m) if margin[S] == 0 and S & 1]

    def build(choice):
        f = [(x > 0) - (x < 0) for x in margin]
        for S, c in zip(ties, choice):
            f[S], f[(1 << m) - 1 - S] = c, -c
        return tuple(f)
    return ties, build


def part5():
    for l, number in (((2, 1, 1, 1, 1), None), ((1,) * 6, None), ((2,) + (1,) * 6, 6), ((1,) * 8, 6)):
        m = len(l)
        ties, build = breakings(l)
        choices = list(product((1, -1), repeat=len(ties))) if number is None else [
            [rng.choice((1, -1)) for _ in ties] for _ in range(number)]
        bad, known = 0, {}
        for choice in choices:
            f = build(choice)
            b = betti(f, m)
            bad += not is_game(f, m)
            for k in range((m - 3) // 2 + 1):
                M = form(f, m, l, k)
                key = (k, str(M))
                if key not in known:
                    known[key] = signature(M)
                p, n = known[key]
                h = [b[j] - (b[j - 1] if j else 0) for j in range(k + 1)]
                bad += p + n != b[k] or p - n != sum((-1) ** j * x for j, x in enumerate(h))
        print('ties of', l, 'pairs', len(ties), 'games tested', len(choices), 'failures', bad)


def part6():
    ties, build = breakings((1,) * 6)
    games = {build(c) for c in product((1, -1), repeat=len(ties))}
    witness = {}
    for u in product(range(1, 8), repeat=6):
        f = weighted(u)
        if f is not None and tuple(f) in games:
            witness.setdefault(tuple(f), u)
    triples = [sum(1 << i for i in T) for T in combinations(range(6), 3)]
    fours = [c for c in combinations(triples, 4) if all(sum(S >> i & 1 for S in c) == 2 for i in range(6))]
    refuted = {f for f in games if any(all(f[S] > 0 for S in c) for c in fours)}
    names = [[sum(((S >> i) & 1) << p[i] for i in range(6)) for S in triples] for p in permutations(range(6))]
    where = {S: i for i, S in enumerate(triples)}
    key = lambda f: tuple(f[S] for S in triples)
    classes, seen = [], set()
    for f in sorted(games):
        if key(f) not in seen:
            seen |= {tuple(f[S] for S in image) for image in names}
            classes.append(f)
    print('segre: games', len(games), 'with integer weights', len(witness), 'with four winning triples, each voter in two', len(refuted),
          'both', len(refuted & set(witness)), 'neither', len(games - refuted - set(witness)))
    print('  up to renaming the voters', len(classes), 'of them weighted', sum(f in witness for f in classes))


if __name__ == '__main__':
    games = {m: all_games(m) for m in (5, 6)}
    part1()
    part2(games)
    part34(games)
    part5()
    part6()
