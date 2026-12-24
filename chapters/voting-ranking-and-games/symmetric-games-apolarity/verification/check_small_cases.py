"""Small cases for symmetric two-action games. Standard library only, a few seconds.

1. Example "Seven equilibria", in rationals: the gains -3, 2, -2, 3, the sum of two cubes, and all seven
   equilibria, tested directly from the payoffs of the four players.
2. For at most four players and random games modulo the prime 1000003, symmetric and without symmetry:
   the dimension of the space of functions of degree at most k in each probability on each of the three
   solution schemes, by exact linear algebra, against the dimensions in the theorem on graded characters;
   for symmetric games also the trace of a permutation of every cycle type.
3. For at most four players the dimensions of the two rings at t = 0 given by generators and relations,
   and of the quotient of the first by the annihilator of the generator of the full set.

The program stops with an error if a check fails.
"""
import itertools
import random
from fractions import Fraction
from math import factorial

P = 1000003
KINDS = ('Z', 'Z_0', 'Z_01')


# --- 1. The example ---------------------------------------------------------------------------------

def expected_gain(gains, opponents):
    total = Fraction(0)
    for acts in itertools.product((0, 1), repeat=len(opponents)):
        weight = Fraction(1)
        for act, p in zip(acts, opponents):
            weight *= p if act else 1 - p
        total += weight * gains[sum(acts)]
    return total


def example():
    gains = [-3, 2, -2, 3]
    for p in (Fraction(k, 7) for k in range(8)):   # polynomials of degree 3, compared at 8 points
        f = expected_gain(gains, [p] * 3)
        assert f == 3 * (2 * p - 1) * (3 * p * p - 3 * p + 1)
        assert 3 * f == (3 * p - 1) ** 3 + (3 * p - 2) ** 3
    third, half = Fraction(1, 3), Fraction(1, 2)
    profiles = [(half,) * 4] + [q for q in itertools.product((third, 1 - third), repeat=4) if q.count(third) == 2]
    for profile in profiles:
        assert all(expected_gain(gains, profile[:i] + profile[i + 1:]) == 0 for i in range(4))
    print('example with gains -3, 2, -2, 3:', len(profiles), 'equilibria in which everybody mixes, checked from the payoffs')


# --- 2. Functions on the solution schemes -----------------------------------------------------------

def echelon(rows):
    """Reduced leading terms: a dict from the largest monomial of each basis row to the row."""
    basis = {}
    for row in rows:
        row = {k: v % P for k, v in row.items() if v % P}
        while row:
            top = max(row)
            if top not in basis:
                inverse = pow(row[top], P - 2, P)
                basis[top] = {k: v * inverse % P for k, v in row.items()}
                break
            factor = row[top]
            for k, v in basis[top].items():
                value = (row.get(k, 0) - factor * v) % P
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)
    return basis


def normal_form(row, basis):
    row, out = dict(row), {}
    while row:
        top = max(row)
        factor = row.pop(top)
        if top not in basis:
            out[top] = factor
            continue
        for k, v in basis[top].items():
            if k != top:
                value = (row.get(k, 0) - factor * v) % P
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)
    return out


def random_game(n, symmetric, rng):
    """The gains F_i as polynomials in the probabilities: dicts from exponent vectors to coefficients."""
    common = [rng.randrange(1, P) for _ in range(n)]
    game = []
    for i in range(n):
        others = [j for j in range(n) if j != i]
        game.append({tuple(int(j in S) for j in range(n)): common[r] if symmetric else rng.randrange(1, P)
                     for r in range(n) for S in itertools.combinations(others, r)})
    return game


def shifted(poly, e):
    return {tuple(a + b for a, b in zip(k, e)): v for k, v in poly.items()}


def relations(n, game, kind, k):
    """The multiples of the equations in degree at most k in each probability."""
    rows = []
    for i in range(n):
        unit = tuple(int(j == i) for j in range(n))
        poly, bound = game[i], [k - 1] * n
        if kind == 'Z':
            bound[i] = k
        else:
            poly = shifted(poly, unit)
        if kind == 'Z_01':                          # p_i (1 - p_i) F_i
            for e, v in shifted(poly, unit).items():
                poly[e] = poly.get(e, 0) - v
            bound[i] = k - 2
        if min(bound) >= 0:
            rows += [shifted(poly, e) for e in itertools.product(*(range(b + 1) for b in bound))]
    return echelon(rows)


def excedance_counts(n, fixed_points):
    out = [0] * (n + 1)
    for w in itertools.permutations(range(n)):
        if fixed_points or all(w[i] != i for i in range(n)):
            out[sum(w[i] > i for i in range(n))] += 1
    return out


def expected_trace(n, cycles, kind):
    """The coefficient formula of the proof, times 1 - q."""
    series = [0] * (n + 2)
    for N in range(-1, n + 1):
        poly = {0: 1}
        for r in cycles:
            v, w = N + 1, max({'Z': N + 2, 'Z_0': N + 1, 'Z_01': N}[kind], 0)
            new = {}
            for e, c in poly.items():
                new[e] = new.get(e, 0) + c * v
                new[e + r] = new.get(e + r, 0) - c * w
            poly = new
        for e, c in poly.items():
            if 0 <= N + e <= n + 1:
                series[N + e] += c
            else:
                assert c == 0 or N + e > n + 1
    return [series[k] - (series[k - 1] if k else 0) for k in range(n + 1)]


def partitions(n, largest):
    if n == 0:
        yield ()
    for a in range(min(n, largest), 0, -1):
        for rest in partitions(n - a, a):
            yield (a,) + rest


def permutation(cycles):
    out = []
    for a in cycles:
        start = len(out)
        out += [start + (i + 1) % a for i in range(a)]
    return out


def solution_schemes(n, rng):
    totals = {'Z': sum((-1) ** k * factorial(n) // factorial(k) for k in range(n + 1)), 'Z_0': factorial(n),
              'Z_01': sum(factorial(n) // factorial(k) for k in range(n + 1))}
    found = {}
    for kind in KINDS:
        for symmetric in (True, False):
            game = random_game(n, symmetric, rng)
            bases = [relations(n, game, kind, k) for k in range(n + 1)]
            sizes = [(k + 1) ** n - len(bases[k]) for k in range(n + 1)]
            graded = [sizes[k] - (sizes[k - 1] if k else 0) for k in range(n + 1)]
            assert graded == expected_trace(n, (1,) * n, kind) and sum(graded) == totals[kind]
            if symmetric:
                for cycles in partitions(n, n):
                    s, traces = permutation(cycles), []
                    for k in range(n + 1):
                        trace = sum(normal_form({tuple(e[s[i]] for i in range(n)): 1}, bases[k]).get(e, 0)
                                    for e in itertools.product(range(k + 1), repeat=n) if e not in bases[k]) % P
                        traces.append(trace if trace < P // 2 else trace - P)
                    differences = [traces[k] - (traces[k - 1] if k else 0) for k in range(n + 1)]
                    assert differences == expected_trace(n, cycles, kind)
        found[kind] = graded
        print(f'n = {n}, {kind}: graded dimensions {graded}, total {sum(graded)}; characters agree on all classes')
    assert found['Z_0'] == excedance_counts(n, True)
    assert found['Z'] == excedance_counts(n, False)[1:] + [0]
    return found


# --- 3. The rings at t = 0 --------------------------------------------------------------------------

def limit_rings(n, found):
    subsets = [frozenset(c) for r in range(n + 1) for c in itertools.combinations(range(n), r)]
    position = {S: i for i, S in enumerate(subsets)}
    full = subsets[-1]

    def chains(d):
        return [c for c in itertools.combinations_with_replacement(range(len(subsets)), d)
                if all(subsets[a] <= subsets[b] for a, b in zip(c, c[1:]))]

    def times(chain, S):
        c = tuple(sorted(chain + (position[S],)))
        return c if all(subsets[a] <= subsets[b] for a, b in zip(c, c[1:])) else None

    def multiple(chain, linear):
        row = {}
        for S in linear:
            c = times(chain, S)
            if c is not None:
                row[c] = row.get(c, 0) + 1
        return row

    theta = [[S for S in subsets if i in S] for i in range(n)]

    def ideal(d, kind):
        rows = []
        for c in chains(d - 1) if d else []:
            rows.append(multiple(c, subsets[:1] if kind == 'Z_0' else subsets))
            rows += [multiple(c, theta[i]) for i in range(n)
                     if kind == 'Z_0' or any(i not in subsets[a] for a in c)]
        return echelon(rows)

    for kind in ('Z_0', 'Z_01'):
        sizes = [len(chains(d)) - len(ideal(d, kind)) for d in range(n + 2)]
        assert sizes == found[kind] + [0]
        print(f'n = {n}, ring at t = 0 for {kind}: dimensions {sizes[:-1]}')
    if n >= 3:
        ranks = []                                  # of the multiplication by the generator of the full set
        for d in range(n - 1):
            below = ideal(d + 1, 'Z_0')
            images = [normal_form({times(c, full): 1}, below) for c in chains(d)]
            ranks.append(len(echelon(images)))
        assert ranks == found['Z'][:n - 1]
        print(f'n = {n}, ring at t = 0 for Z: dimensions {ranks}')


if __name__ == '__main__':
    example()
    generator = random.Random(2131)
    for players in (2, 3, 4):
        limit_rings(players, solution_schemes(players, generator))
    print('all checks passed')
