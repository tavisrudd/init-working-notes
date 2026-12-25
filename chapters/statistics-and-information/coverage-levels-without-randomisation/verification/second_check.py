"""Second exact check of certificates/m-2.json to m-7.json, with separate code.

Shares no code with small_samples.py. Everything is in integers: a point b with sum s stands for t = b/s, and all rows of a
leaf are put over one common denominator. Also checks the identity behind the extraction lemma on small arrays.
Run: python3 second_check.py            expected last line: ALL OK
"""
import itertools, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))

def compositions(total, parts):
    """All vectors with entries >= 1, lexicographic: the order that the certificates use."""
    if parts == 1:
        return [(total,)]
    return [(x,) + rest for x in range(1, total - parts + 2) for rest in compositions(total - x, parts - 1)]

def multinomial(a):
    r, s = 1, 0
    for x in a:
        s += x
        r *= math.comb(s, x)
    return r

def leaf_ok(M, entries, box, weights):
    """min over the box of sum w P(t) > (M!/M^M) sum |w|, cross-multiplied."""
    den = 1
    for b, _ in weights:
        den = math.lcm(den, sum(b) ** M)
    low = 0
    for a, (lo, hi) in zip(entries, box):
        coefficient = 0
        for b, w in weights:
            coefficient += w * multinomial(a) * math.prod(x ** y for x, y in zip(b, a)) * (den // sum(b) ** M)
        low += min(coefficient * lo, coefficient * hi)
    total = sum(abs(w) for _, w in weights)
    points = all(len(b) == len(entries[0]) and min(b) >= 0 and sum(b) > 0 and all(type(x) is int for x in b) for b, _ in weights)
    return points and low * M ** M > math.factorial(M) * total * den

def tree_ok(M, entries, box, node):
    if 'w' in node:
        return leaf_ok(M, entries, box, node['w'])
    i, k = node['i'], node['k']
    lo, hi = box[i]
    left, right = list(box), list(box)
    left[i], right[i] = (lo, k), (k + 1, hi)
    return lo <= k < hi and tree_ok(M, entries, left, node['l']) and tree_ok(M, entries, right, node['r'])

def main():
    good = True
    for M in range(3, 9):
        data = json.load(open(os.path.join(HERE, 'certificates', f'm-{M - 1}.json')))
        sigma = sum(math.comb(M, s) * s ** M for s in range(1, M + 1))
        B = sigma // M ** M                      # floor of (M!/M^M) * Sigma_M / M!
        for j in range(2, M):
            entries = compositions(M, j)
            trees = data['trees'][str(j)]
            ok = data['M'] == M and len(trees) == len(entries)
            for i, tree in enumerate(trees):     # first nonzero entry is entry i, and it is positive
                box = [(0, 0)] * i + [(1, B)] + [(-B, B)] * (len(entries) - i - 1)
                ok = ok and tree_ok(M, entries, box, tree)
            good = good and ok
            print(f'M={M} j={j} entries={len(entries)} B={B}', 'ok' if ok else 'FAILS')
    # the extraction lemma as an identity: M! d_c = sum_b (-1)^(M-|b|) prod C(c_i,b_i) Q(b), for unit arrays d
    for M, j in [(2, 2), (3, 2), (3, 3), (4, 3), (5, 2)]:
        full = [a for a in itertools.product(range(M + 1), repeat=j) if sum(a) == M]
        for a in full:
            for c in full:
                s = sum((-1) ** (M - sum(b)) * math.prod(math.comb(x, y) for x, y in zip(c, b))
                        * multinomial(a) * math.prod(x ** y for x, y in zip(b, a))
                        for b in itertools.product(*[range(x + 1) for x in c]))
                good = good and s == (math.factorial(M) if a == c else 0)
    print('extraction identity', 'ok' if good else 'FAILS')
    print('ALL OK' if good else 'SOMETHING FAILS')

main()
