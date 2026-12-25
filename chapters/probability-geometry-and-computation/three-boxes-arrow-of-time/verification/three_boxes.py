"""Exact flows that hide the arrow of time from every grouping into three boxes.

Replay:  python3 -B three_boxes.py                            prints three_boxes.txt
         python3 -B three_boxes.py --check three_boxes.txt    recomputes and compares
Python standard library only, a few seconds.

For each n the program builds the flow of a construction in the text, checks in
exact arithmetic that all row sums equal the column sums and that F_ij > 0 if and
only if F_ji > 0, lists all partitions of the n states into three boxes, and
encloses the share of the entropy production that each of them keeps. It prints
an enclosure of the largest share. The upper end bounds c(n) from above. The
lower end is compared with 2/(n(n-2)), which every flow must exceed.

A flow is a finite sum of terms c * 2^(-e), c rational, e a natural number, kept
as a dictionary {e: c}. Sums and the test of balance are exact. Logarithms are
enclosed by rational numbers, always rounded outwards.
"""
import argparse
import itertools
import sys
from fractions import Fraction as Q
from pathlib import Path

GRID = 1 << 220          # denominators of rounded numbers
CUT = 200                # terms below 2^-CUT of the leading one are bounded, not added


def down(x):
    return Q(x.numerator * GRID // x.denominator, GRID)


def up(x):
    return Q(-(-x.numerator * GRID // x.denominator), GRID)


def log_near_one(r):
    """lo <= log r <= hi for a rational r in [1, 2]."""
    y = (r - 1) / (r + 1)                       # log r = 2 (y + y^3/3 + y^5/5 + ...), 0 <= y <= 1/3
    lo_t, hi_t = down(y * y), up(y * y)
    lo = hi = Q(0)
    lo_p = hi_p = Q(1)
    for j in range(60):
        lo += lo_p / (2 * j + 1)
        hi += hi_p / (2 * j + 1)
        lo_p, hi_p = down(lo_p * lo_t), up(hi_p * hi_t)
    hi += hi_p / (1 - hi_t)
    return 2 * y * down(lo), 2 * y * up(hi)


LOG2 = log_near_one(Q(2))


def log(r):
    """lo <= log r <= hi for a rational r > 0."""
    if r < 1:
        lo, hi = log(1 / r)
        return -hi, -lo
    k = r.numerator.bit_length() - r.denominator.bit_length()
    if Q(2) ** k > r:
        k -= 1
    lo, hi = log_near_one(r / Q(2) ** k)
    return lo + k * LOG2[0], hi + k * LOG2[1]


# Numbers {e: c}, meaning the sum of c * 2^-e.
def add(x, y, sign=1):
    z = dict(x)
    for e, c in y.items():
        z[e] = z.get(e, 0) + sign * c
        if z[e] == 0:
            del z[e]
    return z


def enclose(x):
    """(e, lo, hi) with x = 2^-e * t and 0 < lo <= t <= hi; fails if x is not certainly positive."""
    e0 = min(x)
    main = sum(c / Q(2) ** (e - e0) for e, c in x.items() if e - e0 <= CUT)
    tail = sum(abs(c) for e, c in x.items() if e - e0 > CUT) / Q(2) ** CUT
    assert main - tail > 0
    return e0, main - tail, main + tail


def pair_term(a, b):
    """Enclosure of (a - b) log(a/b)."""
    if a == b:
        return Q(0), Q(0)
    (ea, alo, ahi), (eb, blo, bhi) = enclose(a), enclose(b)
    shift = eb - ea
    lo = log(alo / bhi)[0] + shift * (LOG2[0] if shift > 0 else LOG2[1])
    hi = log(ahi / blo)[1] + shift * (LOG2[1] if shift > 0 else LOG2[0])
    d = add(a, b, -1)
    if lo < 0 or hi <= 0:                       # then the ratio is below 1: exchange a and b
        assert hi <= 0
        lo, hi, d = -hi, -lo, add(b, a, -1)
    e, dlo, dhi = enclose(d)
    return lo * dlo / 2 ** e, hi * dhi / 2 ** e


def partitions(n):
    """All partitions of 0..n-1 into exactly three boxes."""
    def rec(i, boxes, used):
        if i == n:
            if used == 3:
                yield tuple(boxes)
            return
        for c in range(min(used + 1, 3)):
            yield from rec(i + 1, boxes + [c], max(used, c + 1))
    yield from rec(0, [], 0)


def largest_share(F):
    n = len(F)
    zero = {}
    for i in range(n):
        out = into = zero
        for j in range(n):
            if j != i:
                out, into = add(out, F[i][j]), add(into, F[j][i])
                assert bool(F[i][j]) == bool(F[j][i])
                if F[i][j]:
                    enclose(F[i][j])
        assert out == into
    pairs = list(itertools.combinations(range(n), 2))
    total = [sum(t) for t in zip(*(pair_term(F[i][j], F[j][i]) for i, j in pairs if F[i][j]))]
    best_lo = best_hi = Q(0)
    count = 0
    for box in partitions(n):
        count += 1
        G = [[zero] * 3 for _ in range(3)]
        for i, j in pairs:
            if box[i] != box[j]:
                G[box[i]][box[j]] = add(G[box[i]][box[j]], F[i][j])
                G[box[j]][box[i]] = add(G[box[j]][box[i]], F[j][i])
        kept = [sum(t) for t in zip(*(pair_term(G[a][b], G[b][a]) for a, b in ((0, 1), (0, 2), (1, 2)) if G[a][b]))]
        best_lo, best_hi = max(best_lo, kept[0] / total[1]), max(best_hi, kept[1] / total[0])
    assert count == (3 ** (n - 1) + 1) // 2 - 2 ** (n - 1)
    return count, best_lo, best_hi


def empty(n):
    return [[{} for _ in range(n)] for _ in range(n)]


def ring_with_diagonals(a, b, heavy):
    """Four states on a ring 0-2-1-3-0: flow a forwards, b backwards, and heavy both ways on the diagonals 01, 23."""
    F = empty(4)
    for i, j in ((0, 2), (2, 1), (1, 3), (3, 0)):
        F[i][j], F[j][i] = {0: Q(a)}, {0: Q(b)}
    for i, j in ((0, 1), (2, 3)):
        F[i][j] = F[j][i] = {0: Q(heavy)}
    return F


def from_quadratic(S, J, eta):
    n = len(S)
    F = empty(n)
    for i in range(n):
        for j in range(n):
            if S[i][j]:
                F[i][j] = {0: (S[i][j] + eta * J[i][j]) / 2}
    return F


def set_pair(S, J, i, j, s, current):
    S[i][j] = S[j][i] = s
    J[i][j] += current
    J[j][i] -= current


def pairs_construction(n, inverse_eps, heavy, extra=False):
    """The pairs of the text with small currents; with extra=True one more state z = n-1 (n odd)."""
    eps = Q(1, inverse_eps)
    S = [[Q(0)] * n for _ in range(n)]
    J = [[Q(0)] * n for _ in range(n)]
    V = [(2 * b, 2 * b + 1) for b in range(n // 2)]
    root = Q(1)                                 # square root of the current scale
    for (p, p1), (r, r1) in itertools.combinations(V, 2):
        root *= eps
        for i, j, sign in ((p, r, 1), (p1, r1, 1), (p, r1, -1), (p1, r, -1)):
            set_pair(S, J, i, j, root ** 2, sign * root)
    for p, p1 in V:
        S[p][p1] = S[p1][p] = Q(heavy)
    if extra:
        z = n - 1
        for i in range(1, z):
            root *= eps
            set_pair(S, J, z, i, root ** 2, root)
        for r, r1 in V[1:]:                     # corrections on the pairs {0, r}
            c = -(J[z][r] + J[z][r1])
            J[0][r] += c
            J[r][0] -= c
        for p, p1 in V:                         # currents on the heavy pairs: first the leaves p1, then z
            x = -sum(J[p1])
            J[p1][p] += x
            J[p][p1] -= x
        S[z][0] = S[0][z] = Q(heavy)
        x = -sum(J[z])
        J[z][0] += x
        J[0][z] -= x
    return from_quadratic(S, J, root * eps ** 2)


def ring_and_pairs(n, inverse_eps, K):
    """The ring of three states with (n-3)/2 pairs; exp(-hB) is 2^(-hK)."""
    F = empty(n)

    def one_way(i, j, size, height):
        F[i][j], F[j][i] = {0: size}, {int(height * K): size}

    V = [(3 + 2 * b, 4 + 2 * b) for b in range((n - 3) // 2)]
    for i in range(3):
        one_way(i, (i + 1) % 3, Q(1), 1)
    size = Q(1)
    for p, q in V:
        for i, x in enumerate((1, 1, -1)):
            size /= inverse_eps
            first, second = (p, q) if x == 1 else (q, p)
            one_way(i, first, size, 2 / size)
            one_way(second, i, size, 2 / size)
    for (p, q), (r, t) in itertools.combinations(V, 2):
        size /= inverse_eps
        for i, j in ((p, r), (r, q), (q, t), (t, p)):
            one_way(i, j, size, 2 / size)
    for p, q in V:
        F[p][q] = F[q][p] = {0: Q(1)}
        out = into = {}
        for j in range(n):
            if j != p:
                out, into = add(out, F[p][j]), add(into, F[j][p])
        F[q][p] = add(F[q][p], add(out, into, -1))
    return F


def decimal(x, digits, upward):
    scaled = x * 10 ** digits
    k = -(-scaled.numerator // scaled.denominator) if upward else scaled.numerator // scaled.denominator
    return f'{k // 10 ** digits}.{k % 10 ** digits:0{digits}d}'


def report():
    cases = [
        ('n=4 ring with strong diagonals', 4, ring_with_diagonals(2, 1, 1000), Q(1, 4)),
        ('n=6 pairs', 6, pairs_construction(6, 1000, 10 ** 9), Q(1, 12)),
        ('n=8 pairs', 8, pairs_construction(8, 1000, 10 ** 9), Q(1, 24)),
        ('n=5 ring and pairs', 5, ring_and_pairs(5, 1000, 10 ** 6), Q(2, 15)),
        ('n=7 ring and pairs', 7, ring_and_pairs(7, 1000, 10 ** 6), Q(2, 35)),
        ('n=5 pairs and one state, small currents', 5, pairs_construction(5, 1000, 10 ** 9, True), Q(1, 7)),
        ('n=7 pairs and one state, small currents', 7, pairs_construction(7, 1000, 10 ** 9, True), Q(1, 17)),
    ]
    lines = []
    for name, n, F, limit in cases:
        count, lo, hi = largest_share(F)
        assert Q(2, n * (n - 2)) < lo <= hi
        assert abs(hi / limit - 1) < Q(1, 200)
        lines.append(f'{name}: {count} partitions, largest share in [{decimal(lo, 7, False)}, {decimal(hi, 7, True)}],'
                     f' limit {limit}, bound 2/(n(n-2)) = {Q(2, n * (n - 2))}')
    lines.append('all flows balanced, all shares enclosed: OK')
    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', metavar='FILE')
    stored = parser.parse_args().check
    text = report()
    if stored is None:
        sys.stdout.write(text)
    elif Path(stored).read_text() != text:
        sys.exit('the stored output differs')
    else:
        print('the stored output is reproduced: OK')
