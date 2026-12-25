"""Path homology of small chamber graphs, computed from the definition.

Omega_k is the kernel of the part of the boundary that leaves the walks, on combinations of
walks with k steps. The program finds its dimension and the Betti numbers in degrees 0, 1, 2
modulo 2, 3 and 32003, by exact elimination, and compares them with
- the homology predicted for the normal-crossing locus or for the poset of residues;
- the number of pairs (first vertex, multiset of k labels) that the decomposition into cells
  predicts for dim Omega_k, k <= 3, for arrangements.
Standard library only. Replay: python3 -B check_path_homology.py
"""
import itertools
from math import comb

PRIMES = (2, 3, 32003)
failures = 0


def eliminate(rows, p, want_kernel):
    """Rank of sparse rows modulo p and, if asked for, a basis of the relations among them."""
    pivots, kernel = {}, []
    for i, row in enumerate(rows):
        r, t = dict(row), {i: 1}
        while r:
            c = min(r)
            if c not in pivots:
                break
            q, s = pivots[c]
            f = r[c]
            for a, b in ((r, q), (t, s)):
                for k, v in b.items():
                    n = (a.get(k, 0) - f * v) % p
                    if n:
                        a[k] = n
                    else:
                        a.pop(k, None)
        if r:
            inv = pow(r[min(r)], -1, p)
            pivots[min(r)] = ({k: v * inv % p for k, v in r.items()},
                              {k: v * inv % p for k, v in t.items()} if want_kernel else {})
        else:
            kernel.append(t)
    return len(pivots), kernel


def boundary(walk, adj):
    """The boundary, split into walks and other sequences; equal neighbours count as zero."""
    inside, outside = {}, {}
    for i in range(len(walk)):
        q = walk[:i] + walk[i + 1:]
        if any(a == b for a, b in zip(q, q[1:])):
            continue
        part = inside if all(b in adj[a] for a, b in zip(q, q[1:])) else outside
        part[q] = part.get(q, 0) + (-1) ** i
    return inside, outside


def path_homology(adj, p):
    """Dimensions of Omega_0..Omega_3 and Betti numbers in degrees 0, 1, 2 modulo p."""
    walks, dims, ranks = [(v,) for v in adj], [len(adj)], [0]
    for k in range(1, 4):
        walks = [w + (v,) for w in walks for v in adj[w[-1]]]
        bds = [boundary(w, adj) for w in walks]
        _, kernel = eliminate([{q: v % p for q, v in b[1].items() if v % p} for b in bds], p, True)
        dims.append(len(kernel))
        rows = []
        for u in kernel:
            r = {}
            for i, c in u.items():
                for q, v in bds[i][0].items():
                    r[q] = (r.get(q, 0) + c * v) % p
            rows.append({q: v for q, v in r.items() if v})
        ranks.append(eliminate(rows, p, False)[0])
    return dims, [dims[k] - ranks[k] - ranks[k + 1] for k in range(3)]


def graph(signs):
    signs = sorted(signs)
    return signs, {i: {j for j, t in enumerate(signs) if sum(a != b for a, b in zip(s, t)) == 1}
                   for i, s in enumerate(signs)}


def arrangement(planes, dim, box):
    """Sign vectors of the chambers, from the sample points (97 x + (13, 29, 41)) / 97."""
    out = set()
    for x in itertools.product(range(-box, box + 1), repeat=dim):
        y = [97 * a + b for a, b in zip(x, (13, 29, 41))]
        s = [sum(n * c for n, c in zip(normal, y)) - 97 * c0 for normal, c0 in planes]
        if all(s):
            out.add(tuple(v > 0 for v in s))
    return out


def orderings(n):
    pairs = list(itertools.combinations(range(n), 2))
    return {tuple(o.index(i) < o.index(j) for i, j in pairs) for o in itertools.permutations(range(n))}


def cube_dims(signs):
    """dim Omega_k from the cells: for each chamber C and each set J of r labels such that all
    2^r chambers with signs changed inside J exist, comb(k-1, r-1) multisets of size k."""
    have, n, dims = set(signs), len(signs[0]), [len(signs), 0, 0, 0]

    def flipped(s, sub):
        return tuple(v ^ (i in sub) for i, v in enumerate(s))
    for s in signs:
        for r in (1, 2, 3):
            for J in itertools.combinations(range(n), r):
                if all(flipped(s, sub) in have for q in range(r + 1) for sub in itertools.combinations(J, q)):
                    for k in range(r, 4):
                        dims[k] += comb(k - 1, r - 1)
    return dims


def flags(points, incident_sets):
    fl = [(p, l) for l in incident_sets for p in l]
    return {i: {j for j, (p2, l2) in enumerate(fl) if i != j and (p == p2 or l == l2)}
            for i, (p, l) in enumerate(fl)}


def report(name, adj, count, want, dims=None):
    global failures
    got = [path_homology(adj, p) for p in PRIMES]
    ok = len(adj) == count and all(b == want for _, b in got) and all(d == got[0][0] for d, _ in got)
    ok = ok and (dims is None or got[0][0] == dims)
    failures += not ok
    print(f'{name}: vertices {len(adj)}, dim Omega {got[0][0]}, Betti {got[0][1]}, predicted {want}: {"ok" if ok else "FAIL"}')


ARRANGEMENTS = [
    ('three lines through a point (hexagon)', [((1, 0), 0), ((0, 1), 0), ((1, -1), 0)], 2, 5, 6, [1, 1, 0]),
    ('three lines through a point and a fourth line', [((1, 0), 0), ((0, 1), 0), ((1, -1), 0), ((1, 1), 6)], 2, 25, 10, [1, 1, 0]),
    ('five lines, two triple points', [((1, 0), 0), ((0, 1), 0), ((1, -1), 0), ((1, 0), 5), ((1, 1), 5)], 2, 30, 13, [1, 2, 0]),
    ('three general planes through 0 (cube)', [((1, 0, 0), 0), ((0, 1, 0), 0), ((0, 0, 1), 0)], 3, 3, 8, [1, 0, 0]),
    ('four general planes through 0', [((1, 0, 0), 0), ((0, 1, 0), 0), ((0, 0, 1), 0), ((1, 1, 1), 0)], 3, 5, 14, [1, 0, 1]),
    ('five planes through 0, two triple lines', [((1, 0, 0), 0), ((0, 1, 0), 0), ((1, -1, 0), 0), ((0, 0, 1), 0), ((0, 1, -1), 0)], 3, 6, 18, [1, 3, 0]),
]

if __name__ == '__main__':
    for name, planes, dim, box, count, want in ARRANGEMENTS:
        signs, adj = graph(arrangement(planes, dim, box))
        report(name, adj, count, want, cube_dims(signs))
    signs, adj = graph(orderings(4))
    report('orderings of four items', adj, 24, [1, 7, 0], cube_dims(signs))
    fano = [frozenset((i + a) % 7 for a in (0, 1, 3)) for i in range(7)]
    report('flags of the projective plane of order 2', flags(range(7), fano), 21, [1, 2 ** 3, 0])
    duads = [frozenset(c) for c in itertools.combinations(range(6), 2)]
    synthemes = [frozenset(t) for t in itertools.combinations(duads, 3) if len(frozenset().union(*t)) == 6]
    report('flags of the generalised quadrangle of order 2', flags(duads, synthemes), 45, [1, 2 ** 4, 0])
    print('failures', failures)
