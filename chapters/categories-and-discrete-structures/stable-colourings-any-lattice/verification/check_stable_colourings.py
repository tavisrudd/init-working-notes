"""All stable colourings (equitable partitions) of small graphs, listed completely and compared with the statements of the chapter.

Exact integer arithmetic, Python standard library only.  Only Part 4 is used by a proof, that of the proposition on the two regular
graphs with 96 vertices; Parts 1 to 3 only confirm statements that are proved or checked by hand, except that the minimality of the
8-vertex graph of Part 2 rests on this program too, as the chapter says.

Method.  For an equitable partition P and a set K inside a cell of P let ref(P, K) be the coarsest equitable partition that refines P
and has K as a union of cells.  Start with the coarsest equitable partition and add ref(P, K) for every P already found, every cell C of
P and every proper subset K of C.  This finds all: let Q be equitable and let P be a finest partition already found that Q refines.
If P is not Q, some cell K of Q is a proper subset of a cell of P; then ref(P, K) is strictly finer than P, is one of the partitions
added, and is still refined by Q, because Q refines P and has K as a union of cells.  That contradicts the choice of P.
Every partition found is tested against the definition.

Part 1  the graph of the main theorem for eight lattices, and the variant with fewer rules for the cube
Part 2  the graph with 8 vertices of the introduction; no graph with at most 7 vertices has a chain of three
Part 3  all trees with 3 to 8 vertices
Part 4  two regular graphs with 96 vertices (regular96.txt), with a certificate by factorisation modulo primes
"""
import itertools
import os
import sys


def cells_of(colour):
    cells = {}
    for v, c in enumerate(colour):
        cells.setdefault(c, []).append(v)
    return list(cells.values())


def refine(adj, colour, queue):
    """Coarsest equitable refinement.  The sets in queue are the splitters still to be used."""
    colour = list(colour)
    members = {}
    for v, c in enumerate(colour):
        members.setdefault(c, set()).add(v)
    fresh = len(colour) + max(colour) + 1
    while queue:
        splitter = queue.pop()
        count = {}
        for v in splitter:
            for w in adj[v]:
                count[w] = count.get(w, 0) + 1
        for c in {colour[w] for w in count}:
            parts = {}
            for v in members[c]:
                parts.setdefault(count.get(v, 0), []).append(v)
            if len(parts) > 1:
                del members[c]
                for part in parts.values():
                    fresh += 1
                    members[fresh] = set(part)
                    for v in part:
                        colour[v] = fresh
                    queue.append(part)
    return canonical(colour)


def canonical(colour):
    names = {}
    return tuple(names.setdefault(c, len(names)) for c in colour)


def is_equitable(adj, colour):
    seen = {}
    for v, c in enumerate(colour):
        row = {}
        for w in adj[v]:
            row[colour[w]] = row.get(colour[w], 0) + 1
        if seen.setdefault(c, row) != row:
            return False
    return True


def finer(p, q):
    """p refines q."""
    return len(set(zip(p, q))) == len(set(p))


def all_equitable(adj, limit=None):
    n = len(adj)
    base = refine(adj, [0] * n, [list(range(n))])
    found, todo = {base}, [base]
    while todo:
        p = todo.pop()
        for cell in cells_of(p):
            for mask in range(1, 1 << (len(cell) - 1)):         # K and its complement in C give the same result
                part = [v for i, v in enumerate(cell) if mask >> i & 1]
                rest = [v for i, v in enumerate(cell) if not mask >> i & 1]
                colour = list(p)
                for v in part:
                    colour[v] = n
                q = refine(adj, colour, [part, rest])
                if q not in found:
                    found.add(q)
                    todo.append(q)
                    if limit and len(found) > limit:
                        return found
    assert all(is_equitable(adj, p) for p in found)
    return found


def graph(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    assert all(len(set(x)) == len(x) for x in adj)
    return adj


def is_chain(parts):
    return all(finer(p, q) or finer(q, p) for p, q in itertools.combinations(parts, 2))


def connected(adj):
    seen, todo = {0}, [0]
    while todo:
        for w in adj[todo.pop()]:
            if w not in seen:
                seen.add(w)
                todo.append(w)
    return len(seen) == len(adj)


# ---------------------------------------------------------------- Part 1

def order(n, covers):
    le = [[i == j for j in range(n)] for i in range(n)]
    for a, b in covers:
        le[a][b] = True
    for k, i, j in itertools.product(range(n), repeat=3):
        le[i][j] = le[i][j] or (le[i][k] and le[k][j])
    return le


def join(le, x, y):
    upper = [w for w in range(len(le)) if le[x][w] and le[y][w]]
    least = [w for w in upper if all(le[w][v] for v in upper)]
    assert len(least) == 1, "not a lattice"
    return least[0]


def theorem_graph(n, covers, few=False):
    """The graph of the proof.  Element 0 is the least one.  With few=True only the pairs of the remark on fewer rules are used."""
    le = order(n, covers)
    pairs = [(x, y) for x in range(1, n) for y in range(x + 1, n) if not le[x][y] and not le[y][x]]
    if few:
        def least_outside(x, y):
            return not any(w != y and le[w][y] and not le[w][x] for w in range(n))
        pairs = [(x, y) for x, y in pairs if least_outside(x, y) or least_outside(y, x)]
    rules = [(b, b, a) for a, b in covers if a]
    c, e = len(rules), len(pairs)
    for i, (x, y) in enumerate(pairs):
        rules += [(x, y, n + i), (n + i, n + i, join(le, x, y))]
    size, edges = 0, []

    def new(k):
        nonlocal size
        size += k
        return list(range(size - k, size))
    used = {p: [] for p in range(1, n + e)}
    for rule in rules:
        u = [new(2) for _ in rule]
        t = new(4)
        for p, pair in zip(rule, u):
            used[p].append(pair)
        for i, j in itertools.product(range(2), repeat=2):
            edges += [(t[2 * i + j], u[0][i]), (t[2 * i + j], u[1][j]), (t[2 * i + j], u[2][(i + j) % 2])]
    elements = list(used)
    path = new(len(elements))
    edges += list(zip(path, path[1:]))
    first = {}
    for i, p in enumerate(elements, 1):
        if i < len(elements):
            t, r = new(2)
            edges += [(path[i], t), (t, r)]
        else:
            r, = new(1)
            edges.append((path[-1], r))
        last = None
        for u in used[p]:
            d = new(2)
            edges += list(zip(d, u))
            if last is None:
                first[p] = d
                edges += [(r, d[0]), (r, d[1])]
            else:
                link = new(2)
                edges += list(zip(last, link)) + list(zip(link, d))
            last = d
    return graph(size, edges), le, first, c, e


LATTICES = [
    ("chain of 3", 3, [(0, 1), (1, 2)]),
    ("chain of 5", 5, [(0, 1), (1, 2), (2, 3), (3, 4)]),
    ("square", 4, [(0, 1), (0, 2), (1, 3), (2, 3)]),
    ("pentagon", 5, [(0, 1), (1, 2), (0, 3), (2, 4), (3, 4)]),
    ("three atoms", 5, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4)]),
    ("four atoms", 6, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 5), (3, 5), (4, 5)]),
    ("hexagon", 6, [(0, 1), (1, 2), (0, 3), (3, 4), (2, 5), (4, 5)]),
    ("cube", 8, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (1, 5), (3, 5), (2, 6), (3, 6), (4, 7), (5, 7), (6, 7)]),
]


def part_one():
    good = True
    for few, (name, n, covers) in [(False, x) for x in LATTICES] + [(True, LATTICES[-1])]:
        adj, le, first, c, e = theorem_graph(n, covers, few)
        found = all_equitable(adj)
        by_set = {frozenset(x for x in range(1, n) if p[first[x][0]] != p[first[x][1]]): p for p in found}
        at = [by_set.get(frozenset(x for x in range(1, n) if le[x][a])) for a in range(n)]
        ok = len(found) == n and None not in at and connected(adj) and max(map(len, adj)) == 3
        ok = ok and len(adj) == n - 2 + 45 * e + 22 * c
        ok = ok and all(le[a][b] == finer(at[b], at[a]) for a in range(n) for b in range(n))
        good = good and ok
        print(f"{name + (' (fewer rules)' if few else ''):22s} N={n} e={e} c={c} vertices={len(adj):3d} stable colourings={len(found)}",
              "same order" if ok else "FAILED")
    return good


# ---------------------------------------------------------------- Part 2

def small_graphs(n):
    """All graphs with n vertices, at least one from each isomorphism class; one from each class if n <= 6."""
    if n == 1:
        yield [[]]
        return
    seen = set()
    for adj in small_graphs(n - 1):
        for mask in range(1 << (n - 1)):
            new = [list(a) for a in adj] + [[]]
            for v in range(n - 1):
                if mask >> v & 1:
                    new[v].append(n - 1)
                    new[-1].append(v)
            if n <= 6:
                key = [(len(new[v]), sorted(len(new[w]) for w in new[v])) for v in range(n)]
                groups = [list(g) for _, g in itertools.groupby(sorted(range(n), key=lambda v: key[v]), key=lambda v: key[v])]
                best = None
                for perm in itertools.product(*(itertools.permutations(g) for g in groups)):
                    place = {v: i for i, v in enumerate(itertools.chain(*perm))}
                    code = sorted((min(place[v], place[w]), max(place[v], place[w])) for v in range(n) for w in new[v] if v < w)
                    if best is None or code < best:
                        best = code
                if tuple(best) in seen:
                    continue
                seen.add(tuple(best))
            yield new


def part_two():
    octagon = [(i, (i + 1) % 8) for i in range(8)] + [(1, 7), (3, 5), (3, 7)]
    found = sorted(all_equitable(graph(8, octagon)), key=max)
    good = [max(p) + 1 for p in found] == [3, 4, 8] and is_chain(found)
    print("octagon with three chords:", ["".join(map(str, p)) for p in found], "chain of three" if good else "FAILED")
    counts = []
    for n in range(1, 8):
        k = 0
        for adj in small_graphs(n):
            k += 1
            found = all_equitable(adj, 3)
            good = good and not (len(found) == 3 and is_chain(found))
        counts.append(k)
    print("graphs tested with 1 to 7 vertices:", counts, "none with a chain of three" if good else "FAILED")
    return good


# ---------------------------------------------------------------- Part 3

def trees(n):
    def code(adj, v, parent):
        return "(" + "".join(sorted(code(adj, w, v) for w in adj[v] if w != parent)) + ")"
    level = {"()": [[]]}
    for _ in range(n - 1):
        nxt = {}
        for adj in level.values():
            for v in range(len(adj)):
                new = [list(a) for a in adj] + [[v]]
                new[v].append(len(adj))
                nxt.setdefault(min(code(new, w, -1) for w in range(len(new))), new)
        level = nxt
    return list(level.values())


def part_three():
    good = True
    for n in range(3, 9):
        many = 0
        ts = trees(n)
        for adj in ts:
            found = all_equitable(adj)
            if len(found) > 2:
                many += 1
                points = tuple(range(n))
                rest = [p for p in found if p != points]
                top = [p for p in rest if not any(q != p and finer(q, p) for q in rest)]
                good = good and len(top) >= 2
        print(f"trees with {n} vertices: {len(ts)}, with more than two stable colourings: {many}")
    found = all_equitable(graph(7, [(0, 1), (0, 2), (1, 3), (1, 4), (2, 5), (2, 6)]))
    merged = [p for p in found if p[1] == p[2]]
    top = [p for p in merged if not any(q != p and finer(q, p) for q in merged)]
    good = good and len(found) == 7 and len(top) == 2
    print("binary tree with 7 vertices:", len(found), "stable colourings,", len(top), "finest ones that merge the two children")
    print("two maximal ones below the points in each case" if good else "FAILED")
    return good


# ---------------------------------------------------------------- Part 4

def charpoly_mod(a, p):
    """Characteristic polynomial modulo p, lowest coefficient first, by the Hessenberg form."""
    n = len(a)
    h = [[x % p for x in row] for row in a]
    for m in range(1, n - 1):
        i = next((i for i in range(m, n) if h[i][m - 1]), None)
        if i is None:
            continue
        h[i], h[m] = h[m], h[i]
        for row in h:
            row[i], row[m] = row[m], row[i]
        inv = pow(h[m][m - 1], -1, p)
        for i in range(m + 1, n):
            u = h[i][m - 1] * inv % p
            if u:
                h[i] = [(x - u * y) % p for x, y in zip(h[i], h[m])]
                for row in h:
                    row[m] = (row[m] + u * row[i]) % p
    polys = [[1]]
    for k in range(1, n + 1):
        new = [0] + polys[-1]
        for i, x in enumerate(polys[-1]):
            new[i] = (new[i] - h[k - 1][k - 1] * x) % p
        t = 1
        for i in range(1, k):
            t = t * h[k - i][k - i - 1] % p
            s = t * h[k - i - 1][k - 1] % p
            for j, x in enumerate(polys[k - i - 1]):
                new[j] = (new[j] - s * x) % p
        polys.append(new)
    return polys[-1]


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def divide(f, g, p):
    f, q, inv = list(f), [0] * max(0, len(f) - len(g) + 1), pow(g[-1], -1, p)
    for i in range(len(f) - len(g), -1, -1):
        c = q[i] = f[i + len(g) - 1] * inv % p
        if c:
            for j, x in enumerate(g):
                f[i + j] = (f[i + j] - c * x) % p
    return q, trim(f[:len(g) - 1])


def gcd(f, g, p):
    while g:
        f, g = g, divide(f, g, p)[1]
    return f


def times(f, g, m, p):
    out = [0] * max(0, len(f) + len(g) - 1)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                out[i + j] += x * y
    return divide(trim([x % p for x in out]), m, p)[1]


def factor_degrees(f, p):
    """Degrees of the irreducible factors of f modulo p, or None if f has a repeated factor."""
    if len(gcd(f, trim([i * x % p for i, x in enumerate(f)][1:]), p)) != 1:
        return None
    out, power, d = [], [0, 1], 0
    while len(f) > 1:
        d += 1
        if 2 * d > len(f) - 1:
            return out + [len(f) - 1]
        base, power, k = divide(power, f, p)[1], [1], p
        while k:
            if k & 1:
                power = times(power, base, f, p)
            base, k = times(base, base, f, p), k >> 1
        g = power + [0] * (2 - len(power))
        g[1] = (g[1] - 1) % p
        g = gcd(f, trim(g), p)
        if len(g) > 1:
            out += [d] * ((len(g) - 1) // d)
            f = divide(f, g, p)[0]
    return out


def primes(start):
    return (p for p in itertools.count(start) if all(p % d for d in range(2, int(p ** 0.5) + 1)))


def partitions(n):
    def go(p):
        if len(p) == n:
            yield tuple(p)
        else:
            for c in range(max(p, default=-1) + 2):
                yield from go(p + [c])
    return go([])


def rank_mod(rows, p):
    rows, r = [[x % p for x in row] for row in rows], 0
    for c in range(len(rows[0])):
        i = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if i is not None:
            rows[r], rows[i] = rows[i], rows[r]
            inv = pow(rows[r][c], -1, p)
            for k in range(r + 1, len(rows)):
                u = rows[k][c] * inv % p
                rows[k] = [(x - u * y) % p for x, y in zip(rows[k], rows[r])]
            r += 1
    return r


def quotient(a, p):
    """Matrix of the action on V_P, for a partition p of the six blocks that is equitable."""
    m = [[0] * (max(p) + 1) for _ in range(max(p) + 1)]
    for i in range(len(m)):
        for j, x in enumerate(a[16 * p.index(i)]):
            m[i][p[j // 16]] += x
    return m


def part_four(name, rows, want):
    """The argument of the chapter.  Let S be the sum of the spaces V_P for the equitable P coarser than the six blocks, s its dimension
    and h the characteristic polynomial on S.  If chi/h is irreducible over Q, only the partition into points is missing in the list.
    Irreducible: no degree strictly between 0 and 96 - s is a sum of degrees of factors modulo each of the primes used."""
    n = len(rows)
    a = [[int(x) for x in row] for row in rows]
    adj = [[j for j in range(n) if a[i][j]] for i in range(n)]
    good = all(a[i][j] == a[j][i] and not a[i][i] for i in range(n) for j in range(n)) and len({len(x) for x in adj}) == 1
    lifted = [p for p in partitions(6) if is_equitable(adj, tuple(p[v // 16] for v in range(n)))]
    good = good and lifted == want and connected(adj)
    # S is the sum of the constants and of one complement in each V_P; the rank shows that the sum is direct.
    s = 1 + sum(max(p) for p in lifted)
    good = good and rank_mod([[int(p[x] == c) for x in range(6)] for p in lifted for c in range(max(p) + 1)], 1000003) == s
    sums, used = set(range(n - s + 1)), []
    for p in primes(101):
        one = [-len(adj[0]) % p, 1]
        f = divide(charpoly_mod(a, p), one, p)[0]
        for q in lifted:
            f, r = divide(f, divide(charpoly_mod(quotient(a, q), p), one, p)[0], p)
            assert not r
        assert len(f) == n - s + 1
        degrees = factor_degrees(f, p)
        if degrees is not None:
            got = {0}
            for d in degrees:
                got |= {x + d for x in got}
            sums &= got
            used.append(p)
        if sums == {0, n - s} or len(used) == 20:
            break
    good = good and sums == {0, n - s}
    print(f"{name}: 96 vertices, degree {len(adj[0])}, coarser than the blocks {[''.join(map(str, p)) for p in lifted]}, irreducible factor of degree",
          n - s, "by the primes", used, "- stable colourings:", len(lifted) + 1 if good else "FAILED")
    return good


def part_four_all():
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "regular96.txt"), encoding="ascii") as f:
        lines = f.read().split("\n")
    good = True
    for name, want in (("chain of 3", ["000000", "000111"]), ("square", ["000000", "000111", "012012"])):
        i = lines.index(name)
        rows = [format(int(x, 16), "096b") for x in lines[i + 1:i + 97]]
        good = part_four("regular graph, " + name, rows, [tuple(map(int, w)) for w in want]) and good
    return good


def main():
    good = part_one()
    good = part_two() and good
    good = part_three() and good
    good = part_four_all() and good
    print("all checks passed" if good else "FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
