"""Signs of products in the cohomology ring of a Coxeter group and of a building.

A. Coxeter groups S_3, S_4 and B_3.  For an ordered spherical set J = (s_1, ..., s_n) the class z_J is represented by the
   cochain that is 1 on a geodesic chain (1, x_1, ..., x_n = w_J) if for every i the generators s with length(s x_i) < length(x_i)
   are s_1, ..., s_i, and 0 on all other chains.  For every ordered J and every nested K the products z_J z_K and z_K' z_J,
   K' = w_J K w_J, are evaluated on the shuffle cycle Omega of the chapter, whose boundary is computed and found to be zero.
   The ratio must be (-1)^(|J||K| + length(w_K)).  For disjoint commuting J and K the ratio of z_J z_K and z_K z_J must be (-1)^(|J||K|).
B. Flags of the projective plane of order 2, J = {s, t}, K = {s}.  For all flags x, z the relation
   z_J(x,y) z_s(y,z) = - z_t(x,y') z_J(y',z) is tested on a basis of all cycles from x to z of degree 3 and length 4, over the
   field with 32003 elements, and the products for different y must be linearly independent.
Standard library only.  No proof depends on it.
"""
import itertools

P = 32003
failures = 0
compose = lambda g, h: tuple(g[i] for i in h)


def swaps(n, *pairs):
    g = list(range(n))
    for a, b in pairs:
        g[a], g[b] = g[b], g[a]
    return tuple(g)


def signature(p):
    return (-1) ** sum(a > b for a, b in itertools.combinations(p, 2))


def group(name, S):
    global failures
    one = tuple(range(len(S[0])))
    length, elements = {one: 0}, [one]
    for g in elements:
        for s in S:
            h = compose(g, s)
            if h not in length:
                length[h] = length[g] + 1
                elements.append(h)
    inverse = {g: tuple(g.index(i) for i in range(len(g))) for g in elements}
    T = {compose(compose(g, s), inverse[g]) for g in elements for s in S}
    sep = {g: frozenset(t for t in T if length[compose(t, g)] < length[g]) for g in elements}
    element = {v: g for g, v in sep.items()}
    d = lambda a, b: length[compose(inverse[a], b)]

    def parabolic(J):
        part, queue = {one}, [one]
        for g in queue:
            for s in J:
                h = compose(g, s)
                if h not in part:
                    part.add(h)
                    queue.append(h)
        return max(part, key=length.get), frozenset(T & part)

    def z(J, c):
        c = [compose(inverse[c[0]], x) for x in c]
        w, _ = parabolic(J)
        if c[-1] != w or sum(d(a, b) for a, b in zip(c, c[1:])) != length[w]:
            return 0
        return int(all(sep[c[i]] & set(S) == set(J[:i]) for i in range(1, len(J) + 1)))

    def omega(order, k):
        """The shuffle cycle for the blocks of the ordering, those of the first k generators taken twice."""
        n, blocks, seen = len(order), [], frozenset()
        for i in range(n):
            now = parabolic(order[:i + 1])[1]
            blocks.append(now - seen)
            seen = now
        letters = [(0, j) for j in range(n)] + [(1, j) for j in range(k)]
        cycle = {}
        for p in itertools.permutations(range(n + k)):
            place = {letters[a]: i for i, a in enumerate(p)}
            if any(place[0, j] > place[1, j] for j in range(k)):
                continue
            now, chain = frozenset(), [one]
            for a in p:
                now = now ^ blocks[letters[a][1]]
                chain.append(element[now])
            cycle[tuple(chain)] = cycle.get(tuple(chain), 0) + signature(p)
        boundary = {}
        for c, v in cycle.items():
            for i in range(1, n + k):
                if d(c[i - 1], c[i]) + d(c[i], c[i + 1]) == d(c[i - 1], c[i + 1]):
                    f = c[:i] + c[i + 1:]
                    boundary[f] = boundary.get(f, 0) + (-1) ** i * v
        assert not any(boundary.values())
        return cycle

    def value(J, K, cycle):
        n = len(J)
        return sum(v * z(J, c[:n + 1]) * z(K, c[n:]) for c, v in cycle.items())

    nested = commuting = bad = 0
    for n in range(1, len(S) + 1):
        for J in itertools.permutations(S, n):
            w = parabolic(J)[0]
            for k in range(1, n + 1):
                first = J[:k]
                K = tuple(compose(compose(w, s), w) for s in first)
                cycle = omega(J, k)
                a, b = value(J, K, cycle), value(first, J, cycle)
                bad += abs(a) != 1 or a != (-1) ** (n * k + length[parabolic(K)[0]]) * b
                nested += 1
            for k in range(1, n):
                A, B = J[:k], J[k:]
                if all(compose(s, t) == compose(t, s) for s in A for t in B):
                    cycle = omega(J, 0)
                    a, b = value(A, B, cycle), value(B, A, cycle)
                    bad += a != 1 or b != (-1) ** (len(A) * len(B))
                    commuting += 1
    failures += bad
    print('ok ' if not bad else 'BAD', f'{name}: signs for {nested} ordered nested pairs and {commuting} ordered commuting pairs')


def relations(rows):
    """Pivot rows, and a basis of the linear relations among sparse rows, over the field with P elements."""
    pivots, kernel = {}, []
    for i, row in enumerate(rows):
        row, trace = {k: v % P for k, v in row.items()}, {i: 1}
        while row:
            c = min(row)
            if c not in pivots:
                break
            f = row[c]
            for target, source in zip((row, trace), pivots[c]):
                for k, v in source.items():
                    n = (target.get(k, 0) - f * v) % P
                    if n:
                        target[k] = n
                    else:
                        target.pop(k, None)
        if row:
            c = min(row)
            inv = pow(row[c], -1, P)
            pivots[c] = tuple({k: v * inv % P for k, v in part.items()} for part in (row, trace))
        else:
            kernel.append(trace)
    return pivots, kernel


def flags():
    global failures
    X = [(p % 7, i) for i in range(7) for p in (i, i + 1, i + 3)]
    n = len(X)
    s = lambda i, j: i != j and X[i][1] == X[j][1]   # same line, another point
    t = lambda i, j: i != j and X[i][0] == X[j][0]   # same point, another line
    D = []
    for x in range(n):
        row, queue = {x: 0}, [x]
        for a in queue:
            for b in range(n):
                if b not in row and (s(a, b) or t(a, b)):
                    row[b] = row[a] + 1
                    queue.append(b)
        D.append(row)

    def z(x, a, y):
        """z_J for the order (s, t): 1 on a geodesic (x, a, y) to an opposite flag y if it starts with s."""
        if D[x][y] != 3 or a in (x, y) or D[x][a] + D[a][y] != 3:
            return 0
        return int(any(s(x, c) and D[x][c] + D[c][a] == D[x][a] for c in range(n)))

    tests = bad = 0
    for x in range(n):
        for e in range(n):
            chains = [(x, a, b, e) for a in range(n) for b in range(n)
                      if x != a != b != e and D[x][a] + D[a][b] + D[b][e] == 4]
            rows = [{c[:i] + c[i + 1:]: (-1) ** i for i in (1, 2)
                     if D[c[i - 1]][c[i]] + D[c[i]][c[i + 1]] == D[c[i - 1]][c[i + 1]]} for c in chains]
            _, cycles = relations(rows)
            products = []
            for y in range(n):
                if D[x][y] != 3 or not s(y, e):
                    continue
                (y1,) = [c for c in range(n) if t(x, c) and D[c][y] == 2]
                row = {}
                for i, cycle in enumerate(cycles):
                    a = sum(v * z(x, chains[j][1], y) for j, v in cycle.items() if chains[j][2] == y) % P
                    b = sum(v * z(y1, chains[j][2], e) for j, v in cycle.items() if chains[j][1] == y1) % P
                    bad += (a + b) % P != 0
                    if a:
                        row[i] = a
                products.append(row)
                tests += 1
            bad += len(relations(products)[0]) != len(products)
    bad += tests != n * 8 * 2
    failures += bad
    print('ok ' if not bad else 'BAD', f'flags of the projective plane of order 2: relation and independence for {tests} triples (x, y, z)')


group('S_3', [swaps(3, (0, 1)), swaps(3, (1, 2))])
group('S_4', [swaps(4, (i, i + 1)) for i in range(3)])
group('B_3', [swaps(6, (0, 1), (5, 4)), swaps(6, (1, 2), (4, 3)), swaps(6, (2, 3))])
flags()
print('failures', failures)
