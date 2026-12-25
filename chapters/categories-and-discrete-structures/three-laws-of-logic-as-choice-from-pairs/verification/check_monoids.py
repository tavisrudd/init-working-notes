"""Choice for n-element families of right M-sets, for all monoids M with at most four elements, n = 2 to 5.

The theorem on finite monoids: every n-fold covering of right M-sets has a section if and only if (1) any two
principal right ideals of M meet and (2) no subgroup of the group G = eMe acts on n points without a fixed point.

If the criterion fails, the program writes down a covering, verifies from the definition that it is an
n-fold covering, and verifies by exhaustion that it has no section. If the criterion holds, M has at most
three elements and n <= 3, it tries every covering of every M-set with at most 3 points (n = 2) or 2 points (n = 3).
Monoids are multiplication tables on 0..k-1 with identity 0, not up to isomorphism.
Exact, standard library only. Usage: python3 -B check_monoids.py
"""
import itertools


def monoids(k):
    cells = [(a, b) for a in range(1, k) for b in range(1, k)]
    for values in itertools.product(range(k), repeat=len(cells)):
        table = [[a + b if 0 in (a, b) else None for b in range(k)] for a in range(k)]
        for (a, b), x in zip(cells, values):
            table[a][b] = x
        if all(table[table[a][b]][c] == table[a][table[b][c]] for a in range(1, k) for b in range(1, k) for c in range(1, k)):
            yield table


def orbit_sum(H, subs, n):
    """Proper subgroups of H whose indices have the sum n, or None."""
    best = {0: []}
    for s in range(1, n + 1):
        for K in subs:
            if K < H and s - len(H) // len(K) in best:
                best[s] = best[s - len(H) // len(K)] + [K]
                break
    return best.get(n)


def tabulate(points, act, k):
    index = {x: i for i, x in enumerate(points)}
    return [[index[act(x, m)] for m in range(k)] for x in points]


def bad_covering(M, n):
    """(I, X, p) without a section if the criterion fails for M and n, else None."""
    k = len(M)
    ideals = [frozenset(row) for row in M]
    apart = next(((A, B) for A in ideals for B in ideals if not A & B), None)
    if apart:
        # Two copies of M glued along the disjoint right ideals A and B, with a cyclic shift of the fibre over B.
        A, B = apart

        def glue(c, x, i):
            return (0, x, i) if c and x in A else (0, x, (i + 1) % n) if c and x in B else (c, x, i)

        def down(t):
            return (0 if t[1] in A | B else t[0], t[1])
        X = sorted({glue(c, x, i) for c in (0, 1) for x in range(k) for i in range(n)})
        base = sorted({down(t) for t in X})
        return (tabulate(base, lambda t, m: down((t[0], M[t[1]][m])), k),
                tabulate(X, lambda t, m: glue(t[0], M[t[1]][m], t[2]), k), [base.index(down(t)) for t in X])
    least = min(ideals, key=len)
    e = next(x for x in least if M[x][x] == x)
    G = sorted({M[M[e][x]][e] for x in range(k)})
    subs = [frozenset(S) for r in range(1, len(G) + 1) for S in itertools.combinations(G, r)
            if all(M[a][b] in S for a in S for b in S)]
    for H in subs:
        parts = orbit_sum(H, subs, n)
        if parts:
            # The quotient of eM x (union of the H/K) by the diagonal action of H, over H\eM.
            def move(h, s):
                return (s[0], tuple(sorted(M[h][x] for x in s[1])))

            def orbit(x):
                return min(M[h][x] for h in H)

            def pair(x, s):
                return min((M[h][x], move(h, s)) for h in H)
            points = sorted({move(h, (j, tuple(K))) for j, K in enumerate(parts) for h in H})
            base = sorted({orbit(x) for x in least})
            X = sorted({pair(x, s) for x in least for s in points})
            return (tabulate(base, lambda x, m: orbit(M[x][m]), k),
                    tabulate(X, lambda t, m: pair(M[t[0]][m], t[1]), k), [base.index(orbit(t[0])) for t in X])
    return None


def is_covering(M, I, X, p, n):
    k = len(M)
    for A in (I, X):
        if any(row[0] != a for a, row in enumerate(A)):
            return False
        if any(A[A[a][m]][l] != A[a][M[m][l]] for a in range(len(A)) for m in range(k) for l in range(k)):
            return False
    fibre = [[x for x in range(len(X)) if p[x] == i] for i in range(len(I))]
    return all(len(f) == n for f in fibre) and all(
        sorted(X[x][m] for x in fibre[i]) == fibre[I[i][m]] for i in range(len(I)) for m in range(k))


def has_section(I, X, p, k):
    """Search for a map s with p(s(i)) = i and s(im) = s(i)m, by choosing values and propagating."""
    def assign(s, i, x):
        s, todo = dict(s), [(i, x)]
        while todo:
            i, x = todo.pop()
            if i not in s:
                s[i] = x
                todo += [(I[i][m], X[x][m]) for m in range(k)]
            elif s[i] != x:
                return None
        return s

    def extend(s):
        i = next((i for i in range(len(I)) if i not in s), None)
        if i is None:
            return True
        tries = (assign(s, i, x) for x in range(len(X)) if p[x] == i)
        return any(t is not None and extend(t) for t in tries)
    return extend({})


def coverings(M, size, n):
    """All n-fold coverings of all right M-sets on range(size)."""
    k, perms = len(M), list(itertools.permutations(range(n)))
    for f in itertools.product(itertools.product(range(size), repeat=size), repeat=k - 1):
        I = [[i] + [f[m][i] for m in range(k - 1)] for i in range(size)]
        if any(I[I[i][a]][b] != I[i][M[a][b]] for i in range(size) for a in range(k) for b in range(k)):
            continue
        for g in itertools.product(perms, repeat=size * (k - 1)):
            def c(i, m):
                return g[i * (k - 1) + m - 1] if m else tuple(range(n))
            if all(c(I[i][a], b)[c(i, a)[j]] == c(i, M[a][b])[j]
                   for i in range(size) for a in range(1, k) for b in range(1, k) for j in range(n)):
                yield (I, [[I[i][m] * n + c(i, m)[j] for m in range(k)] for i in range(size) for j in range(n)],
                       [i for i in range(size) for _ in range(n)])


failures = 0
print('order: tables, then for each n the number of tables for which choice for n-element families fails')
for k in range(1, 5):
    tables, tried = list(monoids(k)), 0
    fails = {n: 0 for n in range(2, 6)}
    for M in tables:
        for n in fails:
            witness = bad_covering(M, n)
            if witness:
                fails[n] += 1
                failures += not is_covering(M, *witness, n) or has_section(*witness, k)
            elif k <= 3 and n <= 3:
                for size in range(1, 4 if n == 2 else 3):
                    for covering in coverings(M, size, n):
                        tried += 1
                        failures += not is_covering(M, *covering, n) or not has_section(*covering, k)
    print(f'{k}: {len(tables)} tables, ' + ', '.join(f'n={n}: {f}' for n, f in fails.items())
          + (f'; coverings tried where choice holds: {tried}' if k <= 3 else ''))
print(f'failures {failures}')
