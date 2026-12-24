"""Functions of few linear forms: an exact check on complete lists of small functions.

For every function f in the lists below and every subspace U the program computes the space
P(U) of periods of f on U and its codimension in U, straight from the definition.  It tests
  theorem:  for every l, codim P(U) <= l for all U of dimension l+1 implies codim P(V) <= l;
  two:      if P(H) != 0 for every hyperplane H, then dim P(V) >= 2;
  sharp:    for every l < dim V some f has codim P(V) > l (its restrictions to subspaces of
            dimension l depend on at most l linear forms in any case).
Lists.  "all": every function on V up to renaming its values, that is every partition of V,
so all sets S at once.  "two values": every f: V -> {0,1} with f(0) = 0.
"planes, s values": every f: V -> {0,...,s-1} with f(0) = 0 that depends on at most one linear
form on each plane, built plane by plane; then the theorem with l = 1 is tested.
"""
from itertools import product


class Field:
    def __init__(self, q):
        self.q = q
        if q == 4:  # 0, 1, t, t+1 with t*t = t+1, addition is xor
            m = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
            self.add, self.mul = (lambda a, b: a ^ b), (lambda a, b: m[a][b])
        else:
            self.add, self.mul = (lambda a, b: (a + b) % q), (lambda a, b: a * b % q)


class Space:
    """F_q^n with points numbered so that 0 is the origin."""

    def __init__(self, q, n):
        F = Field(q)
        pts = list(product(range(q), repeat=n))
        num = {p: i for i, p in enumerate(pts)}
        N = self.size = len(pts)
        self.q, self.n = q, n
        self.plus = [[num[tuple(map(F.add, a, b))] for b in pts] for a in pts]
        times = [[num[tuple(F.mul(c, x) for x in a)] for a in pts] for c in range(q)]
        level = {frozenset([0])}
        self.sub = [sorted(map(sorted, level))]  # subspaces by dimension
        for _ in range(n):
            level = {
                frozenset(self.plus[u][times[c][v]] for u in U for c in range(q))
                for U in level for v in range(N) if v not in U
            }
            self.sub.append(sorted(map(sorted, level)))
        self.lines = [L[1:] for L in self.sub[1]]
        self.line_of = [None] * N
        for i, L in enumerate(self.lines):
            for v in L:
                self.line_of[v] = i
        self.lines_in = {tuple(U): sorted({self.line_of[v] for v in U[1:]})
                         for level in self.sub for U in level}

    def codim(self, f, U):
        """Codimension in U of the periods of f on U."""
        count = 1
        for i in self.lines_in[tuple(U)]:
            L = self.lines[i]
            if all(f[self.plus[x][w]] == f[x] for w in L for x in U):
                count += len(L)
        dim = 0
        while self.q ** dim < count:
            dim += 1
        assert self.q ** dim == count  # the periods form a subspace
        return self.dim(U) - dim

    def dim(self, U):
        d = 0
        while self.q ** d < len(U):
            d += 1
        return d


def partitions(N):
    f = [0] * N

    def go(i, top):
        if i == N:
            yield f
            return
        for v in range(top + 2):
            f[i] = v
            yield from go(i + 1, max(top, v))
    yield from go(1, 0)


def two_values(N):
    for tail in product((0, 1), repeat=N - 1):
        yield (0,) + tail


def by_planes(V, values):
    partial = [{0: 0}]
    for U in sorted(V.sub[2], key=max):  # small subspaces first, so that few partial functions survive
        patterns = set()
        for i in V.lines_in[tuple(U)]:
            L = [0] + V.lines[i]
            cosets = sorted({tuple(sorted(V.plus[x][w] for w in L)) for x in U})
            for c in product(range(values), repeat=len(cosets) - 1):
                g = {x: v for C, v in zip(cosets, (0,) + c) for x in C}  # cosets[0] contains 0
                patterns.add(tuple(g[x] for x in U))
        grown = []
        for g in partial:
            for t in patterns:
                if all(g.get(x, v) == v for x, v in zip(U, t)):
                    grown.append({**g, **dict(zip(U, t))})
        partial = grown
    return [[g[x] for x in range(V.size)] for g in partial]


def test(V, functions, ls):
    n, count, failures = V.n, 0, 0
    hypothesis, unbounded = {l: 0 for l in ls}, set()
    for f in functions:
        count += 1
        r = V.codim(f, V.sub[n][0])
        for l in ls:
            if r > l:
                unbounded.add(l)
            if all(V.codim(f, U) <= l for U in V.sub[l + 1]):
                hypothesis[l] += 1
                failures += r > l
                if l == n - 2:
                    failures += n - r < 2  # proposition: two independent periods
    failures += sum(l not in unbounded for l in ls)  # sharpness
    return count, hypothesis, failures


if __name__ == "__main__":
    bad = 0
    for q, n, name in ((2, 2, "all"), (2, 3, "all"), (3, 2, "all"), (2, 4, "two values"), (4, 2, "two values")):
        V = Space(q, n)
        functions = partitions(V.size) if name == "all" else two_values(V.size)
        count, hyp, fail = test(V, functions, range(n))
        bad += fail
        print(f"F_{q}^{n}, {name}: {count} functions;",
              "with the hypothesis for l:", ", ".join(f"{l}: {c}" for l, c in hyp.items()) + f"; failures {fail}")
    for q, n, s in ((3, 3, 3), (4, 3, 2), (2, 5, 3)):
        V = Space(q, n)
        found = by_planes(V, s)
        fail = sum(V.codim(f, V.sub[n][0]) > 1 for f in found)
        forms = 1 + (q ** n - 1) // (q - 1) * (s ** (q - 1) - 1)  # f = F(h), F(0) = 0, F not constant
        fail += len(found) != forms
        bad += fail
        print(f"F_{q}^{n}, planes, {s} values: {len(found)} functions, expected {forms}; failures {fail}")
    print("failures", bad)
