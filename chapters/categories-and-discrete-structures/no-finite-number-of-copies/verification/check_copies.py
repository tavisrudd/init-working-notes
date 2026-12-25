"""Exact checks of small cases, from the definitions. Standard library only; every search is exhaustive. No proof uses them.
A  the multiplication table: all homomorphisms K^m -> K for m = 1, 2, 3, compared with the list in the theorem
B  compatible families on K^2 and K^3 for several sets of test algebras: all homomorphisms between the test algebras are
   computed from the table, and all solutions of phi(h f) = h(phi(f)) are counted
C  the unary algebra U_3: homomorphisms from its powers, m = 1, 2, 3
D  the unary algebra U_3, m = 4: for each F and each b, the values on the atoms of the lattice of lifts of F that are compatible
   with the ternary homomorphisms and with pi_i -> b_i are those of the evaluation at b, and no others
E  two elements: copy number of every clone in Post's list, up to duality, that has generators of at most three variables
F  the clone of the theorem on a retract, three elements, m = 2: maps that commute with the unary members
Replay: python3 -B check_copies.py     (output: check_copies.txt)
"""
from itertools import product, combinations

failures = 0


def report(name, got, want):
    global failures
    failures += got != want
    print(f"{name}: {got}" + ('' if got == want else f"   EXPECTED {want}"))


def solve(n, domain, cons):
    """All maps v: {0..n-1} -> values with v[i] in domain[i] and v[z] = op(v[a1], ...) for each (z, op, args)."""
    at = [[] for _ in range(n)]
    for z, op, args in cons:
        at[max((z,) + args)].append((z, op, args))
    v, out = [None] * n, []

    def rec(i):
        if i == n:
            out.append(tuple(v))
            return
        for x in domain[i]:
            v[i] = x
            if all(v[z] == op(*[v[j] for j in args]) for z, op, args in at[i]):
                rec(i + 1)
    rec(0)
    return out


# ---------------------------------------------------------------- A, B
def mul(x, y):
    return x if x == y else (1 if {x, y} == {0, 2} else 0)


def power(elements, m):
    return list(product(elements, repeat=m))


def times(x, y):
    return tuple(map(mul, x, y))


def homs(X, T):
    """all homomorphisms between algebras of tuples with the product `times`, as dictionaries"""
    ix = {x: i for i, x in enumerate(X)}
    cons = [(ix[times(x, y)], times, (ix[x], ix[y])) for x in X for y in X if x <= y]
    return [dict(zip(X, s)) for s in solve(len(X), [T] * len(X), cons)]


K, L = (0, 1, 2), (0, 1)
for m in (1, 2, 3):
    X = power(K, m)
    found = {tuple(h[x][0] for x in X) for h in homs(X, power(K, 1))}
    listed = {tuple(x[i] for x in X) for i in range(m)} | {(c,) * len(X) for c in K}
    listed |= {tuple(int(all(x[i] == 2 for i in S)) for x in X) for s in range(1, m + 1) for S in combinations(range(m), s)}
    report(f"A homomorphisms K^{m} -> K", len(found), m + 3 + 2 ** m - 1)
    report(f"A   they are the listed ones, m = {m}", found == listed, True)


def families(X, tests):
    """number of compatible families for the test algebras on X"""
    var, dom = {}, []
    hx = [homs(X, T) for T in tests]
    for t in sorted(range(len(tests)), key=lambda t: len(tests[t]) != 3):   # the variables phi_T(f), first those with T = K
        for f in hx[t]:
            var[t, tuple(f[x] for x in X)] = len(dom)
            dom.append(tests[t])
    cons = set()
    ops = []
    for t, T in enumerate(tests):
        for s, Q in enumerate(tests):
            for h in homs(T, Q):
                ops.append(h)
                for f in hx[t]:
                    cons.add((var[s, tuple(h[f[x]] for x in X)], len(ops) - 1, var[t, tuple(f[x] for x in X)]))
    # equations v[z] = h(v[a]) with one argument: propagate from each choice
    out = [[] for _ in dom]
    into = [[] for _ in dom]
    for z, o, a in cons:
        out[a].append((z, ops[o]))
        into[z].append((a, ops[o]))
    count = 0
    val = [None] * len(dom)

    def assign(i, x, trail):
        stack = [(i, x)]
        while stack:
            i, x = stack.pop()
            if val[i] is not None:
                if val[i] != x:
                    return False
                continue
            val[i] = x
            trail.append(i)
            stack.extend((z, h[x]) for z, h in out[i])
            for a, h in into[i]:
                if val[a] is not None and h[val[a]] != x:
                    return False
        return True

    def rec(i):
        nonlocal count
        while i < len(dom) and val[i] is not None:
            i += 1
        if i == len(dom):
            count += 1
            return
        for x in dom[i]:
            trail = []
            if assign(i, x, trail):
                rec(i + 1)
            for j in trail:
                val[j] = None
    rec(0)
    return count


K0, K1, K2, L1, L2 = power(K, 0), power(K, 1), power(K, 2), power(L, 1), power(L, 2)
report("B K^2 with tests K^0, K", families(K2, [K0, K1]), 18)
report("B K^2 with tests K^0, K, L", families(K2, [K0, K1, L1]), 18)
report("B K^2 with tests K^0, K, K^2", families(K2, [K0, K1, K2]), 9)
report("B K^2 with tests K, L, L^2", families(K2, [K1, L1, L2]), 9)
K3 = power(K, 3)
report("B K^3 with tests K^0, K", families(K3, [K0, K1]), 27 * 2 ** 4)
report("B K^3 with tests K^0, K, K^2", families(K3, [K0, K1, K2]), 54)
report("B K^3 with tests K^0, K, K^2, L", families(K3, [K0, K1, K2, L1]), 54)
report("B K^3 with tests K, L, L^2", families(K3, [K1, L1, L2]), 27)

# ---------------------------------------------------------------- C
unary = [(w[0], w[0], w[1]) for w in product(range(3), repeat=2)]
for m, want in ((1, 1), (2, 2), (3, 125)):
    X = power(K, m)
    ix = {x: i for i, x in enumerate(X)}
    cons = [(ix[tuple(u[c] for c in x)], u.__getitem__, (ix[x],)) for u in unary for x in X]
    report(f"C homomorphisms U_3^{m} -> U_3", len(solve(len(X), [K] * len(X), cons)), want)

# ---------------------------------------------------------------- D
m = 4
X = power(K, m)
cls = lambda x: tuple(int(c == 2) for c in x)                     # the class map to Q = {0, 1}, where 0 stands for {0,1}
mu = lambda t, q, z: 0 if (t, q, z) == (1, 0, 2) else t
nu = lambda t, q, z: 1 if (t, q, z) == (0, 1, 2) else t
half = [z for z in product((0, 1), repeat=m) if z[0] == 0 and any(z)]
cases = bad = 0
for bits in product((0, 1), repeat=len(half)):
    F = dict(zip(half, bits))
    F.update({tuple(1 - c for c in z): 1 - b for z, b in zip(half, bits)})
    F[(0,) * m], F[(1,) * m] = 0, 1
    XF = [x for x in X if set(x) == {0, 1, 2} and F[cls(x)] == 0]

    def outside(x):
        """the value at x of every homomorphism over F, for x not in X_F"""
        if F[cls(x)] == 1 and set(x) == {0, 1, 2}:
            return 2
        low = sorted(set(x))                                      # at most two elements: x = w(z) with z in Q^m
        if len(low) == 1:
            return low[0]
        return low[F[tuple(low.index(c) for c in x)]]
    XS = set(XF)
    bot = {x: 0 if x in XS else outside(x) for x in X}
    top = {x: 1 if x in XS else outside(x) for x in X}

    def run(op, t, q, b):
        for c in range(m):
            t = op(t, q, b[c])
        return t
    for b in X:
        cases += 1
        M = {(p, q): run(mu, p, q, b) for p in K for q in K}
        N = {(p, q): run(nu, p, q, b) for p in K for q in K}
        if not XF:
            continue                                              # one lift only
        sols = [()]
        for y in XF:                                              # the value at the atom of y
            sols = [s + (v,) for s in sols for v in K
                    if M[v, bot[b]] == bot[b] == M[bot[b], v] and N[v, bot[b]] == v == N[bot[b], v]
                    and all(M[v, u] == bot[b] == M[u, v] for u in s)]

        def join(values):
            t = bot[b]
            for v in values:
                t = N[t, v]
            return t
        good = []
        for s in sols:
            ok = join(s) == top[b]
            for z, c in product(range(m), repeat=2):
                h = lambda x: mu(top[x], x[z], x[c])              # a member of the generated clone, so its value is h(b)
                ok = ok and join([v for v, y in zip(s, XF) if h(y) == 1]) == h(b)
            if ok:
                good.append(s)
        want = tuple(1 if y == b else bot[b] for y in XF)
        bad += good != [want]
report("D pairs (F, b)", cases, 128 * 81)
report("D pairs with a solution other than the evaluation at b", bad, 0)

# ---------------------------------------------------------------- E
P3 = list(product((0, 1), repeat=3))                              # a ternary map is an integer with 8 bits
proj = [sum(p[i] << j for j, p in enumerate(P3)) for i in range(3)]


def apply3(f, a, b, c):
    r = 0
    for j, (p, q, s) in enumerate(P3):
        if f >> j & 1:
            r |= (a if p else ~a) & (b if q else ~b) & (c if s else ~c)
    return r & 255


def essential(f):
    return [i for i in range(3) if any((f >> j & 1) != (f >> (j ^ (4 >> i)) & 1) for j in range(8))]


def tuples(f, members):
    """argument triples for f, with a dummy where f does not depend on a variable"""
    E = essential(f)
    return product(*[members if i in E else (0,) for i in range(3)])


def suffices(C, gens, r):
    """criterion (3) for m = 3: every map on the ternary members that commutes with those of arity <= r respects gens"""
    if all(len(essential(f)) <= r for f in gens):                 # generated in arity r
        return True
    low = [f for f in C if len(essential(f)) <= r and f not in proj]
    members = sorted(C)
    eqs = [(apply3(f, *t), f, t) for f in low for t in tuples(f, members)]
    watch = {g: [] for g in members}
    for e in eqs:
        for g in {e[0], *(e[2][i] for i in essential(e[1]))}:
            watch[g].append(e)

    def options(e, val):
        """values (arguments, result) of an equation that agree with val"""
        z, f, t = e
        E = essential(f)
        for bits in product((0, 1), repeat=len(E)):
            x = [0, 0, 0]
            new = {}
            ok = True
            for i, b in zip(E, bits):
                x[i] = b
                ok = ok and val.get(t[i], b) == b and new.setdefault(t[i], b) == b
            w = f >> (4 * x[0] + 2 * x[1] + x[2]) & 1
            if ok and val.get(z, w) == w and new.setdefault(z, w) == w:
                yield new

    def propagate(val, queue):
        while queue:
            for e in watch[queue.pop()]:
                opts = list(options(e, val))
                if not opts:
                    return False
                for g, b in opts[0].items():
                    if g not in val and all(o[g] == b for o in opts):
                        val[g] = b
                        queue.append(g)
        return True

    def solvable(val, queue):
        if not propagate(val, queue):
            return False
        free = [g for g in members if g not in val]
        if not free:
            return True
        return any(solvable({**val, free[0]: b}, [free[0]]) for b in (0, 1))
    for f in gens:
        for x in P3:
            value = f >> (4 * x[0] + 2 * x[1] + x[2]) & 1
            val = dict(zip(proj, x))
            if val.setdefault(f, 1 - value) == value:
                continue
            if any(val.setdefault(z, g & 1) != g & 1 for z, g, _ in eqs if not essential(g)):
                continue                                          # a constant in C must keep its value
            if solvable(val, list(val)):
                return False
    return True


x, y, z = proj
no, one = (lambda a: 255 & ~a), 255
imp = lambda a, b: no(a) | b
maj = lambda a, b, c: a & b | a & c | b & c
bits = lambda f: [f >> j & 1 for j in range(8)]
zeros = lambda f: [p for p, v in zip(P3, bits(f)) if not v]
fix0 = lambda f: not f & 1
fix1 = lambda f: f >> 7 == 1
monotone = lambda f: all(bits(f)[i] <= bits(f)[j] for i in range(8) for j in range(8) if i & j == i)
selfdual = lambda f: all(f >> j & 1 != f >> (7 - j) & 1 for j in range(8))
linear = lambda f: all(bits(f)[i ^ j ^ k] == bits(f)[i] ^ bits(f)[j] ^ bits(f)[k] for i in range(8) for j in range(8) for k in range(8))
sep2 = lambda f: all(any(a + b == 0 for a, b in zip(p, q)) for p in zeros(f) for q in zeros(f))
sep = lambda f: not zeros(f) or any(all(p[i] == 0 for p in zeros(f)) for i in range(3))
meets = {proj[0], proj[1], proj[2], x & y, x & z, y & z, x & y & z}
everything = lambda f: True

# (name, ternary members by definition, generators, copy number in the theorem), up to duality; of the four series n = 2 and infinity
classes = [("projections", lambda f: f in proj, [], 1), ("+0", lambda f: f in proj or f == 0, [0], 1),
           ("+0,1", lambda f: f in proj or f in (0, one), [0, one], 1), ("not", lambda f: len(essential(f)) == 1, [no(x)], 1),
           ("not,0,1", lambda f: len(essential(f)) <= 1, [no(x), 0, one], 1),
           ("all", everything, [x & y, no(x)], 2), ("fix 0", fix0, [x & y, x ^ y], 2),
           ("fix 0,1", lambda f: fix0(f) and fix1(f), [x | y, x & no(y ^ z)], 2),
           ("linear", linear, [x ^ y, one], 2), ("linear fix 0", lambda f: linear(f) and fix0(f), [x ^ y], 2)]
for c in ([], [0], [one], [0, one]):
    tag = ''.join(',' + str(v & 1) for v in c)
    classes.append(("and" + tag, lambda f, c=c: f in meets or f in c, [x & y] + c, 2))
    classes.append(("and,or" + tag, lambda f, c=c: monotone(f) and (f not in (0, one) or f in c), [x & y, x | y] + c, 2))
classes += [("D", selfdual, [maj(x, no(y), no(z))], 3), ("D_1", lambda f: selfdual(f) and fix0(f), [maj(x, y, no(z))], 3),
            ("D_2", lambda f: selfdual(f) and monotone(f), [maj(x, y, z)], 3),
            ("x+y+z", lambda f: linear(f) and selfdual(f) and fix0(f), [x ^ y ^ z], 3),
            ("x+y+z+1", lambda f: linear(f) and selfdual(f), [no(x ^ y ^ z)], 3)]
for n, s0, more in (("2", sep2, [maj(x, y, z)]), ("inf", sep, [])):
    classes += [("S_0^" + n, s0, [imp(x, y)] + more, 2),
                ("S_02^" + n, lambda f, s0=s0: s0(f) and fix0(f) and fix1(f), [x | y & no(z)] + more, 3),
                ("S_01^" + n, lambda f, s0=s0: s0(f) and monotone(f), [x | y & z, one] + more, 3),
                ("S_00^" + n, lambda f, s0=s0: s0(f) and monotone(f) and fix0(f) and fix1(f), [x | y & z] + more, 3)]
wrong = [name for name, test, gens, want in classes
         if (C := {f for f in range(256) if test(f)}) and not set(gens) <= C
         or next(r for r in (1, 2, 3) if suffices(C, gens, r)) != want]
report("E clones on two elements, up to duality, without S^n for 2 < n < infinity", len(classes), 31)
report("E clones where the theorem gives another copy number", wrong, [])

# ---------------------------------------------------------------- F
X = power(K, 2)
inner = [x for x in X if 2 not in x]
members = []
for f in product(K, repeat=9):
    v = dict(zip(X, f))
    r = [v[x] for x in inner]
    if r in ([0] * 4, [x[0] for x in inner], [x[1] for x in inner]):
        members.append(f)
ix = {f: i for i, f in enumerate(members)}
mono = [u for u in product(K, repeat=3) if (u[0], u[1]) in ((0, 0), (0, 1))]
report("F binary members", len(members), 729)
seen, count = set(), 1                                            # the unary members act; count solutions on each connected part
nbr = [[] for _ in members]
for f in members:
    for u in mono:
        g = ix[tuple(u[c] for c in f)]
        nbr[ix[f]].append((g, u, True))
        nbr[g].append((ix[f], u, False))
for start in range(len(members)):
    if start in seen:
        continue
    part, stack = [start], [start]
    seen.add(start)
    while stack:
        for j, _, _ in nbr[stack.pop()]:
            if j not in seen:
                seen.add(j)
                part.append(j)
                stack.append(j)

    def count_part(val):
        free = next((i for i in part if i not in val), None)
        if free is None:
            return 1
        total = 0
        for x in K:
            new, queue, ok = {**val, free: x}, [free], True
            while queue and ok:
                i = queue.pop()
                for j, u, forward in nbr[i]:
                    if forward:
                        if new.setdefault(j, u[new[i]]) != u[new[i]]:
                            ok = False
                            break
                        if j not in val and j not in done:
                            done.add(j)
                            queue.append(j)
                    elif j in new and u[new[j]] != new[i]:
                        ok = False
                        break
            done.clear()
            if ok:
                total += count_part(new)
        return total
    done = set()
    count *= count_part({})
report("F maps on them that commute with the unary members", count, 9)
print("failures", failures)
