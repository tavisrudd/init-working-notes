"""Exact checks (integers and fractions only) of the examples and of small cases of the schemes. Standard library only.

Run: python3 -B examples.py

parity     six bits, two triples with a common parity: information across every cut, in bits, for both laws and the mixture
criterion  four sites, every family of groups: the scheme from minimal uncovered sets has the excess +1, 0, -1 bit on each cut
shamir     six sites, seven letters, polynomials of degree at most 2: excess on every cut
bits       six bits, all partitions into three pairs: excess on every cut
line6      six signs at 0,...,5: free direction, second derivative of the price, marginals as products of functions of pairs
line5      five sites at 0,...,4: the equation holds, and two marginals lack largest entropy for their pairs
"""
import itertools as it
from fractions import Fraction as F
from math import prod


def log2int(x):
    x = F(x); k = 0
    while x < 1: x *= 2; k -= 1
    while x >= 2: x /= 2; k += 1
    assert x == 1; return k


def marg(p, S):
    d = {}
    for x, w in p.items(): k = tuple(x[i] for i in S); d[k] = d.get(k, 0) + w
    return d


def H2(p, S): return -sum(w * log2int(w) for w in marg(p, S).values() if w)
def cutsof(n): return [S for r in range(1, n) for S in it.combinations(range(n), r) if 0 in S]
def co(S, n): return tuple(i for i in range(n) if i not in S)
def I2(p, S, n): return H2(p, S) + H2(p, co(S, n)) - H2(p, range(n))
def mix(p, q): return {x: (p.get(x, 0) + q.get(x, 0)) / F(2) for x in set(p) | set(q)}
def uni(L): L = list(L); return {x: F(1, len(L)) for x in L}


def parity():
    B = list(it.product((0, 1), repeat=6))
    p = [uni(x for x in B if sum(x[:3]) % 2 == s == sum(x[3:]) % 2) for s in (0, 1)]; m = mix(*p)
    assert all(marg(p[0], P) == marg(p[1], P) for P in it.combinations(range(6), 2))
    D = {S: I2(m, S, 6) - (I2(p[0], S, 6) + I2(p[1], S, 6)) / 2 for S in cutsof(6)}
    assert I2(p[0], (0, 1, 2), 6) == I2(p[1], (0, 1, 2), 6) == 0 and I2(m, (0, 1, 2), 6) == 1
    assert D[(0, 1, 2)] == 1 and sum(v == -1 for v in D.values()) == 18 and sum(v == 0 for v in D.values()) == 12
    print('parity: pair laws agree; cut 123|456 has 0, 0 and at the midpoint 1 bit; 18 cuts fall by 1 bit, 12 do not change')


def rank2(rows):
    b = []
    for r in rows:
        for x in b: r = min(r, r ^ x)
        if r: b.append(r)
    return len(b)


def criterion():
    n = 4; V = range(n); sub = [frozenset(S) for r in range(n + 1) for S in it.combinations(V, r)]; count = 0
    for bits in range(1 << 15):
        cov = {S for i, S in enumerate(sub[:15]) if bits >> i & 1}      # all sets except V
        if any(S - {i} not in cov for S in cov for i in S) or not cov: continue
        count += 1; unc = [S for S in sub if S not in cov]; mins = [A for A in unc if all(A - {i} in cov for i in A)]
        # secret = coordinate 0; for each minimal set A, |A|-1 fresh bits, the last member gets their sum plus the secret
        nxt = 1; share = {i: [] for i in V}
        for A in mins:
            A = sorted(A); tot = 1
            for i in A[:-1]: share[i].append(1 << nxt); tot ^= 1 << nxt; nxt += 1
            share[A[-1]].append(tot)
        h = lambda S: rank2([v for i in S for v in share[i]]); hk = lambda S: rank2([1] + [v for i in S for v in share[i]]) - 1  # H, H given secret
        for S in cutsof(n):
            T = co(S, n); d = (h(S) + h(T) - h(V)) - (hk(S) + hk(T) - hk(V)); u = (frozenset(S) not in cov) + (frozenset(T) not in cov)
            assert d == u - 1 and all(h(C) == hk(C) for C in cov)
    print('criterion: four sites,', count, 'families of covered sets, every cut: excess = +1, 0, -1 bit for 2, 1, 0 uncovered sides')


def shamir():
    q, n = 7, 6; ev = lambda c: tuple(sum(a * pow(x, e, q) for e, a in enumerate(c)) % q for x in range(n))
    def H(words, S):                                                    # uniform on words: log_q of the number of values, checked uniform
        d = {}
        for w in words: k = tuple(w[i] for i in S); d[k] = d.get(k, 0) + 1
        assert len(set(d.values())) == 1; k = 0
        while q**k < len(d): k += 1
        assert q**k == len(d); return k
    I = lambda W, S: H(W, S) + H(W, co(S, n)) - H(W, range(n))
    comp = [[ev((a, b, s)) for a in range(q) for b in range(q)] for s in range(q)]; full = [w for c in comp for w in c]
    for P in it.combinations(range(n), 2): assert all(H(c, P) == 2 for c in comp)
    for S in cutsof(n):
        m = min(len(S), n - len(S)); assert {I(full, S) - I(c, S) for c in comp} == {1 if m == 3 else 0}
    print('shamir: q=7, six sites: pairs uniform for each secret; excess log 7 on the ten cuts 3|3 and 0 on all others')


def bits():
    n = 6; B = list(it.product((0, 1), repeat=6)); C = cutsof(6); row = {}
    def pairings(L):
        if not L: yield []; return
        for j in L[1:]:
            for r in pairings([x for x in L[1:] if x != j]): yield [(L[0], j)] + r
    for M in pairings(list(range(6))):
        p = [uni(x for x in B if all(x[i] == x[j] for i, j in M) and sum(x[i] for i, _ in M) % 2 == s) for s in (0, 1)]; m = mix(*p)
        assert all(marg(p[0], P) == marg(p[1], P) for P in it.combinations(range(6), 2))
        D = {S: I2(m, S, 6) - (I2(p[0], S, 6) + I2(p[1], S, 6)) / 2 for S in C}; row[tuple(M)] = D
        for S in C:
            m3 = min(len(S), 6 - len(S)); T = S if len(S) == m3 else co(S, 6); hit = any(i in T and j in T for i, j in M)
            assert D[S] == (0 if m3 == 1 else (-1 if hit else 0) if m3 == 2 else (-1 if hit else 1))
    line = [tuple(range(j)) for j in range(1, 6)]; D = row[((0, 3), (1, 4), (2, 5))]; assert [D[S] for S in line] == [0, 0, 1, 0, 0]
    print('bits:', len(row), 'partitions into pairs, every cut: excess +1, 0, -1 bit as stated; opposite pairs, runs of neighbours on a line: only the cut into two runs of three changes, by +1')


def quad(p, d, S, n):
    """Second derivative of I(X_S;X_T) at p in the direction d (natural logarithms)."""
    f = lambda U: sum(v * v / marg(p, U)[k] for k, v in marg(d, U).items())
    return f(tuple(range(n))) - f(S) - f(co(S, n))


def line6():
    X = list(it.product((1, -1), repeat=6))
    for r in (F(9, 10),):
        p = {x: prod(1 + r * x[i] * x[i + 3] for i in range(3)) / 64 for x in X}
        d = {x: p[x] * prod(x[i] + x[i + 3] for i in range(3)) for x in X}
        assert sum(p.values()) == 1 and all(v == 0 for P in it.combinations(range(6), 2) for v in marg(d, P).values())
        Q = [quad(p, d, tuple(range(j)), 6) for j in range(1, 6)]; c = 2 * (1 + r)**3
        assert Q == [c * 2 * (1 - r), c * (1 - r) * (3 + r), c * (4 - (1 + r)**3), c * (1 - r) * (3 + r), c * 2 * (1 - r)]
        assert sum(Q) == c * (13 - 11 * r - 5 * r * r - r**3)
        print('line6: r =', r, ' second derivative of the price in the direction p*(x1+x4)(x2+x5)(x3+x6):', sum(Q), '=', float(sum(Q)))
    # first derivative: each marginal is a product of functions of pairs, so sum d log p_S = 0; test the multiplicative form for S = 123, 1234
        for S in ((0, 1, 2), (0, 1, 2, 3), (0, 1), (0, 1, 2, 3, 4)):
            m = marg(p, S); assert all(m[x] == prod((1 + r * x[i] * x[i + 3]) / 4 if i + 3 < len(S) else F(1, 2) for i in range(3) if i < len(S)) for x in m)


def line5():
    """Sites 0..4 carry signs A1,A2,A3, then B=(B1,B2) with four letters, then a sign D. p is proportional to
    prod_i (1+A_i D/3) (1+D/3) prod_j prod_i (1+A_i B_j/3) (1-B_j/3)."""
    s = (1, -1); X = [(a, b, c, bb, e) for a in s for b in s for c in s for bb in it.product(s, s) for e in s]
    t = F(1, 3); w = {x: prod(1 + x[i] * x[4] * t for i in range(3)) * (1 + x[4] * t) * prod(prod(1 + x[i] * y * t for i in range(3)) * (1 - y * t) for y in x[3]) for x in X}
    Z = sum(w.values()); p = {x: v / Z for x, v in w.items()}
    # G = product over the four cuts j = 1..4 (weight 1 each) of p_S p_T; the equation says that G is a product of functions of pairs
    ms = [(tuple(range(j)), tuple(range(j, 5))) for j in range(1, 5)]; M = [(U, marg(p, U)) for c in ms for U in c]
    G = {x: prod(m[tuple(x[i] for i in U)] for U, m in M) for x in X}
    # free directions are spanned by products of (delta_y - delta_0) over at least three sites: alternating products over subcubes
    al = [s, s, s, list(it.product(s, s)), s]; zero = [a[0] for a in al]; tests = 0
    for k in (3, 4, 5):
        for U in it.combinations(range(5), k):
            for y in it.product(*[al[i][1:] for i in U]):
                v = F(1)
                for e in it.product((0, 1), repeat=k):
                    x = list(zero)
                    for i, z, b in zip(U, y, e): x[i] = z if b else zero[i]
                    v = v * G[tuple(x)] if sum(e) % 2 == 0 else v / G[tuple(x)]
                assert v == 1; tests += 1
    alt = lambda m: prod(v**(k[0] * k[1] * k[2]) for k, v in m.items())
    T = marg(p, (0, 1, 2)); T4 = marg(p, (0, 1, 2, 3)); b = [alt({k[:3]: v for k, v in T4.items() if k[3] == y}) for y in al[3]]
    assert alt(T) != 1 and all(y != 1 for y in b)
    print('line5: equation holds in', tests, 'spanning free directions; exp of 8 times the third-order term of log p*: triple A1A2A3', alt(T), ', four sites A1A2A3B', set(b))


for f in (parity, criterion, shamir, bits, line6, line5): f()
