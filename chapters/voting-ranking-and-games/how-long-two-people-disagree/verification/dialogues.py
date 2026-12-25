"""Exact replay of the dialogues of the chapter, and complete searches of the smallest cases.
Python 3.10 or later, standard library. Run: python3 -B dialogues.py      Expected output: dialogues.txt"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as multisets
from math import isqrt


class Num:
    """Element of Q[t]/(t^d - c_(d-1) t^(d-1) - ... - c_0). The two polynomials used are irreducible, so equality is exact."""
    def __init__(self, v, red): self.v, self.red = [Q(x) for x in v], red
    def of(self, o): return o if isinstance(o, Num) else Num([o] + [0]*(len(self.v) - 1), self.red)
    def __add__(self, o): return Num([a + b for a, b in zip(self.v, self.of(o).v)], self.red)
    __radd__ = __add__
    def __mul__(self, o):
        o = self.of(o); d = len(self.v); p = [Q(0)]*(2*d - 1)
        for i, a in enumerate(self.v):
            for j, b in enumerate(o.v): p[i + j] += a*b
        for k in range(2*d - 2, d - 1, -1):
            for i, c in enumerate(self.red): p[k - d + i] += p[k]*c
        return Num(p[:d], self.red)
    __rmul__ = __mul__
    def __eq__(self, o): return self.v == self.of(o).v


def cells(partition, S):
    d = {}
    for i in S: d.setdefault(partition[i], []).append(i)
    return d


def replay(w, E, parts, x, first=0, say='posterior'):
    """Returns the list of (speaker, true cell when speaking, public set before, public set after) of the informative announcements."""
    S, who, idle, out = frozenset(range(len(w))), first, 0, []
    while idle < len(parts):
        val = {}
        for c, I in cells(parts[who], S).items():
            e, f = sum(w[i] for i in I if i in E), sum(w[i] for i in I if i not in E); val[c] = (e, f)
        t = val[parts[who][x]]
        def same(v):
            if say == 'action': return (v[0] >= v[1]) == (t[0] >= t[1])
            return v[0]*t[1] == t[0]*v[1]
        T = frozenset(i for i in S if same(val[parts[who][i]]))
        if T == S: idle += 1
        else: idle = 0; out.append((who, t, S, T)); S = T
        who = (who + 1) % len(parts)
    return out


def posterior(t): return str(Q(t[0], t[0] + t[1]))
def direct(out, parts, x): return sum(any(parts[1 - who][i] == parts[1 - who][x] for i in S - T) for who, _, S, T in out)
def partition(n, blocks): p = [None]*n; [p.__setitem__(i, k) for k, b in enumerate(blocks) for i in b]; assert None not in p; return p


# ---------------------------------------------------------------- dialogues of the text
def five():
    p, q, r, t, u = range(5)
    A, B = partition(5, [[p, t], [r, q], [u]]), partition(5, [[p, q, u], [r], [t]])
    out = replay([1]*5, {p, r, u}, (A, B), p)
    print('five states: says', [posterior(o[1]) for o in out], 'length', len(out)); assert len(out) == 3


def chain(n, w=None):
    """States x, y, z_0, ...; the example of length n - 2."""
    z = lambda i: i + 2
    w = w or [1, 1] + [2**(i//2) for i in range(n - 2)]
    A = [0, 0] + [1 + i//2 for i in range(n - 2)]; B = [0, 0] + [(i + 1)//2 for i in range(n - 2)]
    return w, {0} | {z(i) for i in range(0, n - 2, 2)}, (A, B)


def path(n):
    k = n//2; A = [i//2 for i in range(2*k)]; B = [(i + 1)//2 for i in range(2*k)]
    E = set(range(1, 2*k, 2))
    if n % 2: A.append(-1); B.append(0); E.add(2*k)
    return [1]*n, E, (A, B), k - 1


def aumann(n):
    """The example of the paper of 1982 on k^2 equally likely states, with n - k^2 further states."""
    k = isqrt(n); A = [i//k for i in range(k*k)] + [-1 - i for i in range(n - k*k)]
    B = [i//(k + 1) for i in range(k*k)] + [0]*(n - k*k)
    return [1]*n, {i*(k + 1) for i in range(k)} | set(range(k*k, n)), (A, B)


def changes(out): return sum(a[1][0]*b[1][1] != b[1][0]*a[1][1] for a, b in zip(out, out[1:]))


def families():
    for n in range(4, 41):
        assert max(len(replay(*chain(n), 0, s)) for s in (0, 1)) == n - 2
        w, E, P, x = path(n); assert max(len(replay(w, E, P, x, s)) for s in (0, 1)) == (n + 1)//2
        out = replay(*aumann(n), 0); k = isqrt(n)
        assert len(out) == 2*k - 2 + (n > k*k) and changes(out) >= 2*k - 3
    print('any prior, n = 4..40: length n - 2; uniform prior: length ceil(n/2); 1982 example: at least 2 floor(sqrt n) - 3 changes')
    w, E, P = chain(8); print('eight states, weights', w, 'says', [posterior(o[1]) for o in max((replay(w, E, P, 0, s) for s in (0, 1)), key=len)])
    for n in range(2, 31):
        w = [3*n + i for i in range(n)]; A = [(i + 1)//2 for i in range(n)]; B = [i//2 for i in range(n)]
        out = max((replay(w, set(range(1, n, 2)), (A, B), 0, s, 'action') for s in (0, 1)), key=len)
        said = [t[0] >= t[1] for _, t, _, _ in out]; assert len(out) == n - 1 and all(a != b for a, b in zip(said, said[1:]))
    print('better of two actions, n = 2..30, different weights: length n - 1, the two speakers contradict each other each time')


def ten():
    red = [1, Q(1, 2)]; N = lambda a, b=0: Num([a, b], red); r, one, h = N(0, 1), N(1), N(Q(1, 2), Q(1, 2))     # r^2 = 1 + r/2
    # p0..p4, q0..q3, u
    w = [r, one, h, h, r, one, r, r, one, one]; E = {0, 1, 2, 3, 4, 9}
    X = partition(10, [[0, 5], [1, 2, 3, 6, 7], [4, 8], [9]]); Y = partition(10, [[0, 6, 9], [1, 5], [2, 3, 7, 8], [4]])
    out = replay(w, E, (X, Y), 0); print('ten states, ratio (1 + sqrt 17)/4: length', len(out), 'public sets', [len(o[2]) for o in out]); assert len(out) == 6


TABLE = {3: ([3428945], [2739215]), 4: ([2739208], [3428938]), 5: ([3431116]*2, [2739211]*2), 6: ([3427533]*2, [2746292]*3),
         7: ([2862124]*2, [3431090]), 8: ([3431022], [2862090]*2), 9: ([2739198], []), 10: ([], [2739198]), 11: ([2952642], []),
         12: ([], [2952642]), 13: ([3182718], []), 14: ([], [3182718]), 15: ([3430722], []), 16: ([], [3430722])}


def thirty_two():
    w, E, A, B = [3170766, 2941554, 2941554, 3170766], {0, 2}, [0, 0, 1, 1], [0, 1, 1, 0]          # e0, f0, e1, f1
    for l, (e, f) in TABLE.items():
        for side, ws in ((1, e), (0, f)):
            for x in ws:
                if side: E.add(len(w))
                w.append(x); A.append(l//2); B.append((l + 1)//2)
    E.add(len(w)); w.append(3000000); A.append(0); B.append(-1)
    assert all(Q(sum(w[i] for i in I if i in E), sum(w[i] for i in I if i not in E)) == Q(83, 77) for c, I in cells(A, range(31)).items() if c != 8)
    assert all(sum(w[i] if i in E else -w[i] for i in I) == 0 for I in cells(B, range(31)).values())
    out = replay(w, E, (A, B), 0, 1); s = Q(max(w), min(w)); assert s < Q(12526, 10000) and len(out) == 17
    print('thirty-two states: n', len(w), 'length', len(out), 'ratio', s, '= %.6f' % s)


def spread_two():
    for m in range(2, 7):
        red = [2] + [0]*(m - 1); rho = lambda i: Num([2**(i//m) if j == i % m else 0 for j in range(m)], red)
        for k in range(1, 2*m + 3):
            n = 2*m + k + 1                      # E_i = 2i, F_i = 2i+1, z_i = 2m+i, free state last
            w = [rho(i//2) for i in range(2*m)] + [rho(i//2) for i in range(k)] + [rho(0)]
            E = set(range(0, 2*m, 2)) | set(range(2*m, 2*m + k, 2)) | {n - 1}
            X = [i//2 for i in range(2*m)] + [m + i//2 for i in range(k)]; Y = [(i + 1)//2 % m for i in range(2*m)] + [0 if i == 0 else m + (i + 1)//2 for i in range(k)]
            if k % 2: X.append(0); Y.append(-1)   # z_(k-1) is alone for X, so Y has complete cells
            else: X.append(-1); Y.append(0)
            assert max(len(replay(w, E, (X, Y), x, s)) for x in range(2*m) for s in (0, 1)) == n - m
    print('ratio two: length n - m for 2 <= m <= 6 and 1 <= k <= 2m + 2, n = 2m + k + 1')


def listener():
    sizes = []
    for t in range(2, 16):
        # layers as in the text: person 0 = X, person 1 = Y; states are (weight, in E, X-cell, Y-cell)
        st = [(1, 1, 'x0', 'a'), (2, 0, 'x1', 'a')]; top = [None, st[:]]
        add = {2: [(1, 0, 'x0', 'b'), (2, 1, 'x1', 'b')], 3: [(3, 1, 'c', 'a')], 4: [(1, 1, 'x0', 'd'), (1, 0, 'x0', 'd'), (3, 0, 'c', 'd')], 5: [(14, 0, 'e', 'a'), (7, 0, 'e', 'b')]}
        o = {0: None, 1: Q(1, 2), 2: Q(1), 3: Q(2), 4: Q(1), 5: Q(1, 4)}
        for j in range(2, t):
            if j <= 5: new = add[j]
            else:
                o[j] = o[j - 2]; old = top[j - 1]; me = 0 if j % 2 else 1     # X_j = X for odd j; the listener is 1 - me
                e, f = sum(s[0] for s in old if s[1]), sum(s[0] for s in old if not s[1]); H = 'a' if me == 0 else 'x0'; H2 = old[0][3 - me]
                need = o[j]*f - e; third = (need, 1) if need > 0 else (-need/o[j], 0); assert need != 0
                for eps in (Q(1), Q(2)):
                    raw = [(o[j]*eps, 1, H), (eps, 0, H), (third[0], third[1], H2)]
                    oe, of = sum(s[0] for s in raw if s[1]), sum(s[0] for s in raw if not s[1])
                    if oe != o[j - 1]*of: break
                else: raise AssertionError
                new = [(a, b, f'l{j}', c) if me == 0 else (a, b, c, f'l{j}') for a, b, c in raw]
            top.append(new); st += new
        st.append((1, 1, 'free', 'a') if t % 2 else (1, 1, 'x0', 'free')); n = len(st); sizes.append(n)
        P = ([s[2] for s in st], [s[3] for s in st]); out = replay([Q(s[0]) for s in st], {i for i, s in enumerate(st) if s[1]}, P, 0, 0 if t % 2 else 1)
        assert len(out) == t == direct(out, P, 0)
    print('direct announcements t = 2..15: states used', sizes); assert sizes == [3, 5, 6, 9] + [3*t - 7 for t in range(6, 16)]


# ---------------------------------------------------------------- complete searches
def partitions(n):
    out = [[]]
    for _ in range(n): out = [p + [c] for p in out for c in range(max(p, default=-1) + 2)]
    return [tuple(sum(1 << i for i in range(n) if p[i] == c) for c in range(max(p) + 1)) for p in out]


def search(w, say='posterior', whole=True):
    """Largest length and largest number of changes over all events, pairs of partitions, first speakers and true states.
    States of equal weight are interchangeable, so the event may be taken as an initial segment of each class of equal weights."""
    n = len(w); P = partitions(n); full = (1 << n) - 1; W = [sum(w[i] for i in range(n) if m >> i & 1) for m in range(1 << n)]
    classes = [[i for i in range(n) if w[i] == v] for v in sorted(set(w))]; events = [0]
    for c in classes: events = [e | sum(1 << i for i in c[:k]) for e in events for k in range(len(c) + 1)]
    best = [0, 0]
    for E in events:
        if E in (0, full): continue
        rank = {}; val = [0]*(full + 1)
        for m in range(1, full + 1):
            v = (W[m & E]*2 >= W[m]) if say == 'action' else Q(W[m & E], W[m]); val[m] = rank.setdefault(v, len(rank))
        seen = set()
        for A in P:
            key = canon(A, E, classes, n)
            if key in seen: continue             # one partition A from each orbit of the symmetries that fix weights and event
            seen.add(key)
            for B in P:
                for first in (0, 1): run(full, (A, B), first, val, None, 0, 0, best)
    return best


def canon(A, E, classes, n):
    kinds = [sum(1 << i for i in c if (E >> i & 1) == s) for c in classes for s in (0, 1)]
    return tuple(sorted(tuple((b & k).bit_count() for k in kinds) for b in A))


def run(S, parts, who, val, last, length, ch, best):
    idle = 0
    while idle < 2:
        groups = {}
        for b in parts[who]:
            if b & S: groups[val[b & S]] = groups.get(val[b & S], 0) | b & S
        if len(groups) > 1:
            for v, T in groups.items(): run(T, parts, 1 - who, val, v, length + 1, ch + (last is not None and last != v), best)
            return
        idle += 1; who = 1 - who
    if length > best[0]: best[0] = length
    if ch > best[1]: best[1] = ch


def searches():
    res = {n: search([1]*n) for n in range(2, 8)}
    print('uniform prior, all cases, n = 2..7: longest', [res[n][0] for n in res], 'most changes', [res[n][1] for n in res])
    assert all(res[n][0] == (n + 1)//2 for n in res)
    print('uniform prior, better of two actions, n = 2..7: longest', [search([1]*n, 'action')[0] for n in range(2, 8)])
    four = {search(list(w))[0] for w in multisets(range(1, 6), 4)}; print('four states, weights at most 5: longest', max(four)); assert max(four) == 2
    count = [0, 0]
    for w in multisets(range(1, 5), 5):
        L = search(list(w))[0]
        prod = any(w[a]*w[b] == w[c]*w[d] for a in range(5) for b in range(5) for c in range(5) for d in range(5) if len({a, b, c, d}) == 4)
        assert L == (3 if prod else 2); count[prod] += 1
    print('five states, weights at most 4: length 3 for the', count[1], 'priors with pq = rt for four states, length 2 for the other', count[0])


if __name__ == '__main__':
    five(); families(); ten(); thirty_two(); spread_two(); listener(); searches()
