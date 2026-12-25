"""Exact checks of the chapter on coalitions of observers and the arrow of time. Standard library, rational arithmetic, seconds.

1 The chain with four states of the introduction: each observer alone sees fair coin tosses, both together do not see a reversible record.
2 The chain of the theorem on fair coins, for two and three observers and every family of coalitions that is closed upwards, not empty
  and without single observers: the other coalitions see fair coin tosses, those of the family do not see a reversible record.
3 One bit that sees the arrow of time next to a fair coin: stationary law and the two word probabilities.
4 The noisy XOR of Lynn, Holmes, Bialek and Schwab, arXiv:2203.01916, equations (E1) to (E3), flips 1/2 and errors 1/10.
5 Two of three observers with nine states.
6 The chains with the least number of states for two, three and four observers, and for three and four yes/no observers a test that no
  smaller set of points carries a flow which every deletion of one observer hides (rank modulo a prime).

"independent" is tested for all words up to the printed length. With --check FILE the program compares its output with FILE."""
from fractions import Fraction as F
from itertools import combinations, product
import sys

LINES = []
def say(*parts): LINES.append(' '.join(map(str, parts)))

def word(X, pi, P, box, w):
    """Probability that the stationary chain shows the word w through the function box."""
    v = {x: pi[x] for x in X if box(x) == w[0]}
    for b in w[1:]:
        v = {y: sum(p * P[x, y] for x, p in v.items()) for y in X if box(y) == b}
    return sum(v.values())

def check_chain(X, pi, P):
    assert sum(pi.values()) == 1 and min(pi.values()) > 0
    assert all(sum(P[x, y] for y in X) == 1 and sum(pi[y] * P[y, x] for y in X) == pi[x] for x in X) and min(P.values()) >= 0

def independent(X, pi, P, box, length, uniform=False):
    """All words up to the length have the product probability; with uniform=True also all answers are equally likely."""
    one = {}
    for x in X: one[box(x)] = one.get(box(x), 0) + pi[x]
    if uniform and len(set(one.values())) > 1: return False
    for l in range(2, length + 1):
        for w in product(sorted(one), repeat=l):
            q = F(1)
            for b in w: q *= one[b]
            if word(X, pi, P, box, w) != q: return False
    return True

def witness(X, pi, P, box, length):
    """First word that differs in probability from its reversal, or None."""
    for l in range(2, length + 1):
        for w in product(sorted(set(map(box, X))), repeat=l):
            if w < w[::-1]:
                a, b = word(X, pi, P, box, w), word(X, pi, P, box, w[::-1])
                if a != b: return w, str(a), str(b)
    return None

def rank_one(X, pi, f, g): return {(x, y): pi[y] * (1 + f[x] * g[y]) for x in X for y in X}
def part(T): return lambda x: tuple(x[i] for i in T)
def signs(d): return list(product((1, -1), repeat=d))
def coalitions(d): return [T for r in range(1, d + 1) for T in combinations(range(d), r)]
def chi(S, x):
    v = 1
    for i in S: v *= x[i]
    return v

def smallest():
    X = signs(2); pi = {x: F(1, 4) for x in X}; e = F(1, 2)
    P = rank_one(X, pi, {x: e * x[0] * x[1] for x in X}, {x: x[0] for x in X}); check_chain(X, pi, P)
    for x in X: say('1 row', x, 'times 8:', *(8 * P[x, y] for y in X))
    for i in (0, 1): assert independent(X, pi, P, part((i,)), 6, True)
    say('1 each observer alone: fair coin tosses, words up to length 6')
    say('1 both:', witness(X, pi, P, part((0, 1)), 2))

def families():
    for d in (2, 3):
        X = signs(d); pi = {x: F(1, 2 ** d) for x in X}; big = [S for S in coalitions(d) if len(S) > 1]
        for r in range(1, len(big) + 1):
            for A in combinations(big, r):
                if any(set(a) < set(b) for a in A for b in A): continue
                m = len(A); f = {x: sum(chi(S, x) for S in A) for x in X}; g = {x: sum(x) for x in X}
                assert min(f[x] * g[y] for x in X for y in X) == -m * d
                P = rank_one(X, pi, {x: F(f[x], 2 * m * d) for x in X}, g); check_chain(X, pi, P)
                for T in coalitions(d):
                    if any(set(S) <= set(T) for S in A): assert witness(X, pi, P, part(T), 2)
                    else: assert independent(X, pi, P, part(T), 4, True)
                say('2 observers', d, 'minimal coalitions', A, 'as stated')

def one_bit():
    X = list(product((0, 1), repeat=2)); pi = dict(zip(X, (F(13, 40), F(12, 40), F(7, 40), F(8, 40))))
    def up(y, c, k): return F(3, 4) if c == 1 and k != y else F(1, 4)
    P = {((y, c), (z, k)): F(1, 2) * (up(y, c, k) if z else 1 - up(y, c, k)) for y, c in X for z, k in X}; check_chain(X, pi, P)
    assert independent(X, pi, P, part((1,)), 6, True)
    a, b = (word(X, pi, P, lambda x: x[0], w) for w in ((0, 0, 1, 0), (0, 1, 0, 0)))
    assert (a, b) == (F(417, 5120), F(408, 5120)); say('3 the bit y: 0010 has probability', a, 'and 0100 has', b)

def noisy_xor():
    flip, err = F(1, 2), F(1, 10); X = list(product((0, 1), repeat=3)); P = {(s, t): F(0) for s in X for t in X}
    for x, y, z in X:
        for v in (0, 1):
            P[(x, y, z), (v, y, z)] += (flip if v != x else 1 - flip) / 3
            P[(x, y, z), (x, v, z)] += (flip if v != y else 1 - flip) / 3
            P[(x, y, z), (x, y, v)] += (1 - err if v == x ^ y else err) / 3
    M = [[P[X[j], X[i]] - (i == j) for j in range(8)] + [F(0)] for i in range(7)] + [[F(1)] * 9]
    for c in range(8):
        p = next(r for r in range(c, 8) if M[r][c]); M[c], M[p] = M[p], M[c]; M[c] = [v / M[c][c] for v in M[c]]
        for r in range(8):
            if r != c: k = M[r][c]; M[r] = [a - k * b for a, b in zip(M[r], M[c])]
    pi = {x: M[i][-1] for i, x in enumerate(X)}; check_chain(X, pi, P)
    for T in combinations(range(3), 2):
        name = ''.join('xyz'[i] for i in T); assert witness(X, pi, P, part(T), 2) is None
        say('4 pair', name, 'reversible for words of two letters; three letters:', witness(X, pi, P, part(T), 3))
    say('4 all three, two letters:', witness(X, pi, P, part((0, 1, 2)), 2))

def nine_states():
    X = [((r) % 3, (r + s) % 3, (r + 2 * s) % 3) for r in range(3) for s in range(3)]; slope = {x: (x[1] - x[0]) % 3 for x in X}
    pi = {x: F(1, 9) for x in X}; K = (F(1, 6), F(1, 2), F(1, 3)); P = {(x, y): K[(slope[y] - slope[x]) % 3] / 3 for x in X for y in X}
    check_chain(X, pi, P)
    for i in range(3): assert independent(X, pi, P, part((i,)), 5, True)
    assert all(len({part(T)(x) for x in X}) == 9 for T in combinations(range(3), 2)); assert witness(X, pi, P, part((0, 1)), 2)
    say('5 nine states: single observers see independent uniform answers, words up to length 5; each pair determines the state')

def hidden_flow(C, p=1000003):
    """Is there J(x,y) = -J(y,x), not 0, on the points C whose sums vanish when any one coordinate is deleted? Rank modulo p.
    Full rank modulo p gives full rank over the rationals, so the answer False is exact."""
    n, var = len(C), {q: k for k, q in enumerate(combinations(range(len(C)), 2))}; rows = []
    for i in range(len(C[0])):
        cells = {}
        for k, x in enumerate(C): cells.setdefault(x[:i] + x[i + 1:], []).append(k)
        for s, t in combinations(cells.values(), 2):
            row = [0] * len(var)
            for a in s:
                for b in t: row[var[min(a, b), max(a, b)]] += 1 if a < b else -1
            rows.append(row)
    rank = 0
    for c in range(len(var)):
        k = next((r for r in range(rank, len(rows)) if rows[r][c] % p), None)
        if k is None: return True
        rows[rank], rows[k] = rows[k], rows[rank]; inv = pow(rows[rank][c], -1, p)
        for r in range(rank + 1, len(rows)):
            m = rows[r][c] * inv % p
            if m: rows[r] = [(a - m * b) % p for a, b in zip(rows[r], rows[rank])]
        rank += 1
    return False

def least_states():
    for d in (2, 3, 4):
        A, B = range((d + 1) // 2), range((d + 1) // 2, d); X = [x for x in product((0, 1), repeat=d) if not any(x[i] for i in A) or not any(x[i] for i in B)]
        n = len(X); assert n == 2 ** len(A) + 2 ** len(B) - 1; pi = {x: F(1, n) for x in X}
        f = {x: F(0) if any(x[i] for i in B) else F((-1) ** sum(x), 2) for x in X}; g = {x: 0 if any(x[i] for i in A) else (-1) ** sum(x) for x in X}
        P = rank_one(X, pi, f, g); check_chain(X, pi, P); rest = [tuple(j for j in range(d) if j != i) for i in range(d)]
        assert all(independent(X, pi, P, part(T), 4 if d < 4 else 3) for T in rest) and witness(X, pi, P, part(range(d)), 2)
        fair = [T for T in rest if independent(X, pi, P, part(T), 2, True)]
        say('6 observers', d, 'states', n, 'all but one: independent in time; coalitions of', d - 1, 'with uniform answers:', len(fair))
    for d, least in ((3, 5), (4, 7)):
        cube = list(product((0, 1), repeat=d))
        for n in range(2, least + 1):   # flipping bits moves one point to the corner 0
            k = sum(hidden_flow(cube[:1] + list(r)) for r in combinations(cube[1:], n - 1)); assert (k > 0) == (n == least)
            say('6 bits', d, 'points', n, 'sets that contain 0 and carry a hidden flow:', k)

if __name__ == '__main__':
    smallest(); families(); one_bit(); noisy_xor(); nine_states(); least_states(); say('ok')
    text = '\n'.join(LINES) + '\n'
    if len(sys.argv) == 3 and sys.argv[1] == '--check':
        if open(sys.argv[2]).read() != text: sys.exit('the output differs')
        print('same output')
    else:
        print(text, end='')
