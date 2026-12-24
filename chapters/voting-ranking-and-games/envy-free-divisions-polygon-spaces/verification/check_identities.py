"""Exact checks of the chapter on small cases, in integers. No proof uses them.

Part 1: the worked examples with 4 and 5 goods.
Part 2: random generic valuations with 3 to 7 goods (fixed seed). Intersection numbers come from the signed
sum over short sets (Konno, Takakura), Betti numbers from Klyachko's formula, and envy-free divisions are listed.
  count     the squared-distance formula, and the sphere of radius 2^(m-2)
  walsh     intersection numbers against Walsh coefficients
  decide    equal intersection numbers iff no envy-free division, or both dictators
  betti     differences of Betti numbers and, for m odd, of signatures, as sums over the divisions
  euler     Euler characteristic and signature from the game
  power     each Banzhaf count, from intersection numbers and from the two smaller polygon spaces
  bound     b_2k - b_(2k-2) = C(m-1,k) - w_(k+1) >= 0
  ring      3 to 6 goods, the first 15 valuations each: the functions a_S have the stated degrees, are independent,
            and their number is right; the rank of the pairing equals b_2r (ranks modulo the prime 1000003)
Not tested: the Macaulay inequality, and the statement on odd nondecreasing functions that are not weighted games.
Usage: python3 check_identities.py
"""
import random
from math import comb

Q = 1000003
size = lambda S: bin(S).count('1')


def game(u):
    total = sum(u)
    margin = [2 * sum(x for i, x in enumerate(u) if S >> i & 1) - total for S in range(1 << len(u))]
    return None if 0 in margin else [1 if x > 0 else -1 for x in margin]


def walsh(f):
    """2^m times the coefficients; bit i of S is set when the entry i of the ballot is 1."""
    n = len(f)
    return [sum(f[S] * (-1) ** size(T & ~S) for S in range(n)) for T in range(n)]


class Space:
    def __init__(self, u):
        self.u, self.m, self.f = u, len(u), game(u)
        m, f = self.m, self.f
        everything = range(1 << m)
        self.long = [S for S in everything if f[S] > 0]
        self.eta = [sum(1 if S >> i & 1 else -1 for S in self.long) for i in range(m)]
        self.w = [sum(size(S) == s for S in self.long) for s in range(m + 1)]
        self.b, run = [], 0
        for k in range(m - 2):
            run += comb(m - 1, k) - self.w[k + 1]
            self.b.append(run)
        self.chi, self.sign = sum(self.b), sum((-1) ** k * x for k, x in enumerate(self.b))
        # exponents even exactly on T, so the sign of R is (-1)^|R and T|
        self.I = {}
        for T in everything:
            if size(T) % 2 and size(T) >= 3:
                twice = -sum((-1) ** size(R & T) for R in everything if f[R] < 0)
                assert twice % 2 == 0
                self.I[T] = twice // 2
        self.dictator = 2 * max(u) > sum(u)


def divisions(x, y):
    return [A for A in range(1 << x.m) if x.f[A] > 0 > y.f[A]]


def distance(x, y):
    """Four times the squared distance."""
    return 4 * sum((x.I[T] - y.I[T]) ** 2 for T in x.I) + sum((a - b) ** 2 for a, b in zip(x.eta, y.eta))


def rank(rows):
    rows, k = [[x % Q for x in r] for r in rows], 0
    for c in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(k, len(rows)) if rows[i][c]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        inverse = pow(rows[k][c], -1, Q)
        rows[k] = [x * inverse % Q for x in rows[k]]
        for i in range(len(rows)):
            if i != k and rows[i][c]:
                z = rows[i][c]
                rows[i] = [(a - z * b) % Q for a, b in zip(rows[i], rows[k])]
        k += 1
    return k


def ring(x):
    m, f, F, full = x.m, x.f, walsh(x.f), (1 << x.m) - 1
    for r in range(m - 2):
        level = lambda d: [O for O in range(1 << m) if size(O) <= d and (size(O) - d) % 2 == 0]
        domain, dual, relations = level(r), level(m - 3 - r), []
        if rank([[F[full ^ O ^ P] for P in dual] for O in domain]) != x.b[r]:
            return False
        for S in x.long:
            if size(S) <= r + 1:
                a = [(E & S == S) + (-1) ** r * (E & S == 0) for E in range(1 << m)]
                A, B = walsh(a), walsh([p * q for p, q in zip(a, f)])
                if any(A[O] for O in range(1 << m) if O not in domain) or any(B[O] for O in range(1 << m) if size(O) > r + 1):
                    return False
                relations.append([A[O] for O in domain])
        if len(relations) != len(domain) - x.b[r] or rank(relations) != len(relations):
            return False
    return True


def sample(m, rng):
    while True:
        top, power = rng.choice([2, 3, 5, 9, 30, 1000]), rng.choice([1, 2, 4])
        u = [1 + int(top * rng.random() ** power) for _ in range(m)]
        if game(u):
            return Space(u)


def examples():
    x, y = Space([2, 1, 1, 1]), Space([1, 2, 2, 2])
    names = lambda A, m: ''.join(str(i + 1) for i in range(m) if A >> i & 1)
    print('u=(2,1,1,1), v=(1,2,2,2): first shares', [names(A, 4) for A in divisions(x, y)])
    for z in (x, y):
        print('  int c_i', [z.I[15 ^ 1 << i] for i in range(4)], 'eta', z.eta, 'betti', z.b)
    print('  squared distance', distance(x, y) / 4, 'over 8 is', distance(x, y) / 32)
    x, y = Space([1] * 5), Space([5, 1, 1, 1, 1])
    print('u=(1,1,1,1,1), v=(5,1,1,1,1): first shares', [names(A, 5) for A in divisions(x, y)])
    print('  betti', x.b, y.b, 'chi', x.chi, 'signature', x.sign, 'int p', x.I[31], 'int c_i c_j', {x.I[T] for T in x.I if size(T) == 3})
    print('  distance formula', distance(x, y) / 4 / 16)


def main():
    examples()
    rng = random.Random(2131)
    for m in range(3, 8):
        bad = dict.fromkeys(('count', 'walsh', 'decide', 'betti', 'euler', 'power', 'bound', 'ring'), 0)
        number = 60 if m < 7 else 20
        for trial in range(number):
            x, y = sample(m, rng), sample(m, rng)
            F, ef = walsh(x.f), divisions(x, y)
            bad['count'] += distance(x, y) != len(ef) * 2 ** (m + 1) or 4 * sum(i * i for i in x.I.values()) + sum(e * e for e in x.eta) != 4 ** (m - 1)
            bad['walsh'] += any(4 * x.I[T] != -F[T] for T in x.I)
            bad['decide'] += (x.I == y.I) != (not ef or (x.dictator and y.dictator))
            change = [sum((k < size(A) - 1) - (k < m - size(A) - 1) for A in ef) for k in range(m - 2)]
            bad['betti'] += change != [a - b for a, b in zip(x.b, y.b)]
            if m % 2:
                bad['betti'] += x.sign - y.sign != sum((-1) ** size(A) for A in ef)
            bad['euler'] += 2 * x.chi != sum(x.eta) - 2 ** (m - 1) or x.sign != (x.I[(1 << m) - 1] if m % 2 else 0)
            for j in range(m):
                if not x.dictator:
                    bad['power'] += x.eta[j] != 2 * sum(value for T, value in x.I.items() if T >> j & 1)
                for i in range(m) if m >= 4 else ():
                    if x.u[i] > x.u[j]:
                        rest = [z for k, z in enumerate(x.u) if k not in (i, j)]
                        bad['power'] += x.eta[j] != 2 * (x.chi - Space(rest + [x.u[i] + x.u[j]]).chi - Space(rest + [x.u[i] - x.u[j]]).chi)
            for k in range((m - 3) // 2 + 1):
                h = x.b[k] - (x.b[k - 1] if k else 0)
                bad['bound'] += h != comb(m - 1, k) - x.w[k + 1] or h < 0
            if m <= 6 and trial < 15:
                bad['ring'] += not ring(x)
        if m > 6:
            del bad['ring']
        print('goods', m, 'pairs', number, 'violations', bad)


if __name__ == '__main__':
    main()
