"""Exact checks (integers, fractions, Eisenstein integers) of finite facts used in the proofs. Standard library, about a second.
A  three points with an obtuse angle in an orbit of A4 and of He3: the squared distances
B  the S3 matrix (4; 1,1; 0,3,3) is the circulant matrix (4,3,1,0,1,3)
C  the S3 function (16; 3,3; 0,15,7): two spectral zeros, and the plane matrix has determinant 0
D  the sets S: symmetric, no sum in S, generating, and an odd number of elements with sum 0
E  the decomposition of doubly nonnegative functions on Z6 into six generators, on a grid of values
F  Z5 and Z6: sums of the cut distances of the translates of B
G  three matrices of roots of unity: orthogonal rows, order of G, solutions of 2x=0, sum of f, and n does not divide |G|
Run: python3 checks.py ; the output must equal checks.txt"""
import itertools
from fractions import Fraction as F


# A
def dist(p, q):
    return sum((a - b) ** 2 for a, b in zip(p, q))


u, gu, hu = (2, 1, 0), (2, -1, 0), (0, 2, 1)
print('A A4:', dist(gu, hu), '>', dist(gu, u), '+', dist(hu, u), dist(gu, hu) > dist(gu, u) + dist(hu, u))


def norm(a):                                  # |x + y w|^2, w a cube root of unity
    return a[0] ** 2 - a[0] * a[1] + a[1] ** 2


def edist(p, q):
    return sum(norm((a[0] - b[0], a[1] - b[1])) for a, b in zip(p, q))


u, gu, hu = ((1, -1), (1, 0), (0, 0)), ((1, -1), (0, 1), (0, 0)), ((0, 0), (1, -1), (1, 0))
print('A He3:', edist(gu, hu), '>', edist(gu, u), '+', edist(hu, u), edist(gu, hu) > edist(gu, u) + edist(hu, u))

# B, C
S3 = list(itertools.permutations(range(3)))
mul = lambda p, q: tuple(p[i] for i in q)
inv = lambda p: tuple(p.index(i) for i in range(3))
odd = lambda p: sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3)) % 2
e = (0, 1, 2)
s1, s2 = [p for p in S3 if odd(p)][:2]
t = mul(mul(s1, s2), s1)
f = {p: 4 if p == e else 1 if not odd(p) else 0 if p == t else 3 for p in S3}
x = [e]
for i in range(5):
    x.append(mul(x[-1], s1 if i % 2 == 0 else s2))
row = (4, 3, 1, 0, 1, 3)
print('B circulant:', len(set(x)) == 6 and all(f[mul(inv(x[i]), x[j])] == row[(j - i) % 6] for i in range(6) for j in range(6)))
c = (0, 15, 7)
q = sum(a * a for a in c) - c[0] * c[1] - c[0] * c[2] - c[1] * c[2]
print('C trivial', 16 + 6 + sum(c), 'sign', 16 + 6 - sum(c), 'plane: trace', 2 * (16 - 3), 'determinant', (16 - 3) ** 2 - q)


# D
def test_set(G, mu, one, S, word):
    symmetric = all(any(mu(s, r) == one for r in S) for s in S) and one not in S
    free = all(mu(a, b) not in S for a in S for b in S)
    seen, front = {one}, [one]
    while front:
        y = front.pop()
        for s in S:
            if mu(y, s) not in seen:
                seen.add(mu(y, s))
                front.append(mu(y, s))
    p = one
    for s in word:
        assert s in S
        p = mu(p, s)
    return symmetric and free and len(seen) == G and len(word) % 2 == 1 and p == one


def add(ms):
    return lambda a, b: tuple((i + j) % m for i, j, m in zip(a, b, ms))


cases = [('Z%d' % n, (n,), [(1,), (n - 1,)], [(1,)] * n) for n in range(5, 40, 2)] + [
    ('Z8', (8,), [(1,), (7,), (4,)], [(1,)] * 4 + [(4,)]),
    ('Z12', (12,), [(2,), (10,), (3,), (9,)], [(2,)] * 3 + [(3,)] * 2),
    ('Z4^2', (4, 4), [(1, 0), (3, 0), (0, 1), (0, 3), (2, 2)], [(1, 0)] * 2 + [(0, 1)] * 2 + [(2, 2)]),
    ('Z2^2xZ4', (2, 2, 4), [(0, 0, 1), (0, 0, 3), (1, 0, 0), (0, 1, 0), (1, 1, 2)], [(0, 0, 1)] * 2 + [(1, 0, 0), (0, 1, 0), (1, 1, 2)]),
    ('Z2^4', (2,) * 4, [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1)], [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 1, 1, 1)]),
    ('Z2xZ6', (2, 6), [(1, 0), (0, 3), (1, 1), (1, 5)], [(1, 1)] * 3 + [(1, 0), (0, 3)])]
result = {}
for name, ms, S, word in cases:
    order = 1
    for m in ms:
        order *= m
    result[name] = test_set(order, add(ms), tuple(0 for _ in ms), S, word)
s, r, z = (0, 3, 2, 1), (1, 0, 3, 2), (2, 3, 0, 1)      # D4 on the corners of a square
perm = lambda p, q: tuple(p[i] for i in q)
result['D4'] = test_set(8, perm, (0, 1, 2, 3), [s, r, z], [s, r, s, r, z])
print('D odd n from 5 to 39:', all(result['Z%d' % n] for n in range(5, 40, 2)), '; others:', *[k + ' ' + str(v) for k, v in result.items() if k[0] == 'D' or k in ('Z8', 'Z12', 'Z4^2', 'Z2^2xZ4', 'Z2^4', 'Z2xZ6')])

# E
gens = {'one': (1, 1, 1, 1), 'even': (1, 0, 1, 0), 'half': (1, 0, 0, 1), 'pair': (2, 1, 0, 0), 'f6': (4, 3, 1, 0)}
ok = True
for f1, f2, f3 in itertools.product(range(13), repeat=3):
    m = (f2 + f3 - f1, f1 + f2 - f3, 2 * f1 - 2 * f2 + f3)
    f0 = max(m)
    for i in range(3):
        if m[i] < f0:
            continue
        if i == 0:
            w = {'one': f1, 'even': f2 - f1, 'half': f3 - f1}
        elif i == 1:
            w = {'one': f3, 'even': F(3 * f2 - f1 - 2 * f3, 3), 'f6': F(f1 - f3, 3)}
        elif f2 <= f3:
            w = {'one': f2, 'half': f3 - f2, 'pair': f1 - f2}
        else:
            w = {'one': f3, 'f6': f2 - f3, 'pair': f1 + 2 * f3 - 3 * f2}
        ok &= min(w.values()) >= 0 and tuple(sum(v * gens[k][j] for k, v in w.items()) for j in range(4)) == (f0, f1, f2, f3)
print('E Z6 decomposition, values 0..12:', ok)


# F
def cuts(n, B):
    return tuple(sum(((0 - y) % n in B) != ((d - y) % n in B) for y in range(n)) for d in range(1, n // 2 + 1))


print('F Z5:', cuts(5, {0, 1}), cuts(5, {0, 2}), 'Z6:', cuts(6, {0, 3}), cuts(6, {0, 2, 4}), cuts(6, {0, 1}), cuts(6, {0, 1, 2}))


# G
def size2(v, q):                              # |sum of w^v_i|^2 for w = exp(2 pi i/q), q = 2, 3, 4
    k = [v.count(j) for j in range(q)]
    if q == 2:
        return (k[0] - k[1]) ** 2
    if q == 3:
        return k[0] ** 2 + k[1] ** 2 + k[2] ** 2 - k[0] * k[1] - k[0] * k[2] - k[1] * k[2]
    return (k[0] - k[2]) ** 2 + (k[1] - k[3]) ** 2


def group(H, q):
    n = len(H)
    diff = lambda a, b: tuple((i - j) % q for i, j in zip(a, b))
    orthogonal = all(size2(diff(a, b), q) == 0 for a, b in itertools.combinations(H, 2))
    gen = [(1,) * n] + [diff(h, H[0]) for h in H[1:]]
    K = {(0,) * n}
    front = list(K)
    while front:
        y = front.pop()
        for g in gen:
            v = tuple((i + j) % q for i, j in zip(y, g))
            if v not in K:
                K.add(v)
                front.append(v)
    N = len(K) // q
    two = sum(all((2 * a - 2 * v[0]) % q == 0 for a in v) for v in K) // q
    total = F(sum(size2(v, q) for v in K), n * n * q)
    print(f'G n={n} q={q}: orthogonal {orthogonal}, |G|={N}, solutions of 2x=0: {two}, sum of f={total}, n divides |G|: {N % n == 0}')


group([tuple(map(int, w)) for w in ('000000', '001122', '010221', '012012', '022101', '021210')], 3)
C = [[0 if k == l else 1 if 0 in (k, l) or (k - l) % 5 in (1, 4) else -1 for l in range(6)] for k in range(6)]
group([tuple(1 if k == l else 0 if C[k][l] == 1 else 2 for l in range(6)) for k in range(6)], 4)
squares = {i * i % 11 for i in range(1, 11)}
group([(0,) * 12] + [(0,) + tuple(0 if (l - k) % 11 in squares else 1 for l in range(11)) for k in range(11)], 2)
