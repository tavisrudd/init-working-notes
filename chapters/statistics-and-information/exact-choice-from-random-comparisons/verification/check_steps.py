"""Checks two steps of proofs on small cases.

1. Rational arithmetic, theorem on the truncated estimate: for chains made from pairs with winners, the function
   Phi(x,y) = H(x,y) + H(y,u) - H(u,y), H = mean hitting time, is symmetric; with u chosen as in the proof Phi(x,x) >= 0; its mean drops by
   exactly 2 in each step of two copies that have not met; and the mean meeting time is at most the largest mean hitting time.
2. Floating point, lemma on computing the estimate: the descent with rounding reaches a gradient with sum of sizes at most 1 within 15 N^3
   steps, also if the maximum likelihood estimate does not exist; seeds fixed.
Usage: python3 check_steps.py ; a few seconds; the output must equal check_steps.txt.
"""
import math, random
from fractions import Fraction as F


def solve(A, b):
    n = len(A)
    M = [r[:] + [c] for r, c in zip(A, b)]
    for i in range(n):
        k = next(j for j in range(i, n) if M[j][i])
        M[i], M[k] = M[k], M[i]
        M[i] = [v / M[i][i] for v in M[i]]
        for j in range(n):
            if j != i and M[j][i]:
                M[j] = [a - M[j][i] * c for a, c in zip(M[j], M[i])]
    return [r[n] for r in M]


def chain(n, D, Q, p):
    a = [[F(0)] * n for _ in range(n)]
    for (x, y), q in Q.items():
        a[x][y] = q * D[y] / (D[x] + D[y]) * min(F(1), p[x] / p[y])
        a[y][x] = q * D[x] / (D[x] + D[y]) * min(F(1), p[y] / p[x])
    return a


cases = [
    ('path 3, flat', 3, [1, 1, 1], {(0, 1): F(1, 2), (1, 2): F(1, 2)}, [1, 1, 1]),
    ('path 5, two modes', 5, [8, 3, 1, 4, 9], {(i, i + 1): F(1, 4) for i in range(4)}, [1, 1, F(1, 2), 1, 1]),
    ('graph 5', 5, [2, 5, 1, 3, 7], {(0, 1): F(1, 6), (1, 2): F(1, 3), (2, 3): F(1, 12), (3, 4): F(1, 4), (0, 4): F(1, 12), (1, 3): F(1, 12)}, [1, 1, F(1, 4), F(2, 3), 1]),
    ('star 5', 5, [1, 6, 2, 5, 3], {(0, i): F(i, 10) for i in range(1, 5)}, [F(1, 3), 1, 1, 1, 1]),
]
for name, n, D, Q, p in cases:
    a = chain(n, [F(d) for d in D], Q, [F(x) for x in p])
    H = [[F(0)] * n for _ in range(n)]
    for y in range(n):
        idx = [x for x in range(n) if x != y]
        A = [[(sum(a[x]) if x == z else 0) - a[x][z] for z in idx] for x in idx]
        for x, v in zip(idx, solve(A, [F(1)] * len(idx))):
            H[x][y] = v
    u = min(range(n), key=lambda x: H[x][0] - H[0][x])
    Phi = [[H[x][y] + H[y][u] - H[u][y] for y in range(n)] for x in range(n)]
    ok = all(Phi[x][y] == Phi[y][x] for x in range(n) for y in range(n)) and all(Phi[x][x] >= 0 for x in range(n))
    pairs = [(x, y) for x in range(n) for y in range(n) if x != y]
    pos = {s: i for i, s in enumerate(pairs)}
    A = [[F(0)] * len(pairs) for _ in pairs]
    for (x, y), i in pos.items():
        moves = [(z, y, a[x][z]) for z in range(n) if z != x] + [(x, z, a[y][z]) for z in range(n) if z != y]
        ok &= sum(q * (Phi[s][t] - Phi[x][y]) for s, t, q in moves) == -2
        A[i][i] += sum(q for _, _, q in moves)
        for s, t, q in moves:
            if s != t:
                A[i][pos[s, t]] -= q
    meet = max(solve(A, [F(1)] * len(pairs)))
    top = max(max(r) for r in H)
    ok &= meet <= top
    print(f'{name:18s} symmetric, nonnegative at a meeting, drop 2 in each step: {ok}; largest mean meeting time {float(meet):.3f} <= largest mean hitting time {float(top):.3f}')

print('descent: samples, items, steps, 15 N^3, sum of sizes of the gradient, spread of log(estimate/weights)')
rng = random.Random(7)
for n, N in ((4, 4), (5, 30), (6, 300), (6, 1000)):
    D = [2.0 ** -min(i, n - 1 - i) for i in range(n)]
    data = []
    for _ in range(N):
        i = rng.randrange(n - 1)
        up = rng.random() < D[i + 1] / (D[i] + D[i + 1])
        data.append((i + 1, i) if up else (i, i + 1))                       # winner, loser
    count = {}
    for e in data:
        count[e] = count.get(e, 0) + 1

    def grad(y):
        g = [0.0] * n
        for (w, l), k in count.items():
            s = k / (1 + math.exp(y[w] - y[l]))
            g[l] += s
            g[w] -= s
        return g
    y, steps = [0.0] * n, 0
    while True:
        gh = [round(v * 16 * N) / (16 * N) for v in grad(y)]
        if sum(map(abs, gh)) <= 0.75:
            break
        y = [a - v / N for a, v in zip(y, gh)]
        steps += 1
    z = [a - math.log(d) for a, d in zip(y, D)]
    r = sum(map(abs, grad(y)))
    assert r <= 1 and steps <= 15 * N ** 3
    print(f'{N:6d} {n:3d} {steps:8d} {15 * N ** 3:14d} {r:8.3f} {max(z) - min(z):8.3f}')
print('ALL AS EXPECTED')
