# Block laws with m > 2 are met by a finite machine. Floating point; the fixed point is found by iteration.
#   binary   two letters, words of four letters, a random positive law
#   gaps     three letters, words of three letters, where 000, 012 and 210 do not occur
# For each: the block law is met, the bound for the rate falls with eps, and D_T from the enumeration of all words of the
# record is at most the constant term plus T times the bound.
# Replay: uv run -q --no-project --with numpy python -B longer_words.py     (a few seconds)
import itertools, math
import numpy as np


def stationary(K):
    n = len(K); return np.linalg.lstsq(np.vstack([K.T - np.eye(n), np.ones(n)]), np.r_[np.zeros(n), 1], rcond=None)[0]


class Machine:
    def __init__(self, words, w, eps):
        self.words, self.w = words, w
        self.ctx = sorted({b[:-1] for b in words}); assert self.ctx == sorted({b[1:] for b in words})
        self.i = {c: k for k, c in enumerate(self.ctx)}; self.k = {b: k for k, b in enumerate(words)}
        self.rev = [self.k[b[::-1]] for b in words]; self.f = (eps * (1 - w), eps * w)

    def run(self, Q):
        n = len(self.ctx); K = np.zeros((2 * n, 2 * n)); step = {}
        for s, q in enumerate((Q, Q[self.rev])):
            m = np.zeros(n)
            for b, k in self.k.items(): m[self.i[b[:-1]]] += q[k]
            for b, k in self.k.items():
                for t in (0, 1):
                    a, z = n * s + self.i[b[:-1]], n * t + self.i[b[1:]]
                    K[a, z] = q[k] / m[self.i[b[:-1]]] * (self.f[s] if s != t else 1 - self.f[s]); step[b, s, t] = (a, z)
        mu = stationary(K); B = np.zeros(len(self.words))
        for (b, s, t), (a, z) in step.items(): B[self.k[b]] += mu[a] * K[a, z]
        turn = [n * (1 - s) + self.i[c[::-1]] for s in (0, 1) for c in self.ctx]
        R = sum(mu[a] * K[a, z] * math.log(K[a, z] / K[turn[z], turn[a]]) for a, z in step.values())
        edge = sum(mu[a] * math.log(mu[a]) for a in range(2 * n)) - sum(mu[a] * math.log(mu[turn[a]]) for a in range(2 * n))
        return K, mu, B, R, edge

    def film(self, K, mu, T, letters):
        n = len(self.ctx); last = np.array([c[-1] for c in self.ctx] * 2)
        v = {(a,): mu * (last == a) for a in letters}
        for _ in range(T): v = {u + (a,): (x @ K) * (last == a) for u, x in v.items() for a in letters if x.sum() > 0}
        p = {u: x.sum() for u, x in v.items() if x.sum() > 0}
        return sum(q * math.log(q / p[u[::-1]]) for u, q in p.items())


def case(name, r, m, bad, w, seed):
    words = [b for b in itertools.product(range(r), repeat=m) if b not in bad]
    rng = np.random.default_rng(seed); M = Machine(words, w, .1)
    ctx = M.ctx; A = np.zeros((len(ctx),) * 2); g = rng.uniform(.5, 1.5, len(words))
    norm = {c: sum(g[M.k[b]] for b in words if b[:-1] == c) for c in ctx}
    for b in words: A[M.i[b[:-1]], M.i[b[1:]]] = g[M.k[b]] / norm[b[:-1]]
    q = stationary(A); P = np.array([q[M.i[b[:-1]]] * g[M.k[b]] / norm[b[:-1]] for b in words])
    D = float((P * np.log(P / P[M.rev])).sum()); unmix = lambda v: (v + v[M.rev]) / 2 + (v - v[M.rev]) / 2 / (2 * w - 1)
    print(f'{name}: {len(words)} words of {m} letters, arrow of the block D = {D:.6f}, w = {w}')
    for eps in (.1, .01, .001):
        M = Machine(words, w, eps); Q = unmix(P)
        for _ in range(80): Q = Q + unmix(P - M.run(Q)[2])
        K, mu, B, R, edge = M.run(Q); assert Q.min() > 0 and abs(B - P).max() < 1e-11
        T = 9 if r == 2 else 6; DT = M.film(K, mu, T, range(r)); assert DT <= edge + T * R + 1e-9
        assert abs(M.film(K, mu, m - 1, range(r)) - D) < 1e-9
        print(f'   eps {eps}: block law met within 1e-11, rate at most {R:.7f}; D_{T} = {DT:.6f} <= {edge + T*R:.6f}')


case('binary', 2, 4, set(), .9, 5)
case('gaps', 3, 3, {(0, 0, 0), (0, 1, 2), (2, 1, 0)}, .9, 2)
print('all checks passed')
