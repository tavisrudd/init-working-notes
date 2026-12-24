"""The exponent of 3 for K = 8, r = 4, where the small-steps condition fails for one d.
Leading factor of a corner summand: 1 + sum over delta != 0 of (h_delta/h_0) prod v_A^-delta_A prod (kappa_A)_{delta_A} / (m)_{|delta|},
with sum_delta (h_delta/h_0) x^delta = prod_C (1-N_C(x))^-alpha_C prod_j (1-N_j(x))^-1, N_i(x) = sum over A in S of n_i(A) x_A.
Computes this factor modulo 3 for the two dominant vertices, together with prod tau_C^alpha_C prod tau_j mod 3.
Replay: python3 corner_tie.py"""
from fractions import Fraction as Q
from math import factorial as F
from itertools import product
p, r, K = 3, 4, 8
bc = lambda A: bin(A).count('1')
al = {A: F(K) // 120 * F(bc(A)) * F(4 - bc(A)) for A in range(16)}
def v(x):
    x = Q(x); k = 0; a, b = x.numerator, x.denominator
    while a % p == 0: a //= p; k += 1
    while b % p == 0: b //= p; k -= 1
    return k
res = lambda x: x.numerator * pow(x.denominator, -1, p) % p
def solve(M, b):
    n = len(b); M = [[Q(x) for x in row] + [Q(y)] for row, y in zip(M, b)]
    for i in range(n):
        k = next(k for k in range(i, n) if M[k][i]); M[i], M[k] = M[k], M[i]; M[i] = [x / M[i][i] for x in M[i]]
        for k in range(n):
            if k != i: M[k] = [x - M[k][i] * y for x, y in zip(M[k], M[i])]
    return [row[-1] for row in M]
col = lambda A: [1] + [A >> j & 1 for j in range(r)]
def corner(S):
    B = [list(x) for x in zip(*[col(A) for A in S])]; vv = solve(B, [1] + [Q(1, 2)] * r); nb = []
    for C in [A for A in range(16) if A not in S] + ['s%d' % j for j in range(r)]:
        c = col(C) if isinstance(C, int) else [0] + [int(j == int(C[1])) for j in range(r)]
        d = solve(B, c); tau = min(vv[i] / d[i] for i in range(5) if d[i] > 0)
        nb.append((C, tau, [vv[i] - tau * d[i] for i in range(5)])); assert v(tau) == 0 and all(x == 0 or v(x) >= 0 for x in nb[-1][2])
    m = sum(al[A] - 1 for A in S); s = 0; ties = []
    for d in range(1, 22):
        s += v(m - d + 1)
        if s >= d: ties.append((d, s))
    top = max(d for d, _ in ties); mons = [e for e in product(range(top + 1), repeat=5) if sum(e) <= top]
    def mul(f, g):
        h = {}
        for a, x in f.items():
            for b, y in g.items():
                e = tuple(i + j for i, j in zip(a, b))
                if sum(e) <= top: h[e] = (h.get(e, 0) + x * y) % p
        return h
    H = {(0,) * 5: 1}
    for C, tau, n in nb:  # (1-N)^-a = sum binom(a+k-1,k) N^k
        a = al[C] if isinstance(C, int) else 1
        N = {tuple(int(i == j) for j in range(5)): res(n[i]) for i in range(5) if n[i] != 0}
        pw = {(0,) * 5: 1}; G = {}
        for k in range(top + 1):
            b = F(a + k - 1) // F(a - 1) // F(k) if a < 50 else None
            if b is None:
                num = 1
                for i in range(k): num *= a + i
                b = num // F(k)
            for e, x in pw.items(): G[e] = (G.get(e, 0) + b * x) % p
            pw = mul(pw, N)
        H = mul(H, G)
    fall = lambda n, k: 1 if k == 0 else n * fall(n - 1, k - 1)
    rho = Q(0); 
    for d, s in ties:
        assert s == d
        for e in mons:
            if sum(e) == d and H.get(e, 0):
                x = Q(1)
                for i, A in enumerate(S): x *= Q(fall(al[A] - 1, e[i])) / vv[i] ** e[i]
                x /= fall(m, d)
                if v(x) == 0: rho += H[e] * res(x)
    unit = 1
    for C, tau, n in nb: unit = unit * pow(res(tau), al[C] if isinstance(C, int) else 1, p) % p
    print('support', S, 'v', [str(x) for x in vv], 'ties (d, valuation)', ties, 'factor 1+rho mod 3 =', (1 + int(rho)) % p, ' unit of the tau product mod 3 =', unit)
    return (1 + int(rho)) * unit % p
a = corner([0, 7, 11, 13, 14]); b = corner([15, 8, 4, 2, 1])
print('sum of the two leading units mod 3:', (a + b) % p)
