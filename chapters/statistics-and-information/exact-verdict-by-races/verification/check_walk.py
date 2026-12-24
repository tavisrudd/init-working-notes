"""Exact rational checks of small cases for the chapter; the proofs do not use them.  Standard library only, a few seconds.
 1 the walk: probability of the output, independence of time and output (first 30 steps), and the arc formula, against the solved chain
 2 mean number of races under the predictive law: walk N^2; prior weights at one site and spread; merging (2m)^l
 3 three hypotheses, loop-erased sampler: output law and time independent for the first 16 steps
 4 arranged walk of the chapter (one pilot race, fair bit), binary observations (.99,.01) against (.01,.99): exact mean, N=2..12
 5 mean number of draws for binary data: walk 2N^2, repeated data sets N(N+1)
 6 order of the balanced-order lemma: deviation below 1 and the two bounds of the theorem on random data (floating point for exp, tanh)
Run: python3 check_walk.py ; the output must equal check_walk.txt"""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, comb, exp, tanh
import random
random.seed(20261223)
def arcs(a, b):
    N = len(a)
    return sum(prod(a[(s+i) % N] if i < j else b[(s+i) % N] for i in range(N)) for s in range(N) for j in range(1, N))
def mean(a, b): return len(a) + 2*arcs(a, b)/(prod(a)+prod(b))
def solved(a, b):                     # mean exit time of (-N,N) from 0 by elimination along the line
    N = len(a); A, B = [F(0)], [F(1)]
    for s in range(-N+1, N):
        q = b[s % N]/a[s % N]; A.append(1+q+q*A[-1]); B.append(q*B[-1])
    x = -sum(A)/sum(B)
    return sum(A[N:])+x*sum(B[N:])
ok = True
for N in range(2, 7):
    for _ in range(5):
        a = [F(random.randint(1, 20)) for _ in range(N)]; b = [F(random.randint(1, 20)) for _ in range(N)]
        ok &= mean(a, b) == solved(a, b); cur = {0: F(1)}
        for t in range(30):
            new = {}
            for s, w in cur.items():
                p = a[s % N]/(a[s % N]+b[s % N])
                new[s+1] = new.get(s+1, 0)+w*p; new[s-1] = new.get(s-1, 0)+w*(1-p)
            ok &= new.pop(N, F(0))*prod(b) == new.pop(-N, F(0))*prod(a); cur = new
print('1 arc formula, output and independent time:', ok)
def law(k):
    w = [random.randint(1, 9) for _ in range(k)]
    return [F(x, sum(w)) for x in w]
def predictive(N, P, Q, u, v):
    t = F(0)
    for x in product(range(len(P)), repeat=N):
        a = [P[i]*s for i, s in zip(x, u)]; b = [Q[i]*s for i, s in zip(x, v)]; t += (prod(a)+prod(b))*mean(a, b)
    return t
P, Q, o, h = law(3), law(3), F(1), F(1, 2)
print('2 walk N^2:', all(predictive(N, P, Q, [h]+[o]*(N-1), [h]+[o]*(N-1)) == N*N for N in (2, 3, 4, 5)))
print('2 prior 27/35 at one site N^2:', all(predictive(N, P, Q, [F(27, 35)]+[o]*(N-1), [F(8, 35)]+[o]*(N-1)) == N*N for N in (2, 3, 4)))
w = predictive(3, P, Q, [F(3), F(3), F(3, 35)], [F(2), F(2), F(2, 35)])
print('2 prior 27/35 spread, N=3:', w, 'formula', 3+6*(F(3*4)+F(9*2))/35)
def merge(rows):
    n = [(F(1), [x/sum(r) for x in r]) for r in rows]
    while len(n) > 1:
        z = []
        for (c, p), (d, q) in zip(n[::2], n[1::2]):
            s = sum(x*y for x, y in zip(p, q)); z.append(((c+d)/s, [x*y/s for x, y in zip(p, q)]))
        n = z
    return n[0][0]
for m in (2, 3):
    L = [law(3) for _ in range(m)]
    print('2 merging, m', m, ':', [str(sum(sum(prod(l[i] for i in x) for l in L)/m*merge([[l[i] for l in L] for i in x]) for x in product(range(3), repeat=N))) for N in (2, 4)])
def sampler(N, a, sig, steps):       # joint law of time and output by following loop-erased paths
    m = len(sig); cur = {((0,), ()): F(1)}; out = []
    for t in range(steps):
        new = {}; e = [F(0)]*m
        for (path, col), w in cur.items():
            i = path[-1]
            for k in range(m):
                q = w*a[i][k]/sum(a[i]); j = sig[k][i]
                if j == 0 and len(path) == N and all(c == k for c in col): e[k] += q; continue
                if j in path: r = path.index(j); s = (path[:r+1], col[:r])
                else: s = (path+(j,), col+(k,))
                new[s] = new.get(s, F(0))+q
        out.append(e); cur = new
    return out
ok = True
for N, sig in ((3, ([1, 2, 0], [2, 0, 1], [1, 2, 0])), (4, ([1, 2, 3, 0], [3, 0, 1, 2], [2, 3, 1, 0]))):
    a = [[F(random.randint(1, 9)) for _ in range(3)] for _ in range(N)]; A = [prod(r[k] for r in a) for k in range(3)]
    ok &= all(e[k]*A[0] == e[0]*A[k] for e in sampler(N, a, sig, 16) for k in range(3))
print('3 three hypotheses:', ok)
def arranged(N, al, be):              # N (pilot) + N + sum over patterns and arcs, grouped by the number K of ones
    t = F(2*N)
    for K in range(N+1):
        c = [i*K//N for i in range(2*N+1)]
        for s in range(N):
            for j in range(1, N):
                u = c[s+j]-c[s]
                t += comb(N, K)*al**u*(1-al)**(j-u)*be**(K-u)*(1-be)**(N-j-K+u)
    return t
c = F(99, 100); z = c*c+(1-c)*(1-c); al = z/2+F(1, 4)
print('4 arranged walk:', [(N, '%.2f' % float(arranged(N, al, 1-al)), N*N) for N in range(2, 13)])
def visits(p):
    N = len(p); S = list(range(-N+1, N)); n = len(S); M = [[F(0)]*n+[F(int(s == 0))] for s in S]
    for i, s in enumerate(S):
        M[i][i] += 1
        if i+1 < n: M[i+1][i] -= p[s % N]
        if i > 0: M[i-1][i] -= 1-p[s % N]
    for i in range(n):
        k = next(j for j in range(i, n) if M[j][i] != 0); M[i], M[k] = M[k], M[i]; M[i] = [x/M[i][i] for x in M[i]]
        for j in range(n):
            if j != i and M[j][i] != 0: f = M[j][i]; M[j] = [x-f*y for x, y in zip(M[j], M[i])]
    v = [F(0)]*N
    for i, s in enumerate(S): v[s % N] += M[i][-1]
    return v
P, Q = law(2), law(2)
for N in (2, 4):
    d = r = F(0)
    for x in product((0, 1), repeat=N):
        a = [P[i] for i in x]; b = [Q[i] for i in x]; g = (prod(a)+prod(b))/2; k = sum(x)
        d += g*sum(v*2/(s+u) for v, s, u in zip(visits([s/(s+u) for s, u in zip(a, b)]), a, b))
        r += g*N/(comb(N, k)*g)
    print('5 draws, N', N, ': walk', d, ', repeated data sets', r)
def balanced(n):                      # fill the slots with the available item whose last slot comes first
    N = sum(n); c = [0]*len(n); o = []; dev = F(0)
    for t in range(1, N+1):
        el = [v for v in range(len(n)) if c[v] < n[v] and c[v]*N//n[v]+1 <= t]
        v = min(el, key=lambda v: (-(-(c[v]+1)*N//n[v]), v)); c[v] += 1; o.append(v)
        dev = max([dev]+[abs(c[q]-F(t*n[q], N)) for q in range(len(n))])
    return o, dev
ok = True; worst = 0.
for k in (2, 3, 4):
    for _ in range(150):
        N = random.randint(4, 40); n = [1]*k
        for _ in range(N-k): n[random.randrange(k)] += 1
        N = sum(n); l = [random.uniform(-1.5, 1.5) for _ in range(k)]; o, dev = balanced(n); L = sum(l[v] for v in o)
        a = [exp(l[v]/2) for v in o]; b = [1/x for x in a]; C = mean(a, b); low = 2*N*N*tanh(L/2)/L
        ok &= dev < 1 and low*(1-1e-9) <= C <= (N+exp(2*sum(map(abs, l)))*low)*(1+1e-9); worst = max(worst, C/max(N, low))
print('6 balanced order:', ok, '; largest cost / max(N, lower bound): %.2f' % worst)
