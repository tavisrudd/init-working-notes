"""Simulation of the sampler with stored samples: uniformly random pairs that cannot be chosen; each sample is stored at one of its two ends, chosen by a
fair coin; Wilson's tree algorithm with ground chance eps = 1/(1+b(n-1)) reads the stores.  Standard library, seed 20261223, no certificate.
 law   n = 3, weights 1,2,3, 100000 runs, frequencies against 1/6, 1/3, 1/2
 mean  mean number of samples over 100 runs, for b = 1 and b = 2H_{n-1}, for equal weights, weights 1 and 2, and weights 2^-k, against (n-1)^2
Run: python3 check_stacks.py ; the output must equal check_stacks.txt"""
import random
def sampler(A, b, rnd):
    n = len(A); eps = 1/(1+b*(n-1)); store = [[] for _ in A]; pos = [0]*n; drawn = 0
    while True:
        nxt = [None]*n; tree = [False]*n
        for u in range(n):
            x = u
            while not tree[x]:
                if rnd() < eps: nxt[x] = -1; break
                while pos[x] == len(store[x]):
                    j = int(n*rnd()); k = int((n-1)*rnd()); k += k >= j; drawn += 1       # {j,k} uniform, j the end that stores it
                    store[j].append(k if rnd()*(A[j]+A[k]) < A[k] else j)
                nxt[x] = store[x][pos[x]]; pos[x] += 1; x = nxt[x]
            x = u
            while not tree[x]:
                tree[x] = True
                if nxt[x] == -1: break
                x = nxt[x]
        if nxt.count(-1) == 1: return nxt.index(-1), drawn
rnd = random.Random(20261223).random; R = 100000; c = [0]*3
for _ in range(R): c[sampler([1, 2, 3], 1., rnd)[0]] += 1
print('law, weights 1 2 3: %.4f %.4f %.4f ; standard errors %.4f %.4f %.4f' % (*[x/R for x in c], *[(p*(1-p)/R)**.5 for p in (1/6, 1/3, 1/2)]))
for n in (32, 64, 128, 256):
    H = sum(1/i for i in range(1, n))
    for name, A in tuple(t for t in (('equal', [1.]*n), ('1 and 2', [1.+k % 2 for k in range(n)]), ('2^-k', [2.**-k for k in range(n)])) if n < 200 or t[0] != '2^-k'):
        v = [sum(sampler(A, b, rnd)[1] for _ in range(100))/100 if b > 1 or not name.startswith("2") else None for b in (1., 2*H)]
        print('n %3d  (n-1)^2 %5d  weights %-7s mean samples: b=1 %s, b=2H %.0f' % (n, (n-1)**2, name, '-' if v[0] is None else '%.0f' % v[0], v[1]))
