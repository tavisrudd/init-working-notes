"""Simulation of the label process for uniformly random pairs that cannot be chosen, with skipped pairs thrown away or kept.  A kept pair is used, and only then
its winner is looked at, as soon as its two candidates have different labels.  Mean number of samples divided by n(n-1)/2.  Seed 20261223, no certificate.
Run: python3 check_kept.py ; the output must equal check_kept.txt"""
import random
rnd = random.Random(20261223).random
def run(A, keep):
    n = len(A); lab = list(range(n)); cnt = [1]*n; left = n; T = 0; kept = [dict() for _ in A]
    def duel(j, k):
        nonlocal left
        w, l = (j, k) if rnd()*(A[j]+A[k]) < A[j] else (k, j)
        x = lab[l]; cnt[x] -= 1; cnt[lab[w]] += 1; lab[l] = lab[w]; left -= cnt[x] == 0
        return l
    while left > 1:
        T += 1; j = int(n*rnd()); k = int((n-1)*rnd()); k += k >= j
        if lab[j] == lab[k]:
            if keep: kept[j][k] = kept[j].get(k, 0)+1; kept[k][j] = kept[k].get(j, 0)+1
            continue
        todo = [duel(j, k)]
        while keep and todo and left > 1:
            c = todo[-1]; d = next((d for d in kept[c] if lab[d] != lab[c]), None)
            if d is None: todo.pop(); continue
            for a, b in ((c, d), (d, c)):
                kept[a][b] -= 1
                if not kept[a][b]: del kept[a][b]
            todo.append(duel(c, d))
    return T
for n, R in ((3, 40000), (10, 4000), (30, 500), (60, 120)):
    for name, A in (('equal', [1.]*n), ('1/j', [1/(j+1) for j in range(n)]), ('two heavy', [1e6, 1e6]+[1.]*(n-2)), ('separated', [10.**(290-9*j) for j in range(n)])):
        print('n %2d  %-9s thrown away %.2f, kept %.2f' % (n, name, *[sum(run(A, k) for _ in range(R))/R/(n*(n-1)/2) for k in (False, True)]))
