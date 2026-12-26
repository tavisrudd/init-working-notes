"""Exact checks of the examples and identities of this chapter, in rational arithmetic (less than a second).

1. ex:two-colours: moments of the two-colour law against Beta(2,2), m = 3.
2. thm:cells: for K = 3,4,5 the count over s in T, by enumeration of all patterns of the row labels,
   for all sets T with at most K+2 points distributed over the cells; the rule is applied literally.
3. ex:die: the row law and the third moment 33/128, computed from D = mu_I u + sum e_j mu_j directly.
4. thm:two-points, prop:one-gap: the functional Phi(M_z), for m = 2..8 and five values of z.
5. prop:stability: distance of M_z from M_0, and the example, for several rational z.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

# 1. (1/2 +- a)^l with a^2 = 1/12: mean over the two signs
def two(l): return sum(comb(l, 2*i) * F(1, 2)**(l-2*i) * F(1, 12)**i for i in range(l//2+1))
got = [sum((l+1)*two(l) for l in range(k+1)) / comb(3+k, 3) for k in range(6)]
beta = [F(6, (k+2)*(k+3)) for k in range(6)]
assert got[:4] == beta[:4] and got[4] == F(179, 1260) and beta[4] == F(180, 1260)
print("1 two colours: orders 0..3 equal, order 4:", got[4], "against", beta[4])

# 2. row law and literal count
def row(K, eps):
    return {e: F(1, K*comb(K-1, sum(e))) + (-1)**(K-1-sum(e))*eps for e in product((0, 1), repeat=K-1)}
def label(sc, s, rc, r, e, K):      # sample (cell, place), point (cell, place), row pattern of the sample's cell
    return int(r < s) if rc == sc else e[(rc-sc) % K - 1]
for K in (3, 4, 5):
    eps = F(1, K*comb(K-1, (K-1)//2))
    law = row(K, eps)
    assert min(law.values()) >= 0 and sum(law.values()) == 1
    for size in range(1, K+3):
        for cells in product(range(K), repeat=size):
            if list(cells) != sorted(cells): continue
            T = [(c, i) for i, c in enumerate(cells)]
            tot = sum(p for sc, s in T for e, p in law.items()
                      if all(label(sc, s, rc, r, e, K) for rc, r in T if r != s))
            assert tot == 1 + (K*eps if len(set(cells)) == K else 0)
    print("2 cells K =", K, "eps =", eps, "counts as in the proof, |T| <=", K+2)

# 3. the die
die = {(0, 0, 0): F(1, 6), (1, 0, 0): F(1, 6), (0, 1, 0): F(1, 6), (0, 0, 1): F(1, 6), (1, 1, 1): F(1, 3)}
r4 = {e: p for e, p in row(4, F(1, 12)).items() if p}
assert r4 == die
def mom(mu, k):
    K = len(mu); t = F(0)
    for i in range(K):
        for e, p in die.items():
            c = sum(e[j]*mu[(i+1+j) % K] for j in range(K-1))
            t += mu[i]*p*sum(comb(k, l)*c**(k-l)*mu[i]**l*F(1, l+1) for l in range(k+1))
    return t
for mu in ([F(1, 4)]*4, [F(1, 2), F(1, 4), F(1, 8), F(1, 8)], [F(1, 3), F(1, 3), F(1, 3), F(0)]):
    print("3 die, cell masses", [str(x) for x in mu], "moments 1..4:", [str(mom(mu, k)) for k in range(1, 5)])
    assert mom(mu, 1) == F(1, 2) and mom(mu, 2) == F(1, 3)
assert mom([F(1, 4)]*4, 3) == F(33, 128)

# 4. second moments from E G_i G_j = (1 + [i=j]) / ((m+1)(m+2))
for m in range(2, 9):
    for z in (F(0), F(1, 7), F(1, 2), F(5, 6), F(1)):
        q = [F(0), F(1)] + [z]*(m-1)
        m1 = sum(q)/(m+1); m2 = (sum(q)**2 + sum(x*x for x in q))/((m+1)*(m+2))
        assert (m+1)*(m+2)*(m2 - F(2, m+2)*m1) == m*(m-1)*z*z
print("4 functional m(m-1)z^2: agrees")

# 5. stability
for z in (F(1, 10), F(1, 3), F(1, 2), F(1)):
    c = z/(1+z)                      # integral of 2(1-t-t/z) over [0,c]
    assert 2*c - c*c*(1+1/z) == z/(1+z)
    m1 = (1+z)/3/(1+z); m2 = (1+z+z*z)/6/(1+z)
    assert m1 == F(1, 3) and m2 - F(1, 6) == z*z/(6*(1+z))
print("5 stability identities: agree")
