"""Upper bounds for the miss probability of K-fold cross-conformal prediction and CV+, in exact fractions.
Replay: python3 -B bounds.py   (standard library, a few seconds). The output must equal bounds.txt.
Part 1 prints the numbers of the table in the introduction and the level that guarantees a miss probability of at most alpha.
Part 2 prints the numbers of the examples in the text.
Part 3 checks the comparisons with the other bounds on a grid; they are proved or illustrated in the text, not deduced from the grid."""
from fractions import Fraction as F
from math import comb, floor


def mu(K, m):
    return F(K*m - 2, (K - 1)*m - 1) if m > 1 else F(1)


def chapter(K, m, l):                       # the spectral bound of the chapter at the nominal level l/(n+1)
    return (2*l - 2 + mu(K, m))/(K*m + mu(K, m))


def barber(K, m, a):                        # Barber, Candes, Ramdas and Tibshirani, Theorem 4, both terms
    return 2*a + min(2*(1 - F(1, K))/(m + 1), (1 - F(1, m))/(K + 1))


def gasparin(K, m, a):                      # Gasparin, arXiv:2612.13491, Remark A.3
    return max(F(0), 2*(a + (1 - a)*(1 - F(1, m))/(K + 1)) - F(1, K + 1))


def gasparin14(K, m, a):                    # the same paper, (14), from Vovk et al. 2018
    return 2*a + 2*(1 - a)*F(K - 1, K*m + K)


def yi(K, m, l):                            # Yi, Theorem 6, for independent data and alpha <= 1/2
    average = min(F(K*c*(c + 1), 2*(m + 1)*(K*c - l + 1)) for c in range(1, m + 2) if K*c > l - 1)

    def allowed(s):
        q, r = divmod(s, m)
        return comb(s, 2) - q*comb(m, 2) - comb(r, 2) <= s*(l - 1)
    return min(average, F(max(s for s in range((K + 1)*m + 1) if allowed(s)), (K + 1)*m))


def safe_level(K, m, a):                    # the largest l with 2l - 2 + mu <= a(n + mu)
    return max(0, floor((a*(K*m + mu(K, m)) + 2 - mu(K, m))/2))


print("alpha n K l | chapter | Barber et al. | Gasparin | Yi | nominal level that guarantees alpha")
for a in (F(1, 10), F(1, 20)):
    for n in (100, 1000):
        for K in (5, 10):
            m, l = n//K, floor(a*(n + 1))
            s = safe_level(K, m, a)
            assert chapter(K, m, s) <= a < chapter(K, m, s + 1)
            row = [chapter(K, m, l), barber(K, m, a), min(gasparin(K, m, a), gasparin14(K, m, a)), yi(K, m, l)]
            print(float(a), n, K, l, "|", " ".join(f"{float(x):.5f}" for x in row), "|", f"{s}/{n + 1} = {float(F(s, n + 1)):.4f}")

print("K m l | chapter, Yi, design bound (2l-1)/(n+1), 2l/(n+1)")
for K, m, l in ((2, 3, 2), (18, 3, 14), (10, 9, 9), (3, 2, 1), (2, 2, 1)):
    n = K*m
    print(K, m, l, "|", " ".join(f"{float(x):.4f}" for x in (chapter(K, m, l), yi(K, m, l), F(2*l - 1, n + 1), F(2*l, n + 1))))

cases = 0
for K in range(2, 21):
    for m in range(1, 21):
        n = K*m
        for l in range(1, n//2 + 1):
            a = F(l, n + 1)
            cases += 1
            assert chapter(K, m, l) < 2*a <= barber(K, m, a) and chapter(K, m, l) <= gasparin(K, m, a)
            assert (gasparin(K, m, a) < 2*a) == (m == 1 or a > F(m - 2, 2*(m - 1)))
print("grid 2 <= K <= 20, 1 <= m <= 20, all levels l/(n+1) with l <= n/2:", cases, "cases agree with the text")
