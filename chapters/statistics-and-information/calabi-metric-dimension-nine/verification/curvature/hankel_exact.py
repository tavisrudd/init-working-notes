"""The least failing order again, for a few integers n, from Hankel determinants in exact rational arithmetic. Standard library only.

The p_j come from r P P'' + (n-1) r P'^2 = (n-1) P P' + r P^2 P', another recurrence than in first_negative.py. The determinants of
(m_(i+j)) and (m_(1+i+j)) are taken in the order in which they use new moments, up to the first that is not positive.
Usage: hankel_exact.py n1 n2 ...
"""
import sys
from fractions import Fraction as Q


def det(A):
    A, s = [r[:] for r in A], Q(1)
    for i in range(len(A)):
        if A[i][i] == 0:
            return Q(0)
        s *= A[i][i]
        for r in range(i + 1, len(A)):
            f = A[r][i] / A[i][i]
            for c in range(i, len(A)):
                A[r][c] -= f * A[i][c]
    return s


for n in map(int, sys.argv[1:]):
    # second-order equation r P P'' + (n-1) r P'^2 = (n-1) P P' + r P^2 P', P = r sum p_j w^j; solve for p_j one at a time
    p, m, f = [Q(1)], [Q(1)], Q(1)
    out, i = [], 0
    while not out or out[-1] > 0:
        i += 1
        j = i
        p.append(Q(0))
        P1 = lambda a: (2 * a + 1) * p[a]                       # P' coefficients
        def res():
            s = sum((2 * a + 1) * (2 * a) * p[a] * p[j - a] + (n - 1) * P1(a) * P1(j - a) - (n - 1) * P1(a) * p[j - a] for a in range(j + 1))
            return s - sum(P1(a) * p[b] * p[j - 1 - a - b] for a in range(j) for b in range(j - a))
        c0 = res()
        p[j] = Q(1)
        c1 = res() - c0
        p[j] = -c0 / c1
        f *= 4 * j * (Q(n, 2) + j)
        m.append(p[j] * f)
        sh, k = i % 2, i // 2 + 1 if i % 2 == 0 else (i + 1) // 2
        d = det([[m[sh + a + b] for b in range(k)] for a in range(k)])
        out.append(1 if d > 0 else -1 if d < 0 else 0)
    print(f'n = {n}: least failing order {i + 1}')
