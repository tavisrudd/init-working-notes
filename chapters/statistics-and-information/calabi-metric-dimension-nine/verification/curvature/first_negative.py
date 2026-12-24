"""Least order N(n) at which the condition at the centre fails, from the Stieltjes continued fraction. Needs python-flint.

P(r)/r = sum p_j r^(2j) and m_j = 4^j j! (n/2+1)_j p_j. All Hankel matrices of (m_j) and (m_(j+1)) that use only m_0, ..., m_(i) are
positive definite iff the coefficients alpha_1, ..., alpha_i of the continued fraction m_0/(1 - alpha_1 x/(1 - alpha_2 x/(1 - ...))) are
positive. If alpha_i is the first negative one, then N(n) = i + 1. The arithmetic is that of Arb balls, so every printed sign is certified.
Usage: first_negative.py M BITS n1 n2 lo-hi ...   (moments up to m_M, precision in bits, ranges of integers allowed)
"""
import sys
from flint import arb, ctx


def moments(n, M):
    # w = r^2, p = P/r, q = p^n, E = e^Y: q + (2/n) w q_w = E, E_w = E p/2, p q_w = n q p_w
    p, q, E, m = [arb(1)], [arb(1)], [arb(1)], [arb(1)]
    f = arb(1)
    for j in range(1, M + 1):
        e = sum((E[i] * p[j - 1 - i] for i in range(j)), arb(0)) / (2 * j)
        E.append(e)
        q.append(e / (1 + 2 * arb(j) / n))
        s = sum((i * q[i] * p[j - i] - n * i * p[i] * q[j - i] for i in range(1, j)), arb(0)) + j * q[j]
        p.append(s / (n * j))
        f = f * 4 * j * (n / 2 + j)
        m.append(p[j] * f)
    return m


def first(n, M):
    m = moments(n, M)
    # quotient-difference: alpha_1 = q_1, alpha_2 = e_1, alpha_3 = q_2, ...
    e = [arb(0)] * M
    q = [m[i + 1] / m[i] for i in range(M)]
    if not q[0] > 0:
        return 1
    i = 1
    while len(q) > 1:
        e = [e[j + 1] + q[j + 1] - q[j] for j in range(len(q) - 1)]
        i += 1
        if e[0] < 0:
            return i
        if not e[0] > 0:
            return f'undecided at {i}'
        if len(e) < 2:
            break
        q = [q[j + 1] * e[j + 1] / e[j] for j in range(len(e) - 1)]
        i += 1
        if q[0] < 0:
            return i
        if not q[0] > 0:
            return f'undecided at {i}'
    return f'none up to {i}'


M, bits = int(sys.argv[1]), int(sys.argv[2])
ctx.prec = bits
for word in sys.argv[3:]:
    lo, _, hi = word.partition('-')
    for v in range(int(lo), int(hi or lo) + 1):
        i = first(arb(v), M)
        print(f'n = {v}: least failing order {i + 1}' if isinstance(i, int) else f'n = {v}: {i}', flush=True)
