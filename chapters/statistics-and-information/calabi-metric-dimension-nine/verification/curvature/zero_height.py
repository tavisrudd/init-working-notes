"""Zero k1(n) of the continued V, half width h_n, and the root of Im k1(n) = h_n, without error bounds. Needs mpmath and gmpy2.

With sigma = log V and b = dlog k/dsigma = V/(kV') the radial equation reads k' = k b, b' = n b - n b^2 + k V b^2, V = e^sigma.
 h_n:   k = ir, V = iP, sigma = log P -> +infinity. The end point is r + T - (1-1/n) T^2/(2r) + O(T^3) with T = (n+1)/P.
 k1(n): continue V in k to the right of the zero and upwards, then let sigma -> -infinity, where b decays like V^n and k -> k1.
Usage: zero_height.py DIGITS     prints the secant iterates for the root and the residual Im k1 - h at each
"""
import sys
from mpmath import mp, mpf, mpc, exp, log, erf


def step(k, b, sg, hs, a, m, N):
    K, B, E = [k], [b], [exp(sg)]
    for j in range(N):
        E.append(E[j] * hs / (j + 1))
    B2, kv = [], []
    for j in range(N):
        B2.append(sum(B[i] * B[j - i] for i in range(j + 1)))
        kv.append(sum(K[i] * E[j - i] for i in range(j + 1)))
        s = sum(kv[i] * B2[j - i] for i in range(j + 1))
        K.append(hs * sum(K[i] * B[j - i] for i in range(j + 1)) / (j + 1))
        B.append(hs * (a * B[j] - m * B2[j] + s) / (j + 1))
    return K, B


def go(k, b, s0, s1, a, m, N=None):
    """integrate from s0 to s1 along the segment, halving steps until the Taylor tail is negligible"""
    N = N or int(mp.dps * 1.1) + 8
    eps = mpf(10)**(-mp.dps + 4)
    pos, L = mpf(0), abs(s1 - s0)
    if L == 0:
        return k, b
    u = (s1 - s0) / L
    hs = min(L, mpf(1) / 4)
    while pos < L:
        hs = min(hs, L - pos)
        K, B = step(k, b, s0 + u * pos, u * hs, a, m, N)
        err = max(abs(K[-1]) + abs(K[-2]), abs(B[-1]) + abs(B[-2]))
        scale = max(abs(k), abs(b))
        if err > eps * scale:
            hs *= max(mpf('0.2'), mpf('0.85') * (eps * scale / err)**(mpf(1) / N))
            continue
        k, b = sum(K), sum(B)
        pos += hs
        hs *= mpf('1.6') if err == 0 else min(mpf('1.6'), mpf('0.85') * (eps * scale / err)**(mpf(1) / N))
    return k, b


def germ(V, a, m, sign, J=40):
    """k as a function of small V on the germ, a = m only: V small, b = 1 + O(V^2). sign=+1: k,V real; -1: r,P."""
    # k = V*f(w), w=V^2, b = 1 + 2 w f'/f ; solve by the b-equation in powers of w
    f, bb = [mpf(1)], [mpf(1)]
    for j in range(1, J):
        # k' = k b:  (2j+1) f_j = sum f_i b_(j-i)  -> 2j f_j - f_0 b_j = known
        # b' = a b - a b^2 + sign w f b^2 :  (2j) b_j = a b_j - a(2 b_j + known) + sign [f b^2]_(j-1)
        b2k = sum(bb[i] * bb[j - i] for i in range(1, j))
        c = 0
        for i in range(j):
            c += f[i] * sum(bb[q] * bb[j - 1 - i - q] for q in range(j - i))
        bj = (-a * b2k + sign * c) / (2 * j + a)
        fj = (sum(f[i] * bb[j - i] for i in range(1, j)) + bj) / (2 * j)
        bb.append(bj)
        f.append(fj)
    w = V * V
    k = V * sum(c * w**i for i, c in enumerate(f))
    return k, sum(c * w**i for i, c in enumerate(bb))


def width(n):
    n = mpf(n)
    V0 = mpf(10)**(-mpf(mp.dps) / 80)
    r, b = germ(V0, n, n, -1)
    s0 = log(V0)
    s1 = s0 + mp.dps * log(mpf(10)) / 3 + 3
    r = goi(r, b, s0, s1, n)
    T = (n + 1) / exp(s1)
    return r + T - (1 - 1 / n) * T * T / (2 * r)


def goi(r, b, s0, s1, n):
    # k = i r, V = i e^sigma: shift sigma by i pi/2, k complex
    sh = mpc(0, mp.pi / 2)
    k, b = go(mpc(0, 1) * r, mpc(b), s0 + sh, s1 + sh, n, n)
    return k.imag


def kstar(n):
    """k with kV = n, on the real axis"""
    n = mpf(n)
    V0 = mpf(10)**(-mpf(mp.dps) / 80)
    k, b = germ(V0, n, n, 1)
    s = log(V0)
    for _ in range(200):
        F = log(k) + s - log(n)
        ds = -F / (1 + b)
        ds = max(min(ds, 1 / (5 * b)), -1 / (5 * b))
        k, b = go(k, b, s, s + ds, n, n)
        s += ds
        if abs(ds) < mpf(10)**(-mp.dps + 8):
            break
    return k, b, s


def branch(n):
    """continue V in k along k = kstar(1 + t/sqrt n): t from 0 to x, then up to x + 2.3i; then sigma -> -infinity"""
    n = mpf(n)
    k, b, s = kstar(n)
    t = lambda z: log(k * (1 + z / n**mpf('0.5')))
    x = mpf('1.95') - mpf('2.6') / n**mpf('0.5')
    y = mpf('2.3')
    V, be = mpc(exp(s)), 1 / mpc(b)
    V, be = gok(V, be, t(mpf(0)), t(x), n)
    V, be = gok(V, be, t(x), t(mpc(x, y)), n)
    k, b, s = exp(t(mpc(x, y))), 1 / be, log(V)
    k, b = go(k, b, s, s - mp.dps * log(mpf(10)) / n - 2, n, n)
    return k - k * b / n


def gok(V, be, s0, s1, n):
    """V' = V be, be' = be (n - n be - k V), k = e^s, by Taylor steps along the segment"""
    N = int(mp.dps * 1.1) + 8
    eps = mpf(10)**(-mp.dps + 4)
    pos, L = mpf(0), abs(s1 - s0)
    u = (s1 - s0) / L
    hs = min(L, mpf(1) / 8)
    while pos < L:
        hs = min(hs, L - pos)
        A, B, E = [V], [be], [exp(s0 + u * pos)]
        w = u * hs
        C = []
        for j in range(N):
            E.append(E[j] * w / (j + 1))
            C.append(-n * B[j] - sum(A[i] * E[j - i] for i in range(j + 1)) + (n if j == 0 else 0))
            A.append(w * sum(A[i] * B[j - i] for i in range(j + 1)) / (j + 1))
            B.append(w * sum(B[i] * C[j - i] for i in range(j + 1)) / (j + 1))
        err = max((abs(A[-1]) + abs(A[-2])) / abs(V), (abs(B[-1]) + abs(B[-2])) / max(abs(be), mpf('0.1')))
        fac = mpf('1.6') if err == 0 else min(mpf('1.6'), mpf('0.85') * (eps / err)**(mpf(1) / N))
        if err > eps:
            hs *= max(mpf('0.2'), fac)
            continue
        V, be = sum(A), sum(B)
        pos += hs
        hs *= fac
    return V, be


if __name__ == '__main__':
    mp.dps = int(sys.argv[1])
    residual = lambda n: branch(n).imag - width(n)
    n0, n1 = mpf('9.698'), mpf('9.6985')
    f0, f1 = residual(n0), residual(n1)
    while abs(f1) > mpf(10)**(8 - mp.dps):
        n0, n1, f0 = n1, n1 - f1 * (n1 - n0) / (f1 - f0), f1
        f1 = residual(n1)
        print('n =', mp.nstr(n1, 24), ' Im k1 - h =', mp.nstr(f1, 3), flush=True)
    print('k1 =', mp.nstr(branch(n1), 15), ' h =', mp.nstr(width(n1), 15))
