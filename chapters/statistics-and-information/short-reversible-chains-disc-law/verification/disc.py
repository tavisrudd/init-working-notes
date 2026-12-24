"""The disc law in closed form, used by the other programs.

curve(L, s): the largest Lam that a filter of scaled depth s and log noise L can have according to the noise-depth inequality.
area(s, m):  area of the part of a disc of area m between a diameter and the parallel chord at distance sqrt(s).
Run directly: compares the two on a few points."""
from math import atan, asin, pi, sqrt


def ell(t): return (1+t*t)*atan(t)-t
def lam(t): return (1+t*t)*(pi/2-atan(t))+t


def curve(L, s):
    if L <= 0: return s*pi/2
    lo, hi = 0.0, 1.0
    while ell(hi)*s < L: hi *= 2
    for _ in range(200):
        t = (lo+hi)/2
        if ell(t)*s < L: lo = t
        else: hi = t
    return s*lam(lo)


def area(s, m):
    r = sqrt(m/pi); x = min(sqrt(s), r)
    return x*sqrt(max(r*r-x*x, 0))+r*r*asin(x/r)


if __name__ == '__main__':
    print('     s        L      Lam   area(s,2(L+Lam))   Lam/sqrt(8sL/pi)')
    for s, L in ((1, .01), (1, 1), (1, 10), (1, 1000), (5, 1), (5, 20), (.1, 50)):
        a = curve(L, s); b = area(s, 2*(L+a)); assert abs(a-b) < 1e-8*a
        print('%6.1f %8.2f %8.4f %12.4f %18.4f' % (s, L, a, b, a/sqrt(8*s*L/pi)))
    print('all in order')
