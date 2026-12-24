"""Floating-point numbers for n readings, step 1. Not a proof.
1. cosine shifts with the arcsine estimate: mean and largest risk, times n (limit of the mean: 1/pi^2 = 0.101321).
2. n = 10 table with Gaussian noise of standard deviation s already in the instrument (error of the mean of the readings).
Run: python3 ten_readings.py"""
from math import *
def arcs(n, M=4000):
    est = [2/pi*asin(sqrt(k/n)) for k in range(n+1)]; lc = [lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1) for k in range(n+1)]
    s = w = 0
    for i in range(M):
        t = (i+.5)/M; a, b = 2*log(sin(pi*t/2)), 2*log(cos(pi*t/2))
        r = sum(exp(lc[k]+k*a+(n-k)*b)*(est[k]-t)**2 for k in range(n+1)); s += r; w = max(w, r)
    return s/M, w
print("n, n*mean risk, n*largest risk (cosine shifts, arcsine estimate); n*(2n-1)/(12n^2)")
for n in (1, 2, 5, 10, 30, 100, 400):
    a, w = arcs(n, 4000 if n <= 100 else 1000); print(f"{n:4d} {n*a:.5f} {n*w:.5f} {(2*n-1)/(12*n):.5f}")
def err(n, s, mode):
    """mean-square error of the mean reading. mode: list of fixed shifts, or half-width c of iid uniform shifts"""
    if isinstance(mode, list): var, f = 0, lambda k: 1
    else: var, f = mode**2/3, (lambda k: 1 if mode == 0 else sin(2*pi*k*mode)/(2*pi*k*mode))
    e = (s*s+var)/n + 1/(12*n)
    for k in range(1, 20001):
        ph = exp(-4*pi*pi*s*s*k*k) * f(k)**2
        if isinstance(mode, list): S2 = (sum(cos(2*pi*k*x) for x in mode)/n)**2 + (sum(sin(2*pi*k*x) for x in mode)/n)**2; e += ph*(S2-1/n)/(2*pi*pi*k*k)
        else: e += ph*(1-1/n)/(2*pi*pi*k*k)
        if s > 0 and 4*pi*pi*s*s*k*k > 40: break
    return e
n = 10; c = (n-1)/(2*n); st = [(2*i-n-1)/(2*n) for i in range(1, n+1)]
print("n = 10, root-mean-square error of the mean, in steps\n   s   no shifts  uniform[-.5,.5]  uniform[-.45,.45]  staggered   floor s/sqrt(n)")
for s in (0, .02, .05, .1, .2, .3, .5):
    print(f"{s:5.2f} {sqrt(err(n,s,0.0)):10.4f} {sqrt(err(n,s,.5)):14.4f} {sqrt(err(n,s,c)):17.4f} {sqrt(err(n,s,st)):13.4f} {s/sqrt(n):13.4f}")
print("n = 10, iid shifts, other estimates: cosine/arcsine rms %.4f; known shifts, best estimate 1/(2(n+1)(n+2)) rms %.4f" % (sqrt(arcs(10)[0]), sqrt(1/264)))
