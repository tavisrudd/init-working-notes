"""Mean number of races of the walk with adaptive pilot under the predictive law, for symmetric binary observations:
p1 = ((1+y)/2,(1-y)/2), p2 = ((1-y)/2,(1+y)/2), so Delta = 2 y^2.  Here |y(x)| = y for both values, so the numbers W_k do not depend on
the data, and the mean is a finite sum over levels, numbers K of ones, and arcs.  Evaluated in floating point, no simulation.
Prints the mean divided by N^2, the mean of the walk in the given order, and by min(N^2, N/Delta).
Run: python3 check_adaptive.py ; the output must equal check_adaptive.txt"""
from math import exp, lgamma, log
def binom(n, k, p): return exp(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)+k*log(p)+(n-k)*log(1-p))
def arc_sum(N, al, be):               # G_m of the chapter
    g = 0.
    for K in range(N+1):
        c = [i*K//N for i in range(2*N+1)]; lc = lgamma(N+1)-lgamma(K+1)-lgamma(N-K+1); h = {}
        for j in range(1, N):
            for s in range(N):
                u = c[s+j]-c[s]; h[j, u] = h.get((j, u), 0)+1
        for (j, u), v in h.items():
            g += v*exp(lc+u*log(al)+(j-u)*log(1-al)+(K-u)*log(be)+(N-j-K+u)*log(1-be))
    return g
def mean(N, y):
    agree = (1+y*y)/2; p = (1+y)/2; reach, pilot, total, k = 1., 0, 0., 0
    while 2**k < N and reach > 1e-13:
        n = N*2**k; pilot += 2*n; m = 2**(k+4)+1
        stop = sum(binom(n, i, agree) for i in range((N+n+1)//2, n+1))
        z = sum(binom(m, j, p) for j in range(m//2+1, m+1))
        al = .25+.5*(p*z+(1-p)*(1-z))
        total += reach*stop*(pilot+N*m+N+arc_sum(N, al, 1-al)); reach *= 1-stop; k += 1
    return total+reach*(pilot+N*N)
worst = True
for N in (4, 8, 16, 32, 64):
    for y in (.05, .15, .3, .5):
        t, d = mean(N, y), 2*y*y; worst &= t > N*N
        print('N %d  Delta %.3f  mean/N^2 %.2f  mean/min(N^2,N/Delta) %.1f' % (N, d, t/N**2, t/min(N*N, N/d)))
print('more than N^2 in all cases:', worst)
