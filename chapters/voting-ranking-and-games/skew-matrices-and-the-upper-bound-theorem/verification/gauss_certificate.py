"""Exact check behind the theorem on Conjecture 2.5 of Jonasson: for independent standard normal entries 4^5 P_6 > 2, and lower bounds for k = 2..8.
The proof uses the line k = 6, with a = 12/20 and b = 16/20.
With X = (sum u_i)^2/k, u uniform on the positive orthant of the sphere, and any polynomial p >= 1/X on [1/k,1],
  4^(k-1) P_k >= R_k (2 E p(X) - 1)^(-1/2),  R_k = sqrt(pi) Gamma((k+1)/2)/Gamma(k/2).
p is defined by X p(X) - 1 = (X-a)^2 (X-b)^2 (k X - 1)/(a b)^2, visibly >= 0 on [1/k,1].  Moments of X are polynomials in 2/pi with
rational coefficients: E X^r = E(sum|xi_i|)^(2r) / (k^r k(k+2)...(k+2r-2)).  All arithmetic is rational; pi is enclosed in an interval of width 1e-12.
Prints a rational lower bound of (4^(k-1) P_k)^2 as a decimal and the comparison with 4 (upper half of the conjecture) and 1 (lower half).
Replay: python3 -I gauss_certificate.py ; the output must equal gauss_certificate.txt, last line "k 8 ... above 1: True"."""
from fractions import Fraction as Q
from math import comb
PI=(Q(3141592653589,10**12),Q(3141592653590,10**12)); C=(2/PI[1],2/PI[0])       # enclosures of pi and of c = 2/pi
def dfact(m): return 1 if m<=0 else m*dfact(m-2)
def moments(k,top):          # E(sum of k |xi|)^m, m<=top, as dict power of sqrt(c) -> coefficient
    one=[{m%2:Q(dfact(m-1))} for m in range(top+1)]; cur=[{0:Q(1)}]+[{} for _ in range(top)]
    for _ in range(k):
        new=[{} for _ in range(top+1)]
        for m in range(top+1):
            for a in range(m+1):
                for e,x in cur[m-a].items():
                    for f,y in one[a].items(): new[m][e+f]=new[m].get(e+f,0)+comb(m,a)*x*y
        cur=new
    return cur
def poly(k,a,b):             # coefficients of p, degree 4
    a,b=Q(a),Q(b); r=[Q(1)]
    for root in (a,a,b,b): r=[(r[i-1] if i else 0)-root*(r[i] if i<len(r) else 0) for i in range(len(r)+1)]
    r=[(k*(r[i-1] if i else 0)-(r[i] if i<len(r) else 0))/(a*b)**2 for i in range(len(r)+1)]
    r[0]+=1; assert r[0]==0; return r[1:]
def upper(k,a,b):            # upper bound of E p(X)
    p=poly(k,a,b); M=moments(k,2*len(p)-2); d={}; norm=Q(1)
    for r,co in enumerate(p):
        if r: norm*=k*(k+2*r-2)
        for e,x in M[2*r].items(): assert e%2==0; d[e//2]=d.get(e//2,0)+co*x/norm
    return sum(x*(C[1] if x>0 else C[0])**e for e,x in d.items())
def R2(k):                   # lower bound of R_k^2: R_k = pi * rational (k even) or rational (k odd)
    g=Q(1); m=k                # Gamma((k+1)/2)/Gamma(k/2) = ((k-1)/2) ((k-3)/2).. / ((k-2)/2 (k-4)/2 ..) * base
    while m>2: g*=Q(m-1,m-2); m-=2
    return (g*PI[0]/2)**2 if m==2 else (g*1)**2   # base m=2: sqrt(pi) Gamma(3/2)/Gamma(1) = pi/2;  m=1: sqrt(pi) Gamma(1)/Gamma(1/2) = 1
for k in range(2,9):
    best=max((R2(k)/(2*upper(k,Q(a,20),Q(b,20))-1),a,b) for a in range(8,20) for b in range(a,20))
    print('k',k,'touching points %d/20 %d/20'%best[1:],'(4^(k-1) P_k)^2 >= %.6f'%float(best[0]),'above 4:',best[0]>4,'above 1:',best[0]>1)
