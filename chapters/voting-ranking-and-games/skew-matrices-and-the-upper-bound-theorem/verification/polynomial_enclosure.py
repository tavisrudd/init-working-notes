"""Two-sided enclosure of Q_k = 4^(k-1) P_k for k x k games with independent standard normal entries, exact except for the search of the polynomial.
Q_k = R_k E g(X,Y),  g = sqrt(W) (1+(k-2)U) / ((k-1) U^(3/2)),  U = X+Y-XY, W = XY,  X, Y independent in [1/k,1]  (the closed formula of the chapter, rewritten).
make K DEG DELTA : floating-point Chebyshev interpolation of g, rounded to integers / 10^12 in the variables x = (2X-1-1/k)/(1-1/k); writes certificates/kK.json.
check K          : exact.  With q the stored symmetric polynomial and D = DELTA it proves  q-D < g < q+D  on the square through
                   (k-1)^2 U^3 (q+D)^2 - W (1+(k-2)U)^2 > 0,  the same with q-D and < 0,  and q-D > 0;
                   each polynomial is written in the Bernstein basis of a box (exact integers) and the box is halved until all coefficients have the right sign.
                   Then R_k (E q -+ D) with the exact moments of X (polynomials in 2/pi) and an enclosure of pi (Machin's formula, exact) encloses Q_k.
The proof uses 'check 5' only. The checks are assert statements, so the program refuses to run with python -O.
Usage: polynomial_enclosure.py make 5 10 1/100000 ; polynomial_enclosure.py check 5
Replay: python3 -I polynomial_enclosure.py check 5 ; the output must equal polynomial_enclosure.txt"""
import json,sys
if not __debug__: sys.exit("run without -O")
from fractions import Fraction as F
from math import comb,cos,pi,sqrt,lcm
S=10**12
def arctan_inv(m,terms=60):   # enclosure of arctan(1/m), alternating series
    s=F(0); lo=hi=None
    for j in range(terms):
        s+=F((-1)**j,(2*j+1)*m**(2*j+1)); lo,hi=(s,hi) if j%2 else (lo,s)
    return lo,hi
a,b=arctan_inv(5),arctan_inv(239); PI=(16*a[0]-4*b[1],16*a[1]-4*b[0]); assert PI[1]-PI[0]<F(1,10**60); C=(2/PI[1],2/PI[0])
def dfact(m): return 1 if m<=0 else m*dfact(m-2)
def moments(k,top):           # E X^r, r<=top, as {power of 2/pi: rational}
    one=[{m%2:F(dfact(m-1))} for m in range(2*top+1)]; cur=[{0:F(1)}]+[{} for _ in range(2*top)]
    for _ in range(k):
        new=[{} for _ in range(2*top+1)]
        for m in range(2*top+1):
            for a in range(m+1):
                for e,x in cur[m-a].items():
                    for f,y in one[a].items(): new[m][e+f]=new[m].get(e+f,0)+comb(m,a)*x*y
        cur=new
    out=[]; norm=F(1)
    for r in range(top+1):
        if r: norm*=k*(k+2*r-2)
        assert all(e%2==0 for e in cur[2*r]); out.append({e//2:x/norm for e,x in cur[2*r].items()})
    return out
def make(k,d,D):
    L=1/k; h=(1-L)/2; c=(1+L)/2
    def g(x,y):
        X=c+h*x; Y=c+h*y; U=X+Y-X*Y; return sqrt(X*Y)*(1+(k-2)*U)/((k-1)*U**1.5)
    m=d+1; no=[cos(pi*(i+.5)/m) for i in range(m)]; T=[[cos(j*pi*(i+.5)/m) for i in range(m)] for j in range(m)]
    G=[[g(x,y) for y in no] for x in no]
    ch=[[sum(G[i][j]*T[a][i]*T[b][j] for i in range(m) for j in range(m))*(2-(a==0))*(2-(b==0))/m/m for b in range(m)] for a in range(m)]
    P=[[1],[0,1]]                                        # Chebyshev polynomials in powers
    for j in range(2,m): P.append([(2*P[-1][i-1] if i else 0)-(P[-2][i] if i<len(P[-2]) else 0) for i in range(j+1)])
    q=[[0.]*m for _ in range(m)]
    for a in range(m):
        for b in range(m):
            for i,u in enumerate(P[a]):
                for j,v in enumerate(P[b]): q[i][j]+=ch[a][b]*u*v
    q=[[round((q[i][j]+q[j][i])/2*S) for j in range(m)] for i in range(m)]
    json.dump({'k':k,'degree':d,'delta':str(D),'scale':S,'q':q},open(f'certificates/k{k}.json','w'))
def mul(p,q):
    r=[[0]*(len(p[0])+len(q[0])-1) for _ in range(len(p)+len(q)-1)]
    for i,a in enumerate(p):
        for j,x in enumerate(a):
            if x:
                for s,b in enumerate(q):
                    t=r[i+s]
                    for u,y in enumerate(b): t[j+u]+=x*y
    return r
def add(p,q,s=1):
    r=[[0]*max(len(p[0]),len(q[0])) for _ in range(max(len(p),len(q)))]
    for i,a in enumerate(p):
        for j,x in enumerate(a): r[i][j]+=x
    for i,a in enumerate(q):
        for j,x in enumerate(a): r[i][j]+=s*x
    return r
def bern1(c):                 # power coefficients on [0,1] -> Bernstein coefficients times a fixed positive integer
    n=len(c)-1; l=1
    for i in range(n+1): l=lcm(l,comb(n,i))
    return [sum(l//comb(n,i)*comb(m,i)*c[i] for i in range(m+1)) for m in range(n+1)]
def T(M): return [list(r) for r in zip(*M)]
def halves(v):                # de Casteljau at 1/2, scaled by 2^n
    n=len(v)-1; L=[v[0]<<n]; Rr=[v[-1]<<n]; w=v
    for j in range(1,n+1): w=[x+y for x,y in zip(w,w[1:])]; L.append(w[0]<<(n-j)); Rr.append(w[-1]<<(n-j))
    return L,Rr[::-1]
def positive(p,name):         # p integer power coefficients in x,y in [-1,1]
    n=len(p)
    def shift(c): return [sum(c[i]*comb(i,j)*2**j*(-1)**(i-j) for i in range(j,len(c))) for j in range(len(c))]   # x=2t-1
    p=T([shift(r) for r in T([shift(r) for r in p])]); B=T([bern1(r) for r in T([bern1(r) for r in p])]); st=[(B,0)]; boxes=0; deep=0
    while st:
        B,dp=st.pop(); mn=min(min(r) for r in B); boxes+=1; deep=max(deep,dp)
        if mn>0: continue
        assert B[0][0]>0 and dp<16, name+' not positive'
        if dp%2: A=[halves(r) for r in B]; st+=[([x[0] for x in A],dp+1),([x[1] for x in A],dp+1)]
        else: A=[halves(r) for r in T(B)]; st+=[(T([x[0] for x in A]),dp+1),(T([x[1] for x in A]),dp+1)]
    print('  ',name,'> 0 on the square: boxes',boxes,'depth',deep)
def check(k):
    z=json.load(open(f'certificates/k{k}.json')); D=F(z['delta']); q=z['q']; m=len(q); assert z['k']==k and z['scale']==S
    s=S*D.denominator; dl=D*s; assert dl.denominator==1; qi=[[v*D.denominator for v in r] for r in q]
    up=[r[:] for r in qi]; lo=[r[:] for r in qi]; up[0][0]+=int(dl); lo[0][0]-=int(dl)
    # X = ((k-1)x+(k+1))/(2k); 2kX, 2kY integer; (2k)^2 U and (2k)^2 W integer
    X=[[k+1],[k-1]]; Y=[[k+1,k-1]]; K=2*k; W=mul(X,Y); U=add(add([[K*v for v in r] for r in X],[[K*v for v in r] for r in Y]),W,-1)
    lin=[[(k-2)*v for v in r] for r in U]; lin[0][0]+=K*K; right=mul(W,mul(lin,lin)); U3=mul(U,mul(U,U))
    # (k-1)^2 U^3 q^2 - W(1+(k-2)U)^2, times s^2 K^6 on both sides
    left=lambda q:[[(k-1)**2*v for v in r] for r in mul(U3,mul(q,q))]; rt=[[s*s*v for v in r] for r in right]
    positive(add(left(up),rt,-1),'(q+D)^2-g^2'); positive(add(rt,left(lo),-1),'g^2-(q-D)^2'); positive(lo,'q-D'); positive(up,'q+D')
    # E q
    M=moments(k,m-1); mx=[]                              # moments of x = (2kX-(k+1))/(k-1)
    for r in range(m):
        d={}
        for i in range(r+1):
            for e,v in M[i].items(): d[e]=d.get(e,0)+comb(r,i)*F(2*k)**i*F(-(k+1))**(r-i)*v/F(k-1)**r
        mx.append(d)
    E={}
    for i in range(m):
        for j in range(m):
            for e,v in mx[i].items():
                for f,w in mx[j].items(): E[e+f]=E.get(e+f,0)+F(q[i][j],S)*v*w
    lo_,hi_=(sum(v*C[(v>0)==up]**e for e,v in E.items()) for up in (0,1)); g=F(1); n=k
    while n>2: g*=F(n-1,n-2); n-=2
    R=(g*PI[0]/2,g*PI[1]/2) if n==2 else (g,g)
    lo_=(lo_-D)*R[0]; hi_=(hi_+D)*R[1]; assert 0<lo_<hi_
    print(f'k {k}: {float(lo_):.7f} < 4^(k-1) P_k < {float(hi_):.7f}   below 2: {hi_<2}   above 2: {lo_>2}   above 1: {lo_>1}')
if sys.argv[1]=='make': make(int(sys.argv[2]),int(sys.argv[3]),F(sys.argv[4]))
else: check(int(sys.argv[2]))
