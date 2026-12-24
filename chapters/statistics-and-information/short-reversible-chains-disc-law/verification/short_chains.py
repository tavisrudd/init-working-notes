"""Signed averages against burn-in at finite sizes, constants included. usage: short_chains.py [seed]

 1 Worst-case guarantee: least of (1/2)sqrt(M-1) sup|p| + ||c||_1/(2 sqrt N) over filters, signed against nonnegative c, by linear programming.
   Printed: least T on a grid of step 2 (below 60) or 5 with guarantee <= k/sqrt N, for g = 0.05, M = 10.
 2 Exact root-mean-square error on one chain (24 states, lazy walk on a double well, start in one well) for the best filter of each class,
   designed from g, M, N alone, and for burn-in: the average over the times B..T, with the best B for this chain, which a user would not know.
 3 One simulation of that chain, 100 repetitions, beside the exact error, and on the same paths the stationary law of the empirical
   transition matrix, possible because the state space is small and visible.
 4 The gap known wrongly: design gap 2, 1.25, 0.8 and 0.5 times the true gap.
 5 The proved lower bound for all estimators in the worst case, exp(-area)/16, at the size of part 3.
Suprema are taken on a grid, floating-point arithmetic, no error bounds. No proof uses the numbers."""
import sys, numpy as np, math
from disc import area
from scipy.optimize import linprog
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def design(T,g,M,N,signed=True):
    n=T+1; G=max(200,12*T); x=(1-g)*(1-np.cos(np.linspace(0,np.pi,G)))/2
    V=x[:,None]**np.arange(n); A=np.block([[V,-V,-np.ones((G,1))],[-V,V,-np.ones((G,1))]])
    c=np.r_[np.full(2*n,.5/math.sqrt(N)),.5*math.sqrt(M-1)]
    r=linprog(c,A_ub=A,b_ub=np.zeros(2*G),A_eq=np.r_[np.ones(n),-np.ones(n),0][None],b_eq=[1],bounds=[(0,None)]*n+[(0,None if signed else 0)]*n+[(0,None)],method='highs')
    return r.fun,r.x[:n]-r.x[n:2*n]
g,M=.05,10
print('1: least T with guarantee <= k/sqrt N   (g=.05, M=10): N k signed nonneg ratio | asymptotic logN/(pi g) logN/(2g)')
for N in (10**3,10**4,10**6):
    for k in (.6,1,2):
        out=[]
        for sg in (True,False):
            T=2
            while design(T,g,M,N,sg)[0]>k/math.sqrt(N) and T<400: T+=2 if T<60 else 5
            out.append(T)
        print(' %8d %.1f %4d %4d %.2f | %.0f %.0f'%(N,k,*out,out[0]/out[1],math.log(N)/math.pi/g,math.log(N)/2/g),flush=True)
# chain
S=24; e=np.linspace(-1.5,1.5,S); U=1.6*(e*e-1)**2+.25*e; pi=np.exp(-U); pi/=pi.sum()
P=np.zeros((S,S))
for i in range(S):
    for j in (i-3,i-2,i-1,i+1,i+2,i+3):
        if 0<=j<S: P[i,j]=min(1,pi[j]/pi[i])/6
    P[i,i]=1-P[i].sum()
P=(P+np.eye(S))/2
ev=np.sort(np.linalg.eigvals(P).real); gt=1-ev[-2]; q=np.zeros(S); q[2]=1; Mt=1/pi[2]; phi=(e>0)*1.; tr=pi@phi
print('2: chain gap %.4f  M %.1f  target %.4f'%(gt,Mt,tr))
_mom={}
def moments(T):
    if T not in _mom:
        PP=[np.eye(S)]
        for j in range(T): PP.append(PP[-1]@P)
        F=np.array([p@phi for p in PP]); m1=F@q                       # F[k]=P^k phi
        W=np.array([q@p for p in PP])*phi                             # W[i]=law at time i, weighted by phi
        G=W@F.T; I,J=np.indices((T+1,T+1)); _mom[T]=(m1,G[np.minimum(I,J),abs(I-J)])
    return _mom[T]
def exact(c,N):
    m1,E=moments(len(c)-1)
    return c@m1-tr, math.sqrt(max(c@E@c-(c@m1)**2,0)/N)
def burn(T,N):
    best=None
    for B in range(T+1):
        c=np.zeros(T+1); c[B:]=1/(T+1-B); b,s=exact(c,N); r=math.hypot(b,s)
        if best is None or r<best[0]: best=(r,B)
    return best
print('   s=T log1/(1-g)   N  T | signed: noise bias sd rmse | nonneg rmse | best burn-in rmse (B) | gain')
keep=None
for s in (1.5,2.5,3.5):
    T=round(s/-math.log1p(-gt))
    for N in (10**3,10**4,10**6):
        _,c=design(T,gt,Mt,N); b,sd=exact(c,N); r=math.hypot(b,sd); _,c0=design(T,gt,Mt,N,False); b0,s0=exact(c0,N); rb,B=burn(T,N)
        print('  %.1f %8d %3d | %6.2f %+.2e %.2e %.2e | %.2e | %.2e (%d) | %.2f'%(s,N,T,abs(c).sum(),b,sd,r,math.hypot(b0,s0),rb,B,rb/r),flush=True)
        if s==2.5 and N==10**4: keep=(T,c,r,B,rb)
T,c,r,B,rb=keep; N=10**4; R=100; cum=P.cumsum(1); es=[];eb=[];ek=[]
for _ in range(R):
    x=np.full(N,2); a=np.zeros(N); d=np.zeros(N); K=np.zeros((S,S))
    for j in range(T+1):
        if j:
            y=np.minimum((rng.random(N)[:,None]>cum[x]).sum(1),S-1); K+=np.bincount(x*S+y,minlength=S*S).reshape(S,S); x=y
        a+=c[j]*phi[x]
        if j>=B: d+=phi[x]/(T+1-B)
    es.append(a.mean()-tr); eb.append(d.mean()-tr)
    Ph=K+1e-9; Ph/=Ph.sum(1,keepdims=True); v=np.linalg.lstsq(np.r_[Ph.T-np.eye(S),np.ones((1,S))],np.r_[np.zeros(S),1],rcond=None)[0]; ek.append(v@phi-tr)
f=lambda v:math.sqrt(np.mean(np.square(v)))
print('3: simulation N=1e4 T=%d, %d repetitions: signed rmse %.3e (exact %.3e), burn-in %.3e (exact %.3e)'%(T,R,f(es),r,f(eb),rb))
print('   stationary law of the estimated 24x24 transition matrix (uses all states and paths): rmse %.3e'%f(ek))
print('4: design gap / true gap, signed rmse (N=1e4, same T)')
for m in (2,1.25,1,.8,.5):
    _,c=design(T,m*gt,Mt,N); b,sd=exact(c,N); print('  %.2f noise %.2f bias %+.2e rmse %.2e  (best burn-in %.2e)'%(m,abs(c).sum(),b,math.hypot(b,sd),rb))
s=-T*math.log1p(-gt); Np=2**11*math.e**2*T**3*(1+s)*N/gt**2
print('5: s %.3f, 4(1+s) %.1f, N\' %.2e, lower bound %.1e'%(s,4*(1+s),Np,math.exp(-area(s,math.log(Np)))/16))
