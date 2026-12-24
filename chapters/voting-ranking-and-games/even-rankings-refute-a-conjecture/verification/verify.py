"""Checks for the chapter. Exact integers and rationals in part 1, interval arithmetic in parts 2 and 3. Every test line must begin with True.
1 the lists of 13 and of 49 pairs in the example with three voters; the identity for tournaments with four vertices; the covariance of the even culture, the
  relations of B, J and S, the icosahedron and the orbits; the bounds for the cube, the culture on six rankings and the symmetry of the cube under a
  transposition; the values for three voters; the means over the even rankings of m candidates; the correlation identity used for five or more candidates.
2 enclosures of the two limits, and the two constants e_4, e_5.
3 the exact second derivative of the limit at the even culture is negative definite on the tied directions supported on even rankings. sympy differentiates
  and substitutes; the signs of the pivots are certified by intervals.
Run: uv run --no-project --with sympy==1.14.0 --with mpmath==1.3.0 python verify.py ; the output must equal verify.txt"""
import itertools as it, math
from fractions import Fraction as F
from collections import Counter
import sympy as sp
from mpmath import iv, mp
ok=lambda s,b:print(bool(b),s)
prs=list(it.combinations(range(4),2));P4=list(it.permutations(range(4)))
e=lambda p,a,b:1 if p.index(a)<p.index(b) else -1
sgn=lambda p:(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
vec=lambda p:tuple(e(p,a,b) for a,b in prs)
def B(s,i,j): return s[prs.index((i,j))] if i<j else -s[prs.index((j,i))]
pf=lambda s:B(s,0,1)*B(s,2,3)-B(s,0,2)*B(s,1,3)+B(s,0,3)*B(s,1,2)
def c3(s): return sum(B(s,a,b)==B(s,b,c)==B(s,c,a) for a,b,c in it.combinations(range(4),3))
trans={vec(p):sgn(p) for p in P4}
cube=list(it.product([1,-1],repeat=6));cyc=[(0,1,2,3),(0,1,3,2),(0,2,1,3)]
ok("identity 1[cycle]=(c3+(Pf^2-1)/8)/2 on 64 tournaments",all((s not in trans)==F(c3(s)+F(pf(s)**2-1,8),2) for s in cube))
def g(s,c):
    y=[B(s,c[k],c[(k+1)%4]) for k in range(4)];return (y[0]+y[2])*(y[1]+y[3])-y[0]*y[1]*y[2]*y[3]
ok("identity 1[cycle]=5/8+(1/8) sum over the three 4-cycles",all((s not in trans)==F(5+sum(g(s,c) for c in cyc),8) for s in cube))
ok("Pf(ranking)=sign",all(pf(vec(p))==sgn(p) for p in P4))
ev=[p for p in P4 if sgn(p)==1]
def third(R):
    o=(0,1,2,3);maj=lambda *r:tuple(1 if sum(x)>0 else -1 for x in zip(*map(vec,r)))
    return {(p,q) for p,q in it.combinations(R,2) if maj(o,p,q) not in trans}
name=lambda p:''.join(str(x+1) for x in p);T13=third(ev);T49=third(P4)
print("  pairs of even rankings that make a cycle with 1234:",*sorted(name(p)+"-"+name(q) for p,q in T13))
print("  number of partners of each ranking, all 24:",*(name(p)+":"+str(sum(p in t for t in T49)) for p in P4))
ok("13 pairs of even rankings and 49 pairs of all rankings make a cycle with 1234",len(T13)==13 and len(T49)==49)
S=sp.Matrix(6,6,lambda i,j:0 if i==j else F(3*sum(vec(p)[i]*vec(p)[j] for p in ev),12))
BB=sp.Matrix(6,6,lambda i,j:0 if i==j else F(3*sum(vec(p)[i]*vec(p)[j] for p in P4),24));J=S-BB;I=sp.eye(6)
ok("3Cov(even)=3I+S, S symmetric 0,+-1, S^2=5I",S**2==5*I and S.T==S and all(abs(S[i,j])==(i!=j) for i in range(6) for j in range(6)))
ok("J is the Pfaffian form, B^2=4I, J^2=I, BJ+JB=0",BB**2==4*I and J**2==I and BB*J+J*BB==sp.zeros(6) and all((sp.Matrix(1,6,s)*J*sp.Matrix(6,1,s))[0]==2*pf(s) for s in cube))
q=lambda s:sum(S[i,j]*s[i]*s[j] for i in range(6) for j in range(i+1,6))
cl=Counter((int(q(s)),{1:"even",-1:"odd"}.get(trans.get(s),"diamond" if abs(pf(s))==3 else "strong")) for s in cube);print("  classes",dict(cl))
# signed permutations preserving S
aut=[]
for pi in it.permutations(range(6)):
    sg=[1]+[S[0,j]*S[pi[0],pi[j]] for j in range(1,6)]
    if all(S[pi[i],pi[j]]*sg[i]*sg[j]==S[i,j] for i in range(6) for j in range(6)): aut+=[(pi,tuple(x*t for x in sg)) for t in(1,-1)]
act=lambda a,s:tuple(int(a[1][i]*s[a[0][i]]) for i in range(6))
orb={frozenset(act(a,s) for a in aut) for s in cube};ok("Aut(S) has order 120, orbits 12,20,20,12",len(aut)==120 and sorted(map(len,orb))==[12,12,20,20])
E12=[vec(p) for p in ev]
G=lambda u,v:sum((sp.sqrt(5)*int(i==j)+S[i,j])*u[i]*v[j] for i in range(6) for j in range(6))
n0=sp.expand(G(E12[0],E12[0]));ang=Counter(sp.radsimp(sp.expand(G(E12[0],v))/n0) for v in E12);print("  cosines in the sqrt5 eigenspace",dict(ang))
ok("even rankings project to the 12 vertices of an icosahedron, reversal=antipode",ang==Counter({sp.Integer(1):1,-sp.Integer(1):1,sp.sqrt(5)/5:5,-sp.sqrt(5)/5:5}) and all(tuple(-x for x in vec(p))==vec(p[::-1]) for p in ev))
V=lambda s:(B(s,0,1)-B(s,2,3))*(B(s,0,2)-B(s,1,3));W=lambda s:(B(s,0,1)+B(s,2,3))*(B(s,0,3)-B(s,1,2))
ok("V,V' in {0,4,-4} vanish off their half, uniform mean 4/3",all((V(s)==0 or B(s,0,1)*B(s,2,3)==-1) and (W(s)==0 or B(s,0,1)*B(s,2,3)==1) and abs(V(s))<=4 and abs(W(s))<=4 for s in cube) and sum(V(vec(p)) for p in P4)==32==sum(W(vec(p)) for p in P4))
abc=lambda s:(B(s,0,1)*B(s,2,3),-B(s,0,2)*B(s,1,3),B(s,0,3)*B(s,1,2))
Q6=[tuple(int(x)-1 for x in w) for w in "1342 2143 2341 3124 4123 4321".split()]
ok("the six rankings: triple-uniform, means (1,1,-1)/3",all(len({tuple(x for x in p if x!=d) for p in Q6})==6 for d in range(4)) and [F(sum(abc(vec(p))[k] for p in Q6),6) for k in range(3)]==[F(1,3),F(1,3),-F(1,3)])
swap=lambda p:tuple({0:1,1:0}.get(x,x) for x in p);turn=lambda p:tuple({0:1,1:2,2:0}.get(x,x) for x in p)
ok("exchange of 1 and 2 acts by (a,b,c) -> (-a,-c,-b), a cyclic relabelling of 1,2,3 by a cyclic shift",all(abc(vec(swap(p)))==(-a,-c,-b) and abc(vec(turn(p))) in ((b,c,a),(c,a,b)) for p in P4 for a,b,c in [abc(vec(p))]))
def corner(x):
    M=sp.eye(6)+BB/3
    for (i,j),t in zip(((0,5),(1,4),(2,3)),(x[0],-x[1],x[2])): M[i,j]=M[j,i]=sp.Rational(t,3)
    return M
cor={x:corner(x) for x in it.product([1,-1],repeat=3)}
ok("corner covariances: positive definite at +-(1,1,1), singular at the six mixed corners",all((M.det()>0 and all(M[:k,:k].det()>0 for k in range(1,7)))==(len(set(x))==1) and (len(set(x))==1 or M.det()==0) for x,M in cor.items()))
def cyc3(R): return F(sum(tuple(1 if a+b+c>0 else -1 for a,b,c in zip(*t)) not in trans for t in it.product([vec(p) for p in R],repeat=3)),len(R)**3)
ok("3 voters: 13/72 and 49/288",cyc3(ev)==F(13,72) and cyc3(P4)==F(49,288))
for m in(4,5,6,7):
    k=m//2;Pm=list(it.permutations(range(m)));pm=list(it.combinations(range(m),2));dbl=math.prod(range(m,0,-2)) if m%2 else math.prod(range(m-1,0,-2))
    f=lambda E:F(sum(sgn(p)*math.prod(1 if p.index(a)<p.index(b) else -1 for a,b in E) for p in Pm),len(Pm))
    low=all(f(E)==0 for j in range(k) for E in it.combinations(pm,j)) if m<7 else all(f(E)==0 for E in [(),((0,1),),((0,1),(2,3)),((0,1),(1,2))])
    ok(f"m={m}: sign orthogonal to products of <{k} comparisons; matching value 1/{dbl}",low and abs(f([(2*i,2*i+1) for i in range(k)]))==F(1,dbl))
for m in(4,5,6):
    v=[[0]*m for _ in range(m)]
    for a,b,w in((0,1,1),(1,2,1),(2,0,1),(0,3,2),(3,1,2),(1,0,2)): v[a][b]+=w;v[b][a]-=w
    kap=set();zero=True;Pm=list(it.permutations(range(m)));pos=[{x:i for i,x in enumerate(p)} for p in Pm]
    eps=lambda p,a,b:1 if p[a]<p[b] else -1
    f=[sum(v[a][b]*eps(p,a,b)*(m-1-2*p[a]) for a in range(m) for b in range(m) if a!=b) for p in pos]
    for a in range(m):
        for b,c in it.combinations([x for x in range(m) if x!=a],2):
            x=F(sum(w*eps(p,a,b)*eps(p,a,c) for w,p in zip(f,pos)),len(Pm));y=v[a][b]+v[a][c]
            if y: kap.add(x/y)
            else: zero&=x==0
    tied=all(sum(w*eps(p,a,b) for w,p in zip(f,pos))==0 for a in range(m) for b in range(a));print("  m",m,"kappa",kap);ok(f"m={m}: E[f e_ab e_ac]=kappa(v_ab+v_ac), kappa>0, f tied, mean 0",len(kap)==1 and min(kap)>0 and zero and tied and sum(f)==0)
# 2 enclosures
iv.prec=80
asin=lambda x:iv.atan2(x,iv.sqrt(1-x*x))
def integ(g,a,b,n=4000):
    s=iv.mpf(0);h=(iv.mpf(b)-a)/n
    for i in range(n): s+=h*g(a+h*iv.mpf([i,i+1]))
    return s
third=iv.mpf(1)/3;r=lambda t:(1+3*t)*(2+3*t)/(7+9*t)
I1=integ(lambda x:asin(x/(1-2*x*x))/iv.sqrt(1-x*x),iv.mpf(0),third)
I2=integ(lambda t:(asin(r(t))-asin(r(-t)))/iv.sqrt(1-t*t),iv.mpf(0),third)
ic=iv.mpf(5)/8-3/iv.pi*asin(third)-6/iv.pi**2*I1;gap=3/(2*iv.pi**2)*I2
print("  IC limit",ic,"\n  gap",gap,"\n  even limit",ic+gap)
ok("0.2605<IC<0.2606, 0.0167<gap<0.0168, even>0.2771",0.2605<ic.a and ic.b<0.2606 and 0.0167<gap.a and gap.b<0.0168 and (ic+gap).a>0.2771)
as5=asin(iv.mpf(1)/5)
for k,EP,Cf in((4,iv.mpf(1)/4+as5/(2*iv.pi),1),(5,iv.mpf(1)/8+3*as5/(4*iv.pi),iv.mpf(1)/2)):
    C=Cf*iv.sqrt(iv.pi/3)/(2*iv.pi)**2;D0=iv.sqrt(iv.pi/2)*EP/(2*iv.pi);x=(k-3)*C/5/D0;print("  k",k,"E_w[y phi/Phi]",x)
    ok(f"k={k}: 3(k+2)E>1"+("; (k-2)E>1/3" if k==5 else ""),(3*(k+2)*x).a>1 and (k==4 or ((k-2)*x).a>1/3))
# 3 Hessian at the even culture
R=sp.symbols('r0:6');comp={(0,1):(2,3),(1,2):(0,3),(2,3):(0,1),(0,3):(1,2),(0,2):(1,3),(1,3):(0,2)};K=list(comp)
Rm=lambda a,b:sp.Integer(1) if a==b else R[K.index((min(a,b),max(a,b)))]
def rho(i,j,k,l):
    x=Rm(i,j);cc=lambda a,b:Rm(a,b)-(Rm(a,i)*Rm(b,i)+Rm(a,j)*Rm(b,j)-x*(Rm(a,i)*Rm(b,j)+Rm(a,j)*Rm(b,i)))/(1-x**2)
    return cc(k,l)/sp.sqrt(cc(k,k)*cc(l,l))
gr=[2/sp.pi/sp.sqrt(1-Rm(*p)**2)*(int((p[1]-p[0])%2)-2/sp.pi*sp.asin(rho(*p,*comp[p])))/8 for p in K]
L=sp.zeros(24,1);H=sp.zeros(24,24)
for c in cyc:
    M=sp.Matrix([[e(p,c[a],c[(a+1)%4])*e(p,c[b],c[(b+1)%4]) for a,b in K] for p in P4])
    pt={R[k]:sp.Rational(sum(M[n,k] for n in range(24) if sgn(P4[n])==1),12) for k in range(6)}
    L+=M*sp.Matrix([sp.simplify(x.subs(pt)) for x in gr]);H+=M*sp.Matrix(6,6,lambda a,b:sp.simplify(sp.diff(gr[a],R[b]).subs(pt)))*M.T
Ei=[n for n in range(24) if sgn(P4[n])==1];Oi=[n for n in range(24) if n not in Ei]
print("  slope(odd)-slope(even) =",sp.simplify(L[Oi[0]]-L[Ei[0]]))
ok("gradient constant on even, on odd; odd-even=-3 sqrt2 asin(3/5)/(4 pi^2)",all(sp.simplify(L[n]-L[Ei[0]])==0 for n in Ei) and all(sp.simplify(L[n]-L[Oi[0]])==0 for n in Oi) and sp.simplify(L[Oi[0]]-L[Ei[0]]+3*sp.sqrt(2)*sp.asin(sp.Rational(3,5))/(4*sp.pi**2))==0)
A=sp.Matrix([[1]*12]+[[e(P4[n],a,b) for n in Ei] for a,b in prs]);N=sp.Matrix.hstack(*A.nullspace());Q=N.T*H.extract(Ei,Ei)*N
iv.prec=120;d=Q.shape[0];m=[[None]*d for _ in range(d)]
def ivev(x):
    if x.is_Rational: return iv.mpf(int(x.p))/int(x.q)
    if x==sp.pi: return +iv.pi
    if x.is_Add: return sum((ivev(a) for a in x.args),iv.mpf(0))
    if x.is_Mul:
        o=iv.mpf(1)
        for a in x.args:o*=ivev(a)
        return o
    if x.is_Pow:
        b=ivev(x.args[0]);t=x.args[1]
        if t.is_Integer: return b**int(t)
        return iv.sqrt(b)**int(2*t)
    if x.func==sp.asin: return asin(ivev(x.args[0]))
    raise ValueError(x)
m=[[ivev(sp.expand(Q[i,j])) for j in range(d)] for i in range(d)];piv=[]
for i in range(d):
    piv.append(m[i][i])
    for j in range(i+1,d):
        t=m[j][i]/m[i][i]
        for k in range(d): m[j][k]-=t*m[i][k]
print("  pivots",[mp.nstr(mp.mpf(x.b),6) for x in piv]);ok("dimension 5, all LDL pivots negative: Hessian negative definite",d==5 and all(x.b<0 for x in piv))
