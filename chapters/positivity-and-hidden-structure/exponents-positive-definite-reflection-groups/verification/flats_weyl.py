"""Restricted arrangements A^X of the Weyl groups E6, E7, E8, F4, G2 from the extended Dynkin diagram.

For t prime to the marks c_i and to the index of connection f, the W-orbits on P/tP (P the coweight lattice) are the solutions of
sum c_i x_i = t in integers x_i >= 0, modulo a group of order f acting freely; the point x has stabiliser W_J, J = {i : x_i = 0}.
Hence  chi(A^X,t)/[N(W_X):W_X] = (1/f) sum_{J ~ X} #{x > 0 off J : sum_{i not in J} c_i x_i = t}.
Conjugacy classes of J are told apart by (type, |A^X|); the program checks that this suffices through the final identities:
  sum_X a_X(t) |W|/|W_X| = t^n   and   sum_X a_X(t) = prod (t+e_i)/|W|.
Output, per orbit of flats X: type of W_X, dim X, |A^X|, [N(W_X):W_X], integer roots of chi(A^X,t).
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, prod
import json
def cartan(name):
    n=int(name[1:]); C=[[2*(i==j) for j in range(n)] for i in range(n)]
    def e(i,j,a=-1,b=-1): C[i][j]=a; C[j][i]=b
    if name[0]=='E':
        for i,j in [(0,2),(2,3),(1,3)]+[(k,k+1) for k in range(3,n-1)]: e(i,j)
    if name=='F4': e(0,1); e(1,2,-2,-1); e(2,3)
    if name=='G2': e(0,1,-1,-3)
    return C
def roots(C):   # C[i][j]=<alpha_i,alpha_j^vee>
    n=len(C); R={tuple(int(i==j) for j in range(n)) for i in range(n)}; todo=list(R)
    while todo:
        r=todo.pop()
        for j in range(n):
            c=sum(r[i]*C[i][j] for i in range(n)); s=list(r); s[j]-=c; s=tuple(s)
            if min(s)>=0 and s not in R: R.add(s); todo.append(s)
    return sorted(R,key=sum)
ORD={'A':lambda n:prod(range(1,n+2)),'B':lambda n:2**n*prod(range(1,n+1)),'D':lambda n:2**(n-1)*prod(range(1,n+1)),
     'E':lambda n:{6:51840,7:2903040,8:696729600}[n],'F':lambda n:1152,'G':lambda n:12}
def comptype(nodes,M):  # connected diagram; M = coxeter matrix products a_ij a_ji
    n=len(nodes); ed=[(i,j) for i,j in combinations(nodes,2) if M[i][j]]
    if any(M[i][j]==3 for i,j in ed): return 'G',2
    d=[i for i,j in ed if M[i][j]==2]
    deg={i:sum(i in x for x in ed) for i in nodes}
    if d:
        i,j=[x for x in ed if M[x[0]][x[1]]==2][0]
        return ('F',4) if n==4 and deg[i]==2 and deg[j]==2 else ('B',n)
    b=[i for i in nodes if deg[i]==3]
    if not b: return 'A',n
    arms=[]
    for s in [j for j in nodes if M[b[0]][j]]:
        L=0;p,c=b[0],s
        while c is not None:
            L+=1; nx=[k for k in nodes if M[c][k] and k!=p]; p,c=c,(nx[0] if nx else None)
        arms.append(L)
    arms.sort(); return ('D',n) if arms[:2]==[1,1] else ('E',n)
def comps(J,M):
    J=set(J);out=[]
    while J:
        st=[J.pop()];c=list(st)
        while st:
            x=st.pop()
            for y in [y for y in J if M[x][y]]: J.remove(y);st.append(y);c.append(y)
        out.append(sorted(c))
    return out
def polymul(a,b):
    r=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def interp(xs,ys):
    P=[F(0)]
    for i,x in enumerate(xs):
        q=[F(ys[i])]
        for j,z in enumerate(xs):
            if j!=i: q=polymul(q,[F(-z,x-z),F(1,x-z)])
        P=[(P[k] if k<len(P) else 0)+(q[k] if k<len(q) else 0) for k in range(max(len(P),len(q)))]
    return P
EXP={'E6':[1,4,5,7,8,11],'E7':[1,5,7,9,11,13,17],'E8':[1,7,11,13,17,19,23,29],'F4':[1,5,7,11],'G2':[1,5]}
IND={'E6':3,'E7':2,'E8':1,'F4':1,'G2':1}
def main():
    res={}
    for W in EXP:
        n=int(W[1:]);C=cartan(W);R=roots(C); th=R[-1]; assert sum(th)==EXP[W][-1] and len(R)==sum(EXP[W])
        # symmetrise: (a_i,a_j)=C[i][j]*l_j/2
        l=[None]*n; l[0]=F(1); ch=True
        while ch:
            ch=False
            for i in range(n):
                for j in range(n):
                    if l[i] is not None and l[j] is None and C[i][j]: l[j]=l[i]*F(C[j][i],C[i][j]); ch=True
        ip=lambda a,b:sum(a[i]*b[j]*C[i][j]*l[j]/2 for i in range(n) for j in range(n))
        nodes=[tuple(int(i==j) for j in range(n)) for i in range(n)]+[tuple(-x for x in th)]
        N=n+1; M=[[0 if i==j else int(4*ip(nodes[i],nodes[j])**2/(ip(nodes[i],nodes[i])*ip(nodes[j],nodes[j]))) for j in range(N)] for i in range(N)]
        marks=list(th)+[1]
        maxl=max(ip(x,x) for x in nodes)
        def key(J):
            # number of hyperplanes of A^X, X = common kernel of the nodes in J
            Jl=list(J); basis=[]
            rows=[[F(c) for c in nodes[j]] for j in Jl]
            piv=[]
            for r in rows:
                r=r[:]
                for p,b in piv:
                    if r[p]: f=r[p]; r=[x-f*y for x,y in zip(r,b)]
                p=next((k for k,x in enumerate(r) if x),None)
                if p is None: raise ValueError
                r=[x/r[p] for x in r]
                piv=[(pp,[x-bb[p]*y for x,y in zip(bb,r)]) for pp,bb in piv]+[(p,r)]
            S=set(); inspan=0
            for r in R:
                r=[F(x) for x in r]
                for p,b in piv:
                    if r[p]: f=r[p]; r=[x-f*y for x,y in zip(r,b)]
                q=next((x for x in r if x),None)
                if q is None: inspan+=1
                else: S.add(tuple(x/q for x in r))
            ts=[]
            for c in comps(J,M):
                a,m=comptype(c,M); lg=max(ip(nodes[x],nodes[x]) for x in c)
                if W in('F4','G2') and a=='A' and lg<maxl: a='a'
                if (a,m)==('B',3): a='B' if sum(ip(nodes[x],nodes[x])==maxl for x in c)==2 else 'C'
                ts.append((a,m))
            ts.sort(); o=prod(ORD[a.upper().replace('C','B')](m) for a,m in ts)
            nref=sum({'A':m*(m+1)//2,'B':m*m,'D':m*(m-1),'E':{6:36,7:63,8:120}.get(m,0),'F':24,'G':6}[a.upper().replace('C','B')] for a,m in ts)
            par=nref==inspan   # W_J is parabolic iff it has all reflections in its span
            return (' '.join(f'{a}{m}' for a,m in ts) or '1',len(S)),o,par
        good=[T for T in range(1,200) if all(gcd(T,c)==1 for c in marks) and gcd(T,IND[W])==1][:n+3]
        cls={}
        for r in range(n+1):
            for J in combinations(range(N),r):
                k,o,par=key(J); off=[marks[i] for i in range(N) if i not in J]
                cnt=[1]+[0]*max(good)
                for c in off:
                    new=[0]*len(cnt)
                    for x in range(c,len(cnt)): new[x]=new[x-c]+cnt[x-c]
                    cnt=new
                v=[cnt[T] for T in good]
                if not par: assert not any(v); continue
                e=cls.setdefault((n-r,)+k,[o,[0]*len(good)]); e[1]=[a+b for a,b in zip(e[1],v)]
        tot=[F(0)]*(n+1); triv=[F(0)]*(n+1); rows=[]
        for (dim,typ,cntH),(o,v) in sorted(cls.items(),reverse=True):
            P=interp(good,[F(x,IND[W]) for x in v]); assert not any(P[dim+1:]); P=P[:dim+1]
            idx=1/P[dim]; assert idx.denominator==1
            Q=[x*idx for x in P]; rt=[]
            for b in range(0,60):
                while len(Q)>1 and sum(c*b**i for i,c in enumerate(Q))==0:
                    rt.append(b); q=[];a=F(0)
                    for c in Q[::-1]: a=a*b+c; q.append(a)
                    Q=q[:-1][::-1]
            assert len(rt)==dim and sum(rt)==cntH,(W,typ,rt,cntH)
            rows.append((typ,dim,cntH,int(idx),rt))
            for i,x in enumerate(P): tot[i]+=x*ORD[W[0]](n)/o; triv[i]+=x
        assert tot==[0]*n+[1],tot
        q=[F(1,ORD[W[0]](n))]
        for e in EXP[W]: q=polymul(q,[F(e),F(1)])
        assert triv==q
        res[W]=rows
        print('##',W,'orbits',len(rows),'identities ok')
        for r in rows: print(*r[:4],r[4],sep=' | ')
if __name__=='__main__': main()
