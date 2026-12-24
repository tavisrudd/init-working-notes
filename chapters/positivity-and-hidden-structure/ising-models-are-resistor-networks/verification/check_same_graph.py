"""Exact rational checks of the main theorem and of the theorem on the same graph. Random plane graphs with fixed seed; no proof uses them.
Part 1. Plane graphs G inside a grid or a wheel, terminals on the outer face, Ising with rational x_e = tanh J_e, by even subgraphs.
  A = -off(M^{-1}). All circular minors of A are >= 0, and the set of circular pairs with a positive minor equals the set for a
  resistor network with other random conductances on the same graph G.
Part 2. Resistor networks on the same graphs with random masses, Green matrix g on the terminals. All maximal minors of the doubled matrix
  are >= 0, computed with columns g_jj e_j -+ y_j (scaling to unit diagonal multiplies rows and pairs of columns by positive numbers)."""
from fractions import Fraction as Q
from itertools import combinations
import random
def det(m):
    m=[r[:] for r in m];n=len(m);d=Q(1)
    for c in range(n):
        p=next((r for r in range(c,n) if m[r][c]!=0),None)
        if p is None: return Q(0)
        if p!=c: m[c],m[p]=m[p],m[c];d=-d
        d*=m[c][c]
        for r in range(c+1,n):
            if m[r][c]!=0:
                f=m[r][c]/m[c][c]
                for k in range(c,n): m[r][k]-=f*m[c][k]
    return d
def inv(m):
    n=len(m);a=[r[:]+[Q(i==j) for j in range(n)] for i,r in enumerate(m)]
    for c in range(n):
        p=next(r for r in range(c,n) if a[r][c]!=0);a[c],a[p]=a[p],a[c];f=a[c][c];a[c]=[x/f for x in a[c]]
        for r in range(n):
            if r!=c and a[r][c]!=0: f=a[r][c];a[r]=[x-f*y for x,y in zip(a[r],a[c])]
    return [r[n:] for r in a]
def ising(nv,E,x,B):
    w={0:Q(1)}
    for (u,v),t in zip(E,x):
        k=1<<u|1<<v;new=dict(w)
        for s,c in w.items(): new[s^k]=new.get(s^k,0)+c*t
        w=new
    return [[Q(1) if i==j else w.get(1<<i|1<<j,Q(0))/w[0] for j in B] for i in B]
def schur(K,B):
    I=[i for i in range(len(K)) if i not in B]
    if not I: return [[K[i][j] for j in B] for i in B]
    Ki=inv([[K[i][j] for j in I] for i in I])
    return [[K[i][j]-sum(K[i][I[a]]*Ki[a][b]*K[I[b]][j] for a in range(len(I)) for b in range(len(I))) for j in B] for i in B]
def lap(nv,E,c,m):
    K=[[Q(0)]*nv for _ in range(nv)]
    for i in range(nv): K[i][i]+=m[i]
    for (u,v),t in zip(E,c): K[u][u]+=t;K[v][v]+=t;K[u][v]-=t;K[v][u]-=t
    return K
def circ(A,sgn):
    n=len(A);out={}
    for k in range(1,n//2+1):
        for S in combinations(range(n),2*k):
            for r in range(k):
                T=S[r:]+S[:r];out[T,k]=det([[sgn*A[i][j] for j in T[k:][::-1]] for i in T[:k]])
    return out
def minpl(G):
    n=len(G);C=[]
    for j in range(n):
        y=[Q(0) if i==j else (-1)**(i+j+(i<j))*G[i][j] for i in range(n)];e=[G[j][j] if i==j else Q(0) for i in range(n)]
        C+= [[a+b for a,b in zip(e,y)],[a-b for a,b in zip(e,y)]]
    return min(det([C[c] for c in I]) for I in combinations(range(2*n),n))
def grid(a,b):
    f=lambda i,j:i*b+j
    return [(f(i,j),f(i+1,j)) for i in range(a-1) for j in range(b)]+[(f(i,j),f(i,j+1)) for i in range(a) for j in range(b-1)]
if __name__=='__main__':
    random.seed(2127); rq=lambda:Q(random.randint(1,9),10)
    # plane graphs: (vertices, edges, boundary in cyclic order)
    base=[(9,grid(3,3)+[(0,4)],[0,1,2,5,8,7,6,3]),(12,grid(3,4),[0,1,2,3,7,11,10,9,8,4]),(7,[(i,(i+1)%6) for i in range(6)]+[(i,6) for i in range(6)],list(range(6)))]
    cnt=pos=zero=cells=0;seen=set();neg=0
    for t in range(150):
        nv,E,B=base[t%3];E=[e for e in E if random.random()<.85];B=sorted(random.sample(range(len(B)),min(len(B),random.choice([4,5,6]))));B=[base[t%3][2][i] for i in B]
        # drop vertices in components that miss the boundary: they do not change either side
        r=list(range(nv))
        for u,v in E: r=[r[v] if x==r[u] else x for x in r]
        ok={r[b] for b in B};keep=[v for v in range(nv) if r[v] in ok];ix={v:i for i,v in enumerate(keep)}
        E=[(ix[u],ix[v]) for u,v in E if u in ix];B=[ix[b] for b in B];nv=len(keep)
        M=ising(nv,E,[rq() for _ in E],B);K=inv(M);a=circ(K,-1)
        L=schur(lap(nv,E,[rq() for _ in E],[Q(0)]*nv),B);l=circ(L,-1)
        assert all(v>=0 for v in a.values()) and all((a[k]>0)==(l[k]>0) for k in a)
        cnt+=1;pos+=sum(v>0 for v in a.values());zero+=sum(v==0 for v in a.values());seen.add((len(B),tuple(v>0 for v in a.values())))
        G=inv(schur(lap(nv,E,[rq()**random.choice([1,4]) for _ in E],[random.choice([Q(0),rq()]) for _ in range(nv)] if False else [rq()*Q(1,random.choice([1,50])) for _ in range(nv)]),B))
        if len(B)<6 or t%5==0: assert minpl(G)>=0;neg+=1
    print('part 1: graphs',cnt,'minors positive',pos,'zero',zero,'different patterns',len(seen),'- signs of A agree with the electrical network on the same graph in all cases')
    print('part 2: Green functions',neg,'- all Pluecker coordinates >= 0')
