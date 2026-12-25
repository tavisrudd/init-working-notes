"""Second, independent checker for the certificates of share_cert.py, and checker for the upper bounds in witnesses.json.
Replay from this directory:
  python3 -B second_check.py cert-5-4.json.xz [more certificates]
  python3 -B second_check.py witnesses witnesses.json
It does not import share_cert.py. Exact arithmetic, standard library only.

Lower bounds. For each listed orientation and each leaf the program forms, in the unknowns v_e (edges) and M_c (least value on target c),
  R = sum_pi lambda_pi K(pi) - N*B*sum_e v_e - sum rho (M_c - M_c') - sum nu (v_b - v_a(c)),     N = sum lambda, c contained in c',
then replaces M_c by v_e if c={e}, and mu_c units of M_c by v_a(c) (equality at this leaf, a(c) = the least edge of c).
If all coefficients of R are >= 0 then sum lambda K >= N*B*sum v on the region of the leaf. All multipliers must be nonnegative integers.
Orientations: the listed ones are pairwise not isomorphic and their orbits, of size n!/|Aut|, add up to 2^(n choose 2).
Indices are checked to be in range, and only targets with two or more edges may be decided.

Upper bounds. Each list of blocks is checked against the definition of a scale structure (balance of begins and ends in each component),
and the largest kept value K* over all partitions is computed. The entry with "arcs" is an oriented valuation; there K is computed, so it
bounds Lambda(n,k) and not c(n,k). The program works by assertions and refuses to run with python -O."""
import sys, json, lzma
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial
if not __debug__: sys.exit('assertions are switched off')
def setparts(xs):
    if not xs: yield []; return
    for p in setparts(xs[:-1]):
        for i in range(len(p)): yield p[:i]+[p[i]+[xs[-1]]]+p[i+1:]
        yield p+[[xs[-1]]]
def rgs(p,n):
    p=sorted(p,key=min); return tuple(next(i for i,b in enumerate(p) if x in b) for x in range(n))
def parts(n,k): return sorted((rgs(p,n) for p in setparts(list(range(n))) if len(p)==k))
def cert(fn):
    lines=lzma.open(fn,'rt').read().splitlines(); h=json.loads(lines[0]); n,k,B=h['n'],h['k'],Q(h['bound'])
    E=list(combinations(range(n),2)); P=parts(n,k); canon=set(); orb=0; nleaf=0
    for line in lines[1:]:
        r,tree=json.loads(line); assert 0<=r<1<<len(E)
        # bit 1 is read as "from the smaller to the larger end"; the opposite reading reverses all edges and changes no target
        arc={(a,b) if r>>i&1 else (b,a) for i,(a,b) in enumerate(E)}
        im=[tuple(sorted((s[a],s[b]) for a,b in arc)) for s in permutations(range(n))]
        me=tuple(sorted(arc)); aut=im.count(me); c=min(im); assert c not in canon; canon.add(c); orb+=factorial(n)//aut
        tg={}; K=[]
        for p in P:
            seen={}
            for e in E:
                x,y=sorted((p[e[0]],p[e[1]]))
                if x!=y: seen.setdefault((x,y),[]).append(e)
            row=[]
            for (x,y),es in seen.items():          # in the order of the first edge
                fw=sum(p[a if (a,b) in arc else b]==x for a,b in es)
                if fw in (0,len(es)): row.append(tg.setdefault(tuple(es),len(tg)))
            K.append(row)
        T=list(tg); ok=lambda j,m: type(j) is int and 0<=j<m; amt=lambda x: type(x) is int and x>=0
        stack=[(tree,())]
        while stack:
            t,dec=stack.pop(); D=dict(dec)
            if 'c' in t:
                c=t['c']; assert ok(c,len(T)) and len(T[c])>1 and c not in D and len(t['s'])==len(T[c])
                stack+=[(t['s'][i],dec+((c,T[c][i]),)) for i in range(len(T[c]))]; continue
            nleaf+=1; R={}
            def add(u,x): R[u]=R.get(u,0)+x
            N=0
            for p,x in t['lam']:
                assert ok(p,len(P)) and amt(x); N+=x
                for c in K[p]: add(('M',c),x)
            assert N>0
            for e in E: add(e,-N*B)
            for c,d,x in t['rho']:
                assert ok(c,len(T)) and ok(d,len(T)) and amt(x) and set(T[c])<=set(T[d]); add(('M',c),-x); add(('M',d),x)
            for c,b,x in t['nu']:
                e=T[c][0]; assert c in D and amt(x) and ok(b,len(E)) and E[b] in T[c]; add(E[b],-x); add(D[c],x)
            for c,x in t['mu']: assert c in D and amt(x); add(('M',c),-x); add(D[c],x)
            for u in [u for u in R if u[0]=='M' and len(T[u[1]])==1]: add(T[u[1]][0],R.pop(u))
            assert min(R.values())>=0,(r,R)
    assert orb==1<<len(E); print(f'OK {n} {k}: {len(canon)} classes, orbits add up to 2^{len(E)}, {nleaf} leaves, Lambda >= {B}')
def wit(fn):
    for w in json.load(open(fn)):
        n,k=w['n'],w['k']; I={}; comp={x:{x} for x in range(n)}
        for l,bl in enumerate(w['blocks'] if 'blocks' in w else [w['arcs']]):
            if 'blocks' in w and not (len(bl)==1 and Q(bl[0][2])==0):
                for C in comp.values(): assert sum(a in C for a,_,_ in bl)==sum(b in C for _,b,_ in bl)
            for a,b,v in bl:
                assert frozenset((a,b)) not in I and Q(v)>=0; I[frozenset((a,b))]=(l,Q(v),a)
            for a,b,_ in bl:
                C=comp[a]|comp[b]
                for x in C: comp[x]=C
        assert len(I)==n*(n-1)//2; best=0
        for p in setparts(list(range(n))):
            if len(p)!=k: continue
            t=0
            for A,C in combinations(p,2):
                q=[I[frozenset((a,c))]+(I[frozenset((a,c))][2]==a,) for a in A for c in C]
                if len({z[3] for z in q})==1 and min(z[1] for z in q)>0:
                    l=min(z[0] for z in q); f=[z[1] for z in q if z[0]==l]; t+=min(f)*(len(f) if 'blocks' in w else 1)
            best=max(best,t)
        s=best/sum(v for _,v,_ in I.values()); assert s==Q(w['claim']); print('OK',n,k,'c' if 'blocks' in w else 'Lambda','<=',s)
if sys.argv[1]=='witnesses': wit(sys.argv[2])
else:
    for f in sys.argv[1:]: cert(f)
