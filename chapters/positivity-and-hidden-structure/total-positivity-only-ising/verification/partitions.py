"""Noncrossing partitions and the bilinear form b of the four-point defect."""
import itertools, sys
def setparts(s):
    if not s: yield []; return
    a=s[0]
    for p in setparts(s[1:]):
        yield [[a]]+p
        for i in range(len(p)): yield p[:i]+[[a]+p[i]]+p[i+1:]
def nc(p):
    for A,B in itertools.combinations(p,2):
        for a,c in itertools.combinations(A,2):
            ins=[a<x<c for x in B]
            if any(ins) and not all(ins): return False
    return True
def canon(p): return tuple(sorted(tuple(sorted(b)) for b in p))
def NC(n): return [canon(p) for p in setparts(list(range(n))) if nc(p)]
def join(p,x,y):
    bx=[b for b in p if x in b][0]; by=[b for b in p if y in b][0]
    if bx==by: return p
    return canon([b for b in p if b not in(bx,by)]+[bx+by])
def same(p,x,y): return any(x in b and y in b for b in p)
def spin(p,S):
    "even in every block"
    return all(sum(1 for s in S if s in b)%2==0 for b in p)
def bform(p,s,T):
    i,j,k,l=T
    f=lambda S,T_: int(spin(p,S))*int(spin(s,T_))+int(spin(s,S))*int(spin(p,T_))
    return f((i,j,k,l),())-f((i,j),(k,l))-f((i,l),(j,k))+f((i,k),(j,l))
if __name__=='__main__':
    n=int(sys.argv[1]); P=NC(n); print(n,len(P))
    def show(f):
        out={}
        for a in range(len(P)):
            for b_ in range(a,len(P)):
                v=f(P[a],P[b_])
                if v: out[(P[a],P[b_])]=v
        return out
    pairs=[(a,b) for a in range(len(P)) for b in range(a,len(P))]
    T=(0,1,2,3)
    fm=lambda p:'|'.join(''.join(map(str,b)) for b in p)
    if n==4:
        for k,v in show(lambda p,s:bform(p,s,T)).items(): print(fm(k[0]),fm(k[1]),v)
        for x,y in((0,1),(1,2)):
            print('J',x,y)
            for k,v in show(lambda p,s:bform(join(p,x,y),s,T)+bform(p,join(s,x,y),T)).items(): print(fm(k[0]),fm(k[1]),v)
