"""N_H for all subgraphs H of the four-cycle 0123 with the diagonal 02: q^4 if H contains the four-cycle, else 0.  Exact, instant."""
from collections import defaultdict
from itertools import combinations
from partitions import canon, bform
E0=[(0,1),(1,2),(2,3),(0,3),(0,2)]
for r in range(6):
    for E in combinations(E0,r):
        st=[]
        for mask in range(1<<r):
            lab=[0,1,2,3]
            for i,(u,v) in enumerate(E):
                if mask>>i&1: a,b=lab[u],lab[v]; lab=[a if x==b else x for x in lab]
            g={}
            for i,x in enumerate(lab): g.setdefault(x,[]).append(i)
            st.append((canon(g.values()),len(g)))
        d=defaultdict(int)
        for m in range(1<<r):
            (a,x),(b,y)=st[m],st[(1<<r)-1-m]; d[x+y]+=bform(a,b,(0,1,2,3))
        d={e:v for e,v in d.items() if v}
        assert d==({5:2,4:-4} if set(E0[:4])<=set(E) else {}),(E,d)
print('32 subgraphs checked')
