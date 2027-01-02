"""Independent integer checks of the witnesses and selected count-law rows."""
from csv import DictReader
from math import comb
from pathlib import Path

S = 2**52
print("trials blocks grid checked estimated lower upper independent_rows")
for row in DictReader(Path(__file__).with_name("result.csv").open()):
    n,h,lo,hi = (int(row[k]) for k in ("trials","grid","lower_units","upper_units"))
    cuts,settings,q = (list(map(int,row[k].split())) for k in ("cuts","settings","law"))
    assert sum(q)==S and q==q[::-1] and min(q)>=0 and 0<=hi-lo<=S//4096
    assert cuts[0]==0 and cuts[-1]==n+1 and len(cuts)==1+len(settings)
    assert all(a<b for a,b in zip(cuts,cuts[1:]))
    den = h**n

    def numerators(j):
        a = (h-j)**n
        if j==h:
            return [0]*n+[den]
        result=[a]
        for i in range(n):
            a = a*(n-i)*j//((i+1)*(h-j))
            result.append(a)
        assert sum(result)==den
        assert result[n//2]==comb(n,n//2)*j**(n//2)*(h-j)**(n-n//2)
        return result

    total=sum(sum(numerators(j)[a:b]) for a,b,j in zip(cuts,cuts[1:],settings))
    assert (total-den)*S>=lo*len(settings)*den
    test = range(h+1) if n<=32 else sorted(set(settings)|{j*h//64 for j in range(65)})
    for j in test:
        excess = sum(max(p*S-x*den,0) for p,x in zip(numerators(j),q))
        assert excess<=hi*den
    print(n,len(settings),h,row["checked_rows"],row["estimate"],lo/S,hi/S,len(test))
