"""Check every row by integer convolution and the paper's rational inequalities."""
from csv import DictReader
from fractions import Fraction
from math import comb
from pathlib import Path


def allowed(n,t):
    delta=Fraction(1,20)-t
    return 20*(2*t*(n-2)+1)<=n-1 or 4*(n-2)**2*delta**3>=27*t+18*delta


def validate(n,rows):
    k=n//2
    h=k//2
    all_count=comb(n,k)
    redrawn=comb(k,h)**2
    t=int(rows[0]["cutoff_ppm"])
    if t>=0:
        assert allowed(n,Fraction(t,10**6))
    assert not allowed(n,Fraction(t+1,10**6))
    block=[[(i,comb(x,i)*comb(k-x,h-i)) for i in range(max(0,x-h),min(x,h)+1)]
           for x in range(k+1)]
    assert len(rows)==n+1
    worst=[0]*3
    for m,r in enumerate(rows):
        assert m==int(r["responders"]) and int(r["cutoff_ppm"])==t
        splits=[(i,comb(m,i)*comb(n-m,k-i)) for i in range(max(0,m-k),min(m,k)+1)]
        assert int(r["total"])==sum(c for _,c in splits)==all_count
        errors=[0]*3
        for x,count in splits:
            d=abs(2*x-m)
            uncond=sum(v for i,v in splits if abs(2*i-m)>=d)
            restricted=sum(a*b for i,a in block[x] for j,b in block[m-x] if abs(2*(i+j)-m)>=d)
            for idx,passes in enumerate((20*uncond<=all_count,20*restricted<=redrawn,
                                         10**6*restricted<=t*redrawn)):
                errors[idx]+=count*passes
        for i,name in enumerate(("full","balanced","corrected")):
            assert errors[i]==int(r[name+"_rejections"])
            worst[i]=max(worst[i],errors[i])
    print(n,t,*(f"{100*x/all_count:.5f}" for x in worst))


rows=list(DictReader(Path(__file__).with_name("result.csv").open()))
for n in range(4,121,4):
    validate(n,[r for r in rows if int(r["n"])==n])
