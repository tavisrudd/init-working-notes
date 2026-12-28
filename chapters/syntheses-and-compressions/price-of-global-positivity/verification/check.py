"""Check a Gaussian profile and a single-angle spectral bound by integer arithmetic."""
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
import sys

if not __debug__:
    raise RuntimeError("assertions required")
r, b, a = Q('.8682'), Q('1.1179'), Q('.37407')
L, U = Q('.89521660'), 2*a + b*(1-r)
def spectral(x, y, jcoef):
    # Diagonal congruence removes square roots, upper pi lowers the PSD update.
    x -= y*r**121/2
    def h(i): return (-1)**(i//2)*factorial(i)//(2**(i//2)*factorial(i//2))
    def coef(i):
        d = (y*r**i-jcoef*(i==0))/2
        return (1/x - 1/(x+d))*Q(2*h(i)**2, factorial(i))/Q('3.141592653589794')
    even = [(i,Q(coef(i)*10**25//1,10**25)) for i in range(0,120,2)]
    odd = range(1,120,2)
    n = len(odd)
    def entry(j,k):
        v = sum(w/((j-i)*(k-i)) for i,w in even)
        if j == k:
            v += (2/(y*r**j)-1/x)*Q(factorial(j),(j*h(j-1))**2)
        return (v*10**16).__floor__() - n*(j==k)
    B = [[entry(j,k) if j<=k else 0 for k in odd] for j in odd]
    prev = 1
    for i in range(n):
        p = B[i][i]
        assert p > 0
        for j in range(i+1,n):
            for k in range(j,n):
                B[j][k], rem = divmod(p*B[j][k]-B[i][j]*B[i][k], prev)
                assert rem == 0
        prev = p
    return n

# A fixed-point value X means X/D. All divisions explicitly round down or up.
D, Z, E = 2**80, 2**36, 2**42
def ceil(x, y):
    return -(-x//y)

def atan(n, count):
    return sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(count))

pl = Q('3.141592653589793')
ph = Q('3.141592653589794')
assert pl < 16*atan(5,16)-4*atan(239,5) < 16*atan(5,17)-4*atan(239,6) < ph
pi = int(pl*D)

# Isolate all positive roots of P_6. At a root, w=(1-x^2)/(18 P_5(x)^2).
def rule():
    def p6(x):
        return 231*x**6-315*x**4*D**2+105*x**2*D**4-5*D**6
    for i in (2,6,9):
        l, h = i*D//10, (i+1)*D//10
        assert p6(l)*p6(h)<0
        while h-l>1:
            t=(l+h)//2
            if p6(l)*p6(t)<0:
                h=t
            else:
                l=t
        assert p6(l)*p6(h)<0
        lo=63*l**5-70*h**3*D**2+15*l*D**4
        hi=63*h**5-70*l**3*D**2+15*h*D**4
        assert lo*hi>0
        wl=(D**2-h*h)*64*D**9//(18*max(lo*lo,hi*hi))
        wh=ceil((D**2-l*l)*64*D**9,18*min(lo*lo,hi*hi))
        assert 0<wl<=wh<D
        yield l,h,wl,wh
        yield -h,-l,wl,wh

gauss=list(rule())
def dyadic(v):
    a,p=v.split('p')
    whole,part=a.split('.')
    den=16**len(part)*2**-int(p) if int(p)<0 else 16**len(part)
    t,r=divmod(int(whole+part,16)*2**max(int(p),0)*D,den)
    assert r==0
    return t
knots=[tuple(map(dyadic,line.split())) for line in Path('profile_hex.txt').read_text().splitlines()]
assert len(knots)==200 and knots[0]==(0,0)
for (x,y),(u,v) in zip(knots,knots[1:]):
    assert 0<=x<u and 0<=y<=v and 10*v<=27*u
    if x*1000<=55*D:
        assert 1000*v<=2501*u
assert u*1000>55*D and u<2*D

def nodes(end,width):
    for (x,y),(u,v) in zip(knots,knots[1:]+[(4*D,knots[-1][1])]):
        if x>=end:
            break
        length=min(u,end)-x
        n=ceil(length,width)
        for j in range(n):
            a=x+j*length//n
            d=x+(j+1)*length//n-a
            assert 0<d<=width
            for l,h,wl,wh in gauss:
                tl=a+d*(D+l)//(2*D)
                th=a+ceil(d*(D+h),2*D)
                fl=y+(tl-x)*(v-y)//(u-x)
                fh=y+ceil((th-x)*(v-y),u-x)
                yield tl,th,fl,fh,d*wl//(2*D),ceil(d*wh,2*D)

def exponential(x):
    # exp(-x/D) by Taylor terms through 15 and 16, then eight squarings.
    assert 0<=x<=128*D
    l=h=D
    tl=th=D
    for k in range(1,17):
        tl,th=tl*x//(256*D*k),ceil(th*x,256*D*k)
        if k%2:
            l-=th
            h-=tl
        elif k<16:
            l+=tl
            h+=th
        else:
            h+=th
    assert 0<l<=h
    for _ in range(8):
        l,h=l*l//D,ceil(h*h,D)
    return l,h

def moments():
    m=d=0
    for tl,th,fl,fh,wl,wh in nodes(7*D//2,D//20):
        m+=tl*fl*wl*exponential(ceil(th**4,2*D**3))[0]
        d+=th*fh*fh*wh*exponential(tl**4//(2*D**3))[1]
    err=Q(4,10**9)
    return (Q(m*isqrt(int(2*D**2/ph)),D**5)-err,
            Q(d*(1+isqrt(int(2*D**2/pl))),D**6)+err)

def ratio(q, proc):
    assert D>>24<=q<=D
    # l/D <= (q/D)^(1/4) < (l+1)/D
    l=isqrt(isqrt(q*D**3))
    end=ceil(17*(l+1),5)
    assert 100000*end<=340001*l
    beta=isqrt((D-q)*D**2//(2*D-q))
    rows=[]
    for tl,th,_,fh,_,wh in nodes(end,l//10):
        s=tl*D//(l+1)
        a=Z*s**4//(2*(2*D-q)*D**3)
        b=Z*s*s*beta//D**3
        w=ceil(Z*th*fh*wh,l**3)
        rows.append(f'{a} {b} {w}')
    print(len(rows),*rows,sep='\n',file=proc.stdin,flush=True)
    h,t=map(int,proc.stdout.readline().split())
    return Q(2*D**2*((h<<64)+t),Z**2*E*pi*isqrt((2*D-q)*D))+Q(25,10**7)

def cover(x,y,fx,fy,proc):
    bound=max(fx,fy)+Q(15*(y-x)**2,4*x*x)
    if bound<Q('1.00012787'):
        return 1,bound
    t=isqrt(x*y)
    assert x<t<y
    ft=ratio(t,proc)
    assert ft<Q('1.00012787')
    n,l=cover(x,t,fx,ft,proc)
    k,h=cover(t,y,ft,fy,proc)
    return n+k,max(l,h)

def check():
    assert spectral(a,b,1)==60
    print('positive leading minors 60')
    m,d=moments()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'sum'
        run(['g++','-std=c++17','-O2','sum.cpp','-o',exe],check=True)
        with Popen([exe],stdin=PIPE,stdout=PIPE,text=True) as proc:
            try:
                print(ceil(exponential(D//512)[1]*E,D),file=proc.stdin)
                x=D>>24
                n,B=cover(x,D,ratio(x,proc),ratio(D,proc),proc)
            finally:
                proc.stdin.close()
            assert proc.wait()==0
    print('intervals',n)
    m=Q(int(m*10**12),10**12)
    d=Q(ceil(d.numerator*10**12, d.denominator),10**12)
    B=Q(ceil(B.numerator*10**12, B.denominator),10**12)
    if '--check' in sys.argv:
        assert (n,m,d,B)==(392,Q('.946219353818'),Q('1.999999989910'),Q('1.000126941731'))
    print('scaled by 10^12: mean >=',int(m*10**12),'norm2 <=',int(d*10**12),'ratio <=',int(B*10**12))
    assert 0<d/2<=B and B>Q('.981') and m>0 and m*m/B>=L
    assert Q('1.11672')<1/U<1/L<Q('1.11705')
    print('1.11672 < A* < 1.11705')

if __name__=='__main__':
    if sys.argv[1:] not in ([],['--check']):
        sys.exit('usage: python3 check.py [--check]')
    check()
