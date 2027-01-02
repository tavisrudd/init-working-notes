"""Independent NumPy and SciPy control for prepared binary-observation filtering."""
from csv import DictReader
from math import log
from pathlib import Path
from struct import pack, unpack
from time import perf_counter_ns
import numpy as np
from scipy.sparse import csr_matrix


def model(g, w, sparse):
    p = np.zeros((g,w,g,w), dtype=np.int64)
    i = np.arange(w)
    for a in range(g):
        for b in range(g):
            if a==b or (sparse and abs(a-b) not in (1,g-1)):
                continue
            m = 131072 if sparse else 131072//g*(1+(17*a+23*b+a*b)%5)
            mix = 0 if sparse else m//(2*w)
            rest = m-w*mix
            p[a,:,b,:] = mix
            p[a,i,b,(5*i+3*b+a)%w] += rest//2
            p[a,i,b,(i+3*a+b+1)%w] += (rest+1)//2
        extra = 2**20-p[a,0].sum()
        p[a,i,a,i] = 3*extra//4
        p[a,i,a,(i+1)%w] += extra-3*extra//4
    block = p.sum(axis=3)
    assert np.all(block==block[:,:1,:]) and np.all(block.sum(axis=2)==2**20)
    return p.reshape(g*w,g*w),block[:,0,:]


def prepare(p, width, sparse, start):
    x = start.reshape(len(p),-1).sum(axis=1)
    prob = (16+(np.arange(len(p))//width*113+7)%225)/256
    transition = np.ascontiguousarray(p.T/2**20)
    if sparse:
        mat = csr_matrix(transition)
    y = np.empty_like(x)
    emit = (1-prob,prob)

    def evaluate(bits):
        alpha, temp = x.copy(), y
        ll = 0.
        for bit in bits:
            if sparse:
                temp = mat @ alpha
            else:
                np.matmul(transition,alpha,out=temp)
            temp *= emit[bit]
            s = temp.sum()
            ll += log(s)
            temp /= s
            alpha, temp = temp, alpha
        return ll
    return evaluate


def trial(g,w,sparse,count,checks):
    key = f'ready-{"csr" if sparse else "dense"}-{g*w}-{g}-{count}'
    full, small = model(g,w,sparse)
    start = 1+(np.arange(g*w)*73+51)%179
    start = start/start.sum()
    methods = [prepare(full,w,sparse,start),prepare(small,1,sparse,start)]
    x,bits = 18975633113467,[]
    for _ in range(count):
        x = (6364136223846793005*x+1)%(2**64)
        bits.append(x>>63)
    for i,fn in enumerate(methods):
        assert abs(fn(bits)-checks[key,("full","reduced")[i]])<1e-7
    for r in range(8):
        for i in (r%2,1-r%2):
            now=perf_counter_ns()
            score=methods[i](bits)
            ns=perf_counter_ns()-now
            print(key,("full","reduced")[i],r,ns,score,sep=",")


if __name__=="__main__":
    with Path(__file__).with_name("time.csv").open() as stream:
        checks = {(r["case"],r["method"]):unpack("d",pack("Q",int(r["result"])))[0]
                  for r in DictReader(stream)}
    print("case,method,round,ns,loglik")
    for g,w,n in [(6,4,65536),(24,4,16384),(96,4,1024),(96,16,64)]:
        trial(g,w,False,n,checks)
        trial(g,w,True,16384,checks)
