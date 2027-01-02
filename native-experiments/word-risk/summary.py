"""Summarize exact decisions, explicit work and fitted timing slopes."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
from statistics import median,linear_regression
from math import log2

root=Path(__file__).parent
data=defaultdict(list)
for row in DictReader((root/"time.csv").open()):
    _,case,n=row["case"].split("-")
    data[int(case),row["method"],int(n)].append(int(row["ns"])/1e6)
prev=[1.]*3
for row in DictReader((root/"result.csv").open()):
    case,n,x,y=(int(row[key]) for key in ["case","n","numerator","denominator"])
    assert x/y<=prev[case] and y==4*8**n
    prev[case]=x/y
    if case==2 and n in (28,29):
        assert (10*x<=y)==(n==29)
    if n>=28:
        print(case,n,f"{x/y:.8f}",f"{100*int(row['explicit'])/2**n:.4f}%")
for case in range(3):
    ns=[20,24,28,32]
    logs=[log2(median(data[case,"boxes",n])) for n in ns]
    slope,intercept=linear_regression(ns,logs)
    print(case,"factor per symbol",round(2**slope,3),"base-2 slope",round(slope,3))
