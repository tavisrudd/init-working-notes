"""Independent cut matrix and binary MILP from the recorded link lists."""
import csv
from pathlib import Path
from time import perf_counter_ns
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def solve(r):
    n,m,k = map(int,(r["vertices"],r["links"],r["losses"]))
    a,b,cost=np.array([list(map(int,e.split("-"))) for e in r["edges"].split()]).T
    assert len(cost)==m
    start=perf_counter_ns()
    # Fix vertex zero on the outside of every cut, the opposite
    # endpoint convention to the native implementation.
    bits=np.arange(2,2**n,2)[:,None]
    cuts=(((bits>>a)^(bits>>b))&1).astype(float)
    bound=LinearConstraint(cuts,1+k,np.inf)
    result=milp(cost,integrality=np.ones(m),bounds=Bounds(0,1),
                constraints=bound,options={"mip_rel_gap":0.})
    elapsed=perf_counter_ns()-start
    assert result.success and result.mip_gap==0.
    x=np.rint(result.x)
    assert np.min(cuts@x)>=1+k and cost@x==int(r["optimum"])
    selected=(int(r["mask"])>>np.arange(m))&1
    assert np.min(cuts@selected)>=1+k and cost@selected==cost@x
    return elapsed


rows=list(csv.DictReader(Path(__file__).with_name("result.csv").open()))
solve(rows[0])
print("links,losses,seed,round,ns")
for rep in range(3):
    for row in (rows if rep%2==0 else reversed(rows)):
        print(row["links"],row["losses"],row["seed"],rep,solve(row),sep=",",flush=True)
