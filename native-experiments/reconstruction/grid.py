"""Finite-grid LP for an independent numerical check. SciPy 1.15.3, NumPy 2.2.6."""
from pathlib import Path
from time import perf_counter_ns
import csv
import numpy as np
from scipy import sparse as sp
from scipy.stats import binom
from scipy.optimize import linprog


def solve(m, h):
    n, k = m + 1, h + 1
    p = binom.pmf(np.arange(n), m, np.linspace(0., 1., k)[:, None])
    # x = (count distribution, worst TV, nonnegative positive parts).
    eye = sp.eye(n, format="csr")
    left = sp.kron(np.ones((k, 1)), -eye)
    sums = sp.kron(sp.eye(k), np.ones((1, n)))
    inequalities = sp.bmat([[left, None, -sp.eye(n*k)],
                            [None, sp.csr_matrix(-np.ones((k, 1))), sums]], format="csr")
    objective = np.zeros(n+1+n*k)
    objective[n] = 1
    eq = np.zeros_like(objective)
    eq[:n] = 1
    result = linprog(objective, inequalities, np.r_[-p.ravel(), np.zeros(k)],
                     eq[None,:], [1.], method="highs")
    assert result.success, result.message
    x = result.x[:n]
    error = np.max(np.sum(abs(p-x), axis=1))/2
    assert abs(error-result.fun)<1e-6
    return float(error)


if __name__ == "__main__":
    rows = csv.DictReader(Path(__file__).with_name("result.csv").open())
    results = {int(r["trials"]):r for r in rows}
    solve(3, 16)
    print("trials,intervals,round,ns,grid_tv")
    for m,h in [(3,64),(32,128),(128,128)]:
        for rep in range(3):
            t = perf_counter_ns()
            value = solve(m,h)
            ns = perf_counter_ns()-t
            lo, hi = (int(results[m][k+"_units"])/2**52 for k in ("lower","upper"))
            assert value<=hi+1e-6 and value+m*(m-1)/(4*h*h)>=lo-1e-6
            print(m,h,rep,ns,value,sep=",",flush=True)
