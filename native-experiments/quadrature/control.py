"""Compare gap/weight decisions against a feasibility LP on identical survivors."""
from pathlib import Path
from time import perf_counter_ns
import subprocess
import tempfile
import numpy as np
from scipy.optimize import linprog


def compare(line):
    degree,h,ratio,seed,decision,values=line.split(maxsplit=5)
    k=int(degree)
    data=np.fromstring(values,sep=" ")
    if decision=="weights":
        nodes,w=np.split(data,2)
    else:
        nodes=data
    start=perf_counter_ns()
    angles=np.outer(np.arange(1,k+1),nodes*(2*np.pi/2**52))
    a=np.vstack((np.ones(len(nodes)),np.cos(angles),np.sin(angles)))
    b=np.zeros(2*k+1)
    b[0]=1.
    # Minimize the maximum absolute nonconstant Fourier coefficient.
    # The slack makes the program feasible even on large holes.
    modes=np.vstack([a[1:],-a[1:]])
    lhs=np.column_stack([modes,-np.ones(4*k)])
    c=np.r_[np.zeros(len(nodes)),1.]
    result=linprog(c,A_ub=lhs,b_ub=np.zeros(4*k),
                   A_eq=np.r_[a[0],0.][None,:],b_eq=[1.],method="highs-ipm",
                   options={"primal_feasibility_tolerance":1e-9,
                            "dual_feasibility_tolerance":1e-9})
    backend="ipm"
    if not result.success:
        backend="ipm_retry_ds"
        result=linprog(c,A_ub=lhs,b_ub=np.zeros(4*k),
                       A_eq=np.r_[a[0],0.][None,:],b_eq=[1.],method="highs-ds",
                       options={"primal_feasibility_tolerance":1e-9,
                                "dual_feasibility_tolerance":1e-9})
    ns=perf_counter_ns()-start
    assert result.success, result.message
    assert result.x.min()>=-1e-8
    error=np.max(np.abs(a@result.x[:-1]-b))
    assert abs(error-result.fun)<1e-7
    feasible=error<=1e-8
    if decision=="weights":
        assert w.min()>0 and np.max(np.abs(a@w-b))<2e-10 and feasible
    elif decision=="hole":
        assert not feasible
    print(degree,h,ratio,seed,decision,int(feasible),ns,error,backend,sep=",",flush=True)


with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/"pairs"
    subprocess.run(["rustc","+1.100.0","-O","-Ctarget-cpu=native","--edition","2021",
                    Path(__file__).with_name("pair.rs"),"-o",exe],check=True)
    lines=subprocess.check_output([exe],text=True).splitlines()
    assert len(lines)==384
    linprog([1.],A_eq=[[1.]],b_eq=[1.],method="highs")
    print("degree,loss,scale_percent,seed,decision,lp_feasible,ns,residual,backend")
    for line in lines:
        compare(line)
