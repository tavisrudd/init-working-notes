"""Simulation for the advice "count clusters with at least n^0.6 observations" in the section on reading the reported number.
No proof uses it.

Model fitted: Dirichlet process mixture of N(theta,1) on the line, base law uniform on [-8,8], concentration M with
a uniform prior on (0,MBAR].  Sampler: blocked Gibbs on the stick-breaking form truncated at T sticks (Ishwaran and
James): labels | weights, atoms; M | labels (sticks integrated out, on a grid); sticks | labels, M; atoms | labels.  Sticks are
handled through logarithms so that concentrations near 0 do not underflow.
For each data set the script prints posterior probabilities for the number of clusters with at least k observations,
k = 1, ceil(sqrt n), ceil(n^0.6), ceil(n^0.7), and whether the posterior mode of each count equals the true r.

usage: thresholds.py SCENARIO N SEED DATASETS SWEEPS [truth|split|one|prior]
SCENARIO: r1 = N(0,1); r2 = 1/2 N(-2,1)+1/2 N(2,1); r3 = .5 N(-4,1)+.3 N(0,1)+.2 N(4,1); r2small = .9 N(-2,1)+.1 N(3,1)
"prior" switches the likelihood off (validation: E N must equal the mean over M of sum_j M/(M+j-1)).
"""
import sys
import numpy as np
from scipy.special import gammaln

scen, n, seed, nds, sweeps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
init = sys.argv[6] if len(sys.argv) > 6 else 'truth'
prior_only = init == 'prior'
T, MBAR, HALF = 40, 2.0, 8.0
MG = (np.arange(1000) + 0.5) * (MBAR / 1000)
TRUTH = {"r1": ([1.0], [0.0]), "r2": ([.5, .5], [-2., 2.]), "r3": ([.5, .3, .2], [-4., 0., 4.]), "r2small": ([.9, .1], [-2., 3.])}
w0, z0 = TRUTH[scen]
r = len(w0)
ks = [1, int(np.ceil(np.sqrt(n))), int(np.ceil(n**0.6)), int(np.ceil(n**0.7))]
rng = np.random.default_rng([20261224, seed, n, sum(map(ord, scen))])


def run(x, lab):
    lab = lab.astype(np.int64)
    theta = rng.uniform(-HALF, HALF, T)
    M = 0.5
    hist = np.zeros((len(ks), 3 * T), dtype=np.int64)
    Msum = 0.0
    burn = sweeps // 5
    for it in range(sweeps):
        cnt = np.bincount(lab, minlength=T).astype(float)
        later = np.r_[np.cumsum(cnt[::-1])[::-1][1:], 0.0]
        # concentration given the labels, sticks integrated out (exact): the labels have probability
        # prod_{k<T} B(1+n_k, M+later_k)/B(1, M), so log p(M | labels) = sum_k [log M + lgamma(M+later_k)
        # - lgamma(1+n_k+M+later_k)] + const on the grid MG of (0, MBAR] (uniform prior).
        lpM = (np.log(MG)[:, None] + gammaln(MG[:, None] + later[None, :-1]) - gammaln(1.0 + cnt[None, :-1] + MG[:, None] + later[None, :-1])).sum(axis=1)
        pM = np.exp(lpM - lpM.max())
        M = MG[np.searchsorted(np.cumsum(pM), rng.random() * pM.sum())]
        a, b = 1.0 + cnt, M + later
        lga = np.log(rng.gamma(a))
        lgb = np.log(rng.gamma(b + 1.0)) + np.log(rng.random(T)) / b       # log of a Gamma(b) variable, safe for small b
        den = np.logaddexp(lga, lgb)
        logV, log1mV = lga - den, lgb - den
        logV[-1] = 0.0
        logw = logV + np.r_[0.0, np.cumsum(log1mV[:-1])]
        # atoms
        sx = np.bincount(lab, weights=x, minlength=T)
        occ = cnt > 0
        theta = rng.uniform(-HALF, HALF, T)
        if not prior_only:
            prop = sx[occ] / cnt[occ] + rng.standard_normal(occ.sum()) / np.sqrt(cnt[occ])
            theta[occ] = np.clip(prop, -HALF, HALF)
        # labels
        lp = logw[None, :] - (0.0 if prior_only else 0.5 * (x[:, None] - theta[None, :])**2)
        lp -= lp.max(axis=1, keepdims=True)
        cp = np.cumsum(np.exp(lp), axis=1)
        lab = (cp < (rng.random(n) * cp[:, -1])[:, None]).sum(axis=1)
        lab = np.minimum(lab, T - 1)
        if it >= burn:
            c = np.bincount(lab, minlength=T)
            for i, k in enumerate(ks):
                hist[i, (c >= k).sum()] += 1
            Msum += M
    return hist / hist.sum(axis=1, keepdims=True), Msum / (sweeps - burn)


print("# scenario %s r %d n %d seed %d datasets %d sweeps %d T %d MBAR %.1f thresholds %s start %s" % (
    scen, r, n, seed, nds, sweeps, T, MBAR, ks, init), flush=True)
for d in range(nds):
    comp = rng.choice(r, size=n, p=w0)
    x = np.array(z0)[comp] + rng.standard_normal(n)
    # start: 'truth' = the true grouping; 'split' = every true group cut at random into two halves (2r clusters);
    # 'one' = a single cluster.  Agreement between starts is the convergence check.
    lab0 = comp if init == "truth" else (comp + r * rng.integers(0, 2, n) if init == "split" else np.zeros(n, dtype=np.int64))
    P, Mmean = run(x, lab0)
    out = []
    for i, k in enumerate(ks):
        p = P[i]
        out.append("k=%d eq %.3f below %.3f above %.3f mode %d mean %.2f" % (k, p[r], p[:r].sum(), p[r + 1:].sum(), p.argmax(), p @ np.arange(len(p))))
    print("set %d sizes %s Mmean %.3f | " % (d, np.bincount(comp, minlength=r).tolist(), Mmean) + " | ".join(out), flush=True)
