"""First-order test, in the concentration M, of the theorem on hidden clusters by type.

Model.  Truth: one component N(0,1) (r = 1).  Dirichlet process with base law: mean uniform on [-3,3], type "narrow"
(variance 1) or "wide" (variance rho).  As M -> 0,
    Pr(N=2 | X) / Pr(N=1 | X) = M * (gamma_narrow * J_narrow + gamma_wide * J_wide) * (1 + o(1)),
where (exact identity from the Chinese-restaurant partition law, sum over two-block partitions written as an integral
over a weight a, int_0^1 a^(k-1) (1-a)^(n-k-1) da = (k-1)!(n-k-1)!/(n-1)!)
    J_wide(theta) = int_0^{1/2} da/(a(1-a)) E_t[ prod_i (1-a+a q_theta(x_i)/f_t(x_i)) - (1-a)^n ],  t ~ N(xbar, 1/n),
    J_wide        = average of J_wide(theta) over theta uniform on [-3,3],
    J_narrow      = int_0^{1/2} da/(a(1-a)) int du/sqrt(2 pi) int ddelta/6 [ prod_i mix(x_i) - (1-a)^n e^{-n s1^2/2} ],
with mix the density ratio of (1-a)N(t1,1)+aN(t2,1) to N(xbar,1), t1 = xbar+u/sqrt(n)-a*delta, t2 = t1+delta,
s1 = t1-xbar, and both means restricted to [-3,3].  (The part a>1/2 of the wide integral and the truncation of t to
[-3,3] are exponentially small and are left out.)
The theorem predicts J_narrow = (1/2) log n + O(1) and J_wide = log n / max(2, rho) + o(log n).

Data.  A lattice normal: x on the lattice dx*Z with Pr(x_k) proportional to exp(-x_k^2/2).  This is a location family on
the lattice up to errors exp(-2 pi^2/dx^2), so the lattice model is an exact experiment of the same kind, and its cost
does not grow with n.  Cell counts are independent Poisson (normal approximation above mean 1e9), so the sample size is
Poisson with mean n; the realised size is used in all formulas.

usage: one_surplus_cluster.py MODE SEED DATASETS RHO LOG10N [LOG10N ...]     MODE = wide | narrow
output: one line per data set and n, then the median, the mean and a robust standard error of the median.
"""
import sys
import numpy as np

mode, seed, nds, rho = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
logns = [float(s) for s in sys.argv[5:]]
DX = 0.02
xs = np.arange(-800, 801) * DX            # lattice on [-16,16]
pk = np.exp(-xs**2 / 2)
pk /= pk.sum()
gh_z, gh_w = np.polynomial.hermite_e.hermegauss(9)
gh_w = gh_w / gh_w.sum()
thetas = np.linspace(-3, 3, 13)
th_w = np.r_[0.5, np.ones(11), 0.5] / 12


def sample(rng, n):
    lam = n * pk
    c = np.where(lam < 1e9, rng.poisson(np.minimum(lam, 1e9)), np.rint(lam + np.sqrt(lam) * rng.standard_normal(lam.size)))
    keep = c > 0
    return xs[keep], c[keep].astype(float)


def j_wide(x, c):
    """J_wide(theta) for each theta of the grid."""
    n = c.sum()
    xbar = (c @ x) / n
    ell = np.arange(-np.log(n) - 9.0, np.log(0.5), 0.2)
    a = np.exp(ell)
    ap = a / (1 - a)
    out = np.zeros(len(thetas))
    for it, th in enumerate(thetas):
        acc = np.zeros(len(a))
        for z, w in zip(gh_z, gh_w):
            t = xbar + z / np.sqrt(n)
            logR = -(x - th)**2 / (2 * rho) - 0.5 * np.log(rho) + (x - t)**2 / 2
            s = np.log1p(ap[:, None] * np.exp(logR)[None, :]) @ c          # sum_i log(1 + a' R_i)  >= 0
            base = n * np.log1p(-a)
            acc += w * (np.exp(np.minimum(base + s, 700.0)) - np.exp(base))
        out[it] = np.sum(acc / (1 - a)) * 0.2
    return out


def j_narrow(x, c, lin_step=0.1, log_step=0.25, ell_step=0.25, nu=17):
    """Nodes in delta: geometric from dmin = 0.02 n^(-1/4) to 0.1, then equally spaced up to 6, both signs;
    trapezoid rule on these nodes.  Halving every grid changes J by less than 0.01."""
    n = c.sum()
    xbar = (c @ x) / n
    y = x - xbar
    ell = np.arange(-np.log(n) - 9.0, np.log(0.5), ell_step)
    us = np.linspace(-5.0, 5.0, nu)
    du = us[1] - us[0]
    dmin = 0.02 * n**-0.25
    k = int(np.ceil(np.log(0.1 / dmin) / log_step)) + 1
    dpos = np.r_[np.exp(np.linspace(np.log(dmin), np.log(0.1), k)), np.arange(0.1 + lin_step, 6.0 + 1e-9, lin_step)]
    wpos = np.zeros(len(dpos))
    wpos[:-1] += np.diff(dpos) / 2
    wpos[1:] += np.diff(dpos) / 2                                          # trapezoid weights on [dmin, 6]
    delta = np.r_[-dpos[::-1], dpos]
    dwt = np.r_[wpos[::-1], wpos]
    tot = 0.0
    for l in ell:
        a = np.exp(l)
        inner = 0.0
        for u in us:
            s1 = u / np.sqrt(n) - a * delta
            s2 = s1 + delta
            ok = (np.abs(xbar + s1) <= 3) & (np.abs(xbar + s2) <= 3)
            E1 = y[None, :] * s1[:, None] - s1[:, None]**2 / 2
            E2 = y[None, :] * s2[:, None] - s2[:, None]**2 / 2
            # log((1-a)e^E1 + a e^E2) without cancellation, which matters from n = 1e15 on
            S = np.log1p((1 - a) * np.expm1(np.minimum(E1, 700.0)) + a * np.expm1(np.minimum(E2, 700.0))) @ c
            one = n * np.log1p(-a) - n * s1**2 / 2
            val = (np.exp(np.minimum(S, 700.0)) - np.exp(one)) * ok
            centre = np.exp(-u**2 / 2) * (1 - np.exp(n * np.log1p(-a)))    # |delta| < dmin: the merged state
            inner += du / np.sqrt(2 * np.pi) * (val @ dwt + 2 * dmin * centre) / 6
        tot += inner / (1 - a) * ell_step
    return tot


print("# mode %s seed %d datasets %d rho %.2f dx %.3f" % (mode, seed, nds, rho, DX), flush=True)
for ln in logns:
    n0 = 10.0**ln
    rng = np.random.default_rng([20261223, seed, int(round(ln * 10)), int(round(rho * 100)), 0 if mode == "wide" else 1])
    vals, per_theta = [], []
    for d in range(nds):
        x, c = sample(rng, n0)
        if mode == "wide":
            jt = j_wide(x, c)
            per_theta.append(jt)
            vals.append(float(th_w @ jt))
        else:
            vals.append(float(j_narrow(x, c)))
        print("data log10n %.1f set %d J %.4f" % (ln, d, vals[-1]), flush=True)
    v = np.array(vals)
    se = 1.2533 * (np.quantile(v, 0.75) - np.quantile(v, 0.25)) / 1.349 / np.sqrt(nds)
    print("SUMMARY mode %s rho %.2f seed %d log10n %.1f datasets %d median %.4f mean %.4f se_median %.4f" % (
        mode, rho, seed, ln, nds, np.median(v), v.mean(), se), flush=True)
    if mode == "wide":
        pt = np.median(np.array(per_theta), axis=0)
        print("THETA mode wide rho %.2f seed %d log10n %.1f " % (rho, seed, ln) + " ".join("%.3f" % t for t in pt), flush=True)
