"""Pilots with a random-walk or Metropolis-adjusted Langevin kernel on the continuous circle, with fixed seeds.

Models: A is K = sin(x)^2 with density 1. B<eta> is K = N sin(x/2)^8 cos(x/2)^2 exp(3 cos x) with max K = 1 and
  density exp(-eta cos x). C is K = sin(x)^2 sin(y)^2 on the 2-torus.
Kernels, both reversible for mu_t:
  mala : Metropolis-adjusted Langevin, step h = 0.3/(1+t), tau/h steps per level;
  rwm  : random-walk Metropolis, proposal scales 0.3 * 2^(-i) down to (1+t)^(-1/2)/4, `tau` sweeps per level.
         A local surrogate, not the kernel of the theorems.
Start: exact draws from mu_{n0} by rejection. Ladder: n_j = n0 (n/n0)^(j/J), J = ceil(c L^2), L = log(n/n0).
Z(t) by quadrature. Output: mean and second moment of Wbar_J, and pilots of q groups of N0 runs. A pilot fails if at a
recorded level (index a multiple of `sub`, or J) the median of the group means of Wbar_j leaves [1/2, 3/2].
usage: MODEL KERNEL n0 n c tau NRUNS SEED N0 q sub
"""
import sys, numpy as np

def make(model):
    if model == 'A':
        K = lambda x: np.sin(x)**2
        dK = lambda x: np.sin(2*x)
        lr = lambda x: np.zeros_like(x); dlr = lambda x: np.zeros_like(x)
        return 1, K, dK, lr, dlr
    if model.startswith('B'):
        eta = float(model[1:]); p, kap = 8, 3.0
        g = 2*np.pi*np.arange(1 << 16)/(1 << 16)
        N = (np.sin(g/2)**p*np.cos(g/2)**2*np.exp(kap*np.cos(g))).max()
        def K(x):
            return np.sin(x/2)**p*np.cos(x/2)**2*np.exp(kap*np.cos(x))/N
        def dK(x):
            s, c, e = np.sin(x/2), np.cos(x/2), np.exp(kap*np.cos(x))
            return ((p/2)*s**(p-1)*c**3 - s**(p+1)*c - kap*np.sin(x)*s**p*c**2)*e/N
        lr = lambda x: -eta*np.cos(x); dlr = lambda x: eta*np.sin(x)
        return 1, K, dK, lr, dlr
    if model == 'C':
        K = lambda x: np.sin(x[0])**2*np.sin(x[1])**2
        dK = lambda x: np.stack([np.sin(2*x[0])*np.sin(x[1])**2, np.sin(x[0])**2*np.sin(2*x[1])])
        lr = lambda x: np.zeros(x.shape[1:]); dlr = lambda x: np.zeros_like(x)
        return 2, K, dK, lr, dlr
    raise SystemExit('model?')

def logZ_fun(model, dim, K, lr):
    if dim == 1:
        g = 2*np.pi*(np.arange(1 << 20) + 0.5)/(1 << 20)
        Kg, lg = K(g), lr(g)
    else:
        g1 = 2*np.pi*(np.arange(4096) + 0.5)/4096
        Kg = np.outer(np.sin(g1)**2, np.sin(g1)**2).ravel(); lg = np.zeros_like(Kg)
    def logZ(t):
        a = lg - t*Kg; m = a.max(); return m + np.log(np.exp(a - m).mean())
    return logZ

def main():
    model, kern = sys.argv[1], sys.argv[2]
    n0, n, c, tau = map(float, sys.argv[3:7])
    NR, seed, N0, q, sub = map(int, sys.argv[7:12])
    rng = np.random.default_rng(seed)
    dim, K, dK, lr, dlr = make(model)
    logZ = logZ_fun(model, dim, K, lr)
    L = np.log(n/n0); J = int(np.ceil(c*L*L)); lev = n0*(n/n0)**(np.arange(J+1)/J)
    # exact start by rejection
    shape = (NR,) if dim == 1 else (2, NR)
    x = rng.uniform(0, 2*np.pi, shape); todo = np.ones(NR, bool)
    g = 2*np.pi*np.arange(4096)/4096
    lrmax = lr(g).max() if dim == 1 else 0.0
    while todo.any():
        k = todo.sum()
        y = rng.uniform(0, 2*np.pi, (k,) if dim == 1 else (2, k))
        acc = np.log(rng.uniform(size=k)) < lr(y) - lrmax - n0*K(y)
        idx = np.flatnonzero(todo)[acc]
        x[..., idx] = y[..., acc]; todo[idx] = False
    logW = np.zeros(NR); rec = {}
    acc_tot = 0.0; acc_cnt = 0
    for j in range(J):
        a, b = lev[j], lev[j+1]
        logW += logZ(a) - logZ(b) - (b - a)*K(x)
        U = lambda z: b*K(z) - lr(z)
        gU = lambda z: b*dK(z) - dlr(z)
        if kern == 'mala':
            h = 0.3/(1 + b); ns = max(int(round(tau/h)), 1)
            Ux, gx = U(x), gU(x)
            for _ in range(ns):
                y = x - h*gx + np.sqrt(2*h)*rng.standard_normal(x.shape)
                Uy, gy = U(y), gU(y)
                d1 = (y - x + h*gx)**2; d2 = (x - y + h*gy)**2
                if dim == 2: d1 = d1.sum(0); d2 = d2.sum(0)
                ok = np.log(rng.uniform(size=NR)) < Ux - Uy + (d1 - d2)/(4*h)
                x = np.where(ok, y, x); Ux = np.where(ok, Uy, Ux); gx = np.where(ok, gy, gx)
                acc_tot += ok.mean(); acc_cnt += 1
        else:
            smin = (1 + b)**-0.5/4; scales = []
            s = 0.3
            while s > smin: scales.append(s); s /= 2
            scales.append(smin)
            Ux = U(x)
            for _ in range(int(tau)):
                for s in scales:
                    y = x + s*rng.standard_normal(x.shape)
                    Uy = U(y)
                    ok = np.log(rng.uniform(size=NR)) < Ux - Uy
                    x = np.where(ok, y, x); Ux = np.where(ok, Uy, Ux)
                    acc_tot += ok.mean(); acc_cnt += 1
        if (j+1) % sub == 0 or j+1 == J:
            rec[j+1] = np.exp(logW)
    W = np.exp(logW)
    print("model=%s kern=%s n0=%g n=%g c=%g tau=%g J=%d NR=%d seed=%d acc=%.2f" % (model, kern, n0, n, c, tau, J, NR, seed, acc_tot/max(acc_cnt, 1)))
    se = W.std()/np.sqrt(NR)
    print("  mean Wbar_J = %.4f +- %.4f   E Wbar_J^2 est = %.4f   ESS/N = %.4f   max share = %.4f" % (W.mean(), se, (W**2).mean(), W.sum()**2/(W**2).sum()/NR, W.max()/W.sum()))
    print("  max_j second moment over recorded levels = %.4f" % max((w**2).mean() for w in rec.values()))
    if dim == 1 and model.startswith('B'):
        xm = np.mod(x, 2*np.pi); Kg = K(g); h2 = len(g)//2
        x1 = g[np.argmax(Kg[:h2])]; x2 = g[h2 + np.argmax(Kg[h2:])]
        inT = (xm < x1) | (xm > x2)
        print("  runs ending in T: %.4f (unweighted), weighted share of T: %.4f" % (inT.mean(), (W*inT).sum()/W.sum()))
    npil = NR//(N0*q); fails = 0; worst = []
    for p_ in range(npil):
        sl = slice(p_*N0*q, (p_+1)*N0*q); bad = False; wr = 1.0
        for jj, w in rec.items():
            med = np.median(w[sl].reshape(q, N0).mean(1))
            if not (0.5 <= med <= 1.5): bad = True
            wr = min(wr, med) if med < 1 else wr
        fails += bad; worst.append(wr)
    if npil:
        print("  pilots: N0=%d q=%d levels=%d pilots=%d failed=%d  smallest median ratio seen=%.3f" % (N0, q, len(rec), npil, fails, min(worst)))

main()
