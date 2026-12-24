"""Hexagonal lattice: is the uniform law on a shrunken Voronoi cell the best iid shift law? Floating point, FFT on an N x N torus grid.
J(mu) = (E|X|^2 + M2)/n + (1-1/n)(|EX|^2 + E G(X-X')). For centred mu, the derivative of J towards a law nu is
int D d(nu) - int D d(mu), with D(x) = |x|^2/n + 2(1-1/n)(G*mu)(x). Optimality needs D constant on the support of mu.
For the best t, prints J at uniform(tV), the spread of D on tV, and J after mixing in a little mass where D is least; J is evaluated afresh.
Run: uv run --no-project --with numpy==2.5.5 python hexagon.py"""
import numpy as np
A = np.array([[1, 0], [.5, 3**.5/2]])        # rows: basis, minimal vectors of length 1
V6 = np.array([A[0], A[1], A[1]-A[0]])
def run(N, ns):
    g = (np.arange(N) - N//2)/N
    a, b = np.meshgrid(g, g, indexing="ij"); P = a[..., None]*A[0] + b[..., None]*A[1]
    best = None
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            q = P - i*A[0] - j*A[1]; d = (q**2).sum(-1)
            if best is None: best, X = d, q.copy()
            else: m = d < best - 1e-12; best = np.where(m, d, best); X[m] = q[m]
    M2 = best.mean()                         # X = representative in the Voronoi cell, e = -X
    fe = [np.fft.fft2(X[..., i]) for i in (0, 1)]
    Gh = sum(abs(f)**2 for f in fe)/N**2; Gh[0, 0] = 0
    hgt = np.abs(X @ V6.T).max(-1)*2         # gauge of the cell, 1 on the boundary
    def conv(m): return np.real(np.fft.ifft2(np.fft.fft2(m)*Gh))
    def J(m, n):
        mean = (m[..., None]*X).sum((0, 1))
        return ((m*best).sum()+M2)/n + (1-1/n)*((mean**2).sum() + (m*conv(m)).sum())
    def unif(t):
        w = np.clip((t-hgt)*N/2+.5, 0, 1); return w/w.sum()
    for n in ns:
        ts = np.linspace(.3, 1, 141); t = ts[np.argmin([J(unif(t), n) for t in ts])]
        m = unif(t); D = best/n + 2*(1-1/n)*conv(m); ins = hgt < t-4/N; av = (m*D).sum()
        # competitor: move mass towards places where D is low, away from where it is high, keeping the hexagonal symmetry
        cand = m*np.where(ins, 1-(D-av)/np.abs(D-av)[ins].max(), 1); cand /= cand.sum()
        js = [(J((1-s)*m+s*cand, n), s) for s in (.05, .1, .2, .4, .7, 1)]; j, s = min(js)
        print(f"N={N} n={n} M2={M2:.6f} (5/36={5/36:.6f}) best t={t:.3f} J={J(m,n):.7f} 2*M2/n={2*M2/n:.7f} spread of D on tV={np.ptp(D[ins]):.2e} competitor J={j:.7f} (gain {J(m,n)-j:.2e})")
for N in (240, 480, 960): run(N, (2, 3, 5, 10))
