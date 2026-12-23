"""n = 10: certified lower bound for sqrt(n) h/k_* from the Taylor series of p, then the monodromy loop.

p(q) = V(k)/k at q = -k^2 satisfies 2q p' = p b, (2q d/dq + n) b = q p (1+b) - n b^2, p(0)=1, b(0)=0.
Tail test (arXiv:2612.03954, eq. origin-test): with P, B >= partial absolute sums at radius rho through
degree N and X = 2P, Z = 2B, if XZ/(2N+2) <= P and (rho X(1+Z) + n Z^2)/(n+2N+2) <= B then the full
absolute sums are <= X, Z, and the tail at |q| <= rho is <= P(|q|/rho)^(N+1).
h >= r + T - T^2/(2r), T = (n+1)/(r p(r^2)) (same source, eq. height-enclosure), and k_* < k as soon as k^2 p(-k^2) > n.
Replay: uv run --with python-flint --with numpy --with scipy python dimension_ten.py
"""
from flint import acb, arb, ctx

import loop_certificate as L


def series(n, N):
    p, b = [arb(1)], [arb(0)]
    for j in range(1, N + 1):
        s = sum((b[i] * b[j - i] for i in range(1, j)), arb(0))
        b.append(((2 * j - 1) * p[j - 1] - n * s) / (n + 2 * j))
        p.append(sum((b[i] * p[j - i] for i in range(1, j + 1)), arb(0)) / (2 * j))
    return p, b


def tube_bounds(n, N, r, k):
    """n arb; r, k decimal strings.  Returns lower bounds (h, sqrt(n)h/k) and proves k_* < k."""
    p, b = series(n, N)
    r, k = arb(r), arb(k)
    rho = (r * arb("1.004")) ** 2
    def horner(c, x):
        s = arb(0)
        for y in reversed(c):
            s = s * x + y
        return s
    P, B = horner([abs(c) for c in p], rho), horner([abs(c) for c in b], rho)
    X, Z = 2 * P, 2 * B
    assert X * Z / (2 * N + 2) <= P and (rho * X * (1 + Z) + n * Z * Z) / (n + 2 * N + 2) <= B, "tail test"
    def pval(q):
        t = P * (abs(q) / rho) ** (N + 1)
        return horner(p, q) + arb(0, 1) * t
    T = (n + 1) / (r * pval(r * r))
    h = r + T - T * T / (2 * r)
    hu = r + T
    assert k < r and k * k * pval(-k * k) > n, "k_* < k"
    return h, hu, n.sqrt() * h / k


if __name__ == "__main__":
    ctx.prec = 400
    h, hu, top = tube_bounds(arb(10), 2500, "4.6", "4.0601")
    print("h_10 in [%s, %s]; sqrt(10) h/k_* >= %s" % (h.str(12), hu.str(12), top.str(10)))
    ctx.prec = 80
    e = 10 ** -0.5
    ok, z, t, mm, mono, cnt = L.certify(e, 1e-15, 1.04 + 3.67j, float(top.lower()) * (1 - 1e-14))
    print("zero (uncertified) t = %s, loop top %.6f, mu [%.6f,%.6f], difference %s, steps %d" % (z, t, *mm, L.box(mono), cnt))
    print("CERTIFIED n = 10" if ok else "FAILED")
