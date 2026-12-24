"""Verify exact least recurrence orders and forced leading polynomials across dimensions d = 1..8.

Checks the even-dimension and odd-dimension theorems on step lists (1,1,2,3), (1,2,2,3), (1,1,1), (1,2,3):
1. Computes exact moments M_n = E|X|^{2n} modulo P = 2^61 - 1.
2. Certifies no recurrence of order < r_pred with coefficient degree <= DMAX (full column rank mod P).
3. Finds a minimal-order recurrence at order r = r_pred and checks that its leading polynomial p(x)
   matches the exact forced polynomial P_*(x) (with multiplicities for even d; simple roots for odd d)
   up to a nonzero scalar modulo P.
Replay: python3 -I verify_orders.py
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

P = (1 << 61) - 1
N0 = 4


def inv(x):
    return pow(x, P - 2, P)


def moments_modp(steps, d, N):
    """M_n = E|X|^{2n} = 4^n n! (d/2)_n [t^{2n}] prod psi_d(a_k t), mod P."""
    half = inv(2)
    w = [1]
    for n in range(1, N):
        w.append(w[-1] * (4 * n % P) % P * ((d + 2 * n - 2) * half % P) % P)
    iw = [inv(x) for x in w]
    f = [1] + [0] * (N - 1)
    for a in steps:
        a2 = a * a % P
        g = [iw[n] * pow(a2, n, P) % P for n in range(N)]
        f = [sum(f[i] * g[n - i] for i in range(n + 1)) % P for n in range(N)]
    return [f[n] * w[n] % P for n in range(N)]


def one_step_odd(d):
    """Return A(t) as {power: Fraction} with psi_d(t) = e^t A(t) + e^{-t} A(-t) for odd d."""
    A = {0: Q(1, 2)}
    k = 1
    while k < d:
        B = defaultdict(Q)
        for p, c in A.items():
            B[p - 1] += Q(k) * c
            B[p - 2] += Q(k) * p * c
        A = {p: c for p, c in B.items() if c}
        k += 2
    return A


def mul_laurent(x, y):
    z = defaultdict(Q)
    for p, c in x.items():
        for q, e in y.items():
            z[p + q] += c * e
    return z


def forced_roots_with_mult(steps, d):
    """Return list of (s^2, multiplicity) for the forced factor of the leading polynomial p(x)."""
    if d % 2 == 0:
        g = Counter(steps)
        mults = Counter()
        for js in product(*[range(m + 1) for m in g.values()]):
            s = sum(l * (m - 2 * j) for (l, m), j in zip(g.items(), js))
            if s > 0:
                mults[s] += 1
        return sorted((s * s, mult) for s, mult in mults.items())
    A = one_step_odd(d)
    out = defaultdict(lambda: defaultdict(Q))
    for eps in product((1, -1), repeat=len(steps)):
        s = sum(e * l for e, l in zip(eps, steps))
        if s <= 0:
            continue
        term = {0: Q(1)}
        for e, l in zip(eps, steps):
            term = mul_laurent(term, {p: c * Q(e * l) ** p for p, c in A.items()})
        for p, c in term.items():
            out[s][p] += c
    roots = [s for s, r in out.items() if any(v != 0 for v in r.values())]
    return sorted((s * s, 1) for s in roots)


def poly_from_roots(roots_mult):
    """Expand prod (x - r)^m mod P, returning coefficients [c_0, c_1, ..., c_deg]."""
    poly = [1]
    for r, mult in roots_mult:
        r_mod = r % P
        for _ in range(mult):
            nxt = [0] * (len(poly) + 1)
            for i, c in enumerate(poly):
                nxt[i] = (nxt[i] - c * r_mod) % P
                nxt[i + 1] = (nxt[i + 1] + c) % P
            poly = nxt
    return poly


def find_kernel_vector(m, r, D, extra=15):
    """Find a nonzero vector in the nullspace of sum_{j=0}^r P_j(n) M_{n+j} = 0, deg P_j <= D, mod P.

    Returns None if full column rank (no solution), else one nonzero kernel vector.
    """
    cols = (r + 1) * (D + 1)
    rows = cols + extra
    piv = {}
    for n in range(N0, N0 + rows):
        v = [pow(n, k, P) * m[n + j] % P for j in range(r + 1) for k in range(D + 1)]
        for c in range(cols):
            if v[c]:
                if c in piv:
                    q = v[c]
                    b = piv[c]
                    v = [(x - q * y) % P for x, y in zip(v, b)]
                else:
                    q = inv(v[c])
                    piv[c] = [x * q % P for x in v]
                    break
    if len(piv) == cols:
        return None
    # Back-substitute using the first free column
    free_col = next(c for c in range(cols) if c not in piv)
    sol = [0] * cols
    sol[free_col] = 1
    for c in sorted(piv.keys(), reverse=True):
        row = piv[c]
        s = sum(row[k] * sol[k] for k in range(c + 1, cols)) % P
        sol[c] = (-s) % P
    return sol


def main():
    DMAX = 14
    cases = [(1, 1, 2, 3), (1, 2, 2, 3), (1, 1, 1), (1, 2, 3)]
    total = 0
    for steps in cases:
        for d in range(1, 9):
            roots_mult = forced_roots_with_mult(steps, d)
            r_pred = sum(mult for _, mult in roots_mult)
            expected_p = poly_from_roots(roots_mult)
            N = N0 + (r_pred + 1) * (DMAX + 1) + r_pred + 25
            m = moments_modp(steps, d, N)
            # Certify no shorter recurrence up to degree DMAX
            for r in range(1, r_pred):
                assert find_kernel_vector(m, r, DMAX) is None, (
                    f"Unexpected recurrence for {steps} d={d} at order {r} < {r_pred}"
                )
            # Find least degree D at order r_pred
            sol = None
            D_found = None
            for D in range(DMAX + 1):
                sol = find_kernel_vector(m, r_pred, D)
                if sol is not None:
                    D_found = D
                    break
            assert sol is not None, f"No recurrence found for {steps} d={d} at order {r_pred}, D<={DMAX}"
            # Extract leading polynomial p(x) = sum_{j=0}^{r_pred} ([n^D] P_j(n)) x^j
            lead = [sol[j * (D_found + 1) + D_found] for j in range(r_pred + 1)]
            assert lead[-1] != 0, f"Leading term of p(x) vanished for {steps} d={d}"
            scale = inv(lead[-1])
            lead_monic = [c * scale % P for c in lead]
            assert lead_monic == expected_p, (
                f"Leading polynomial mismatch for {steps} d={d}: got {lead_monic}, expected {expected_p}"
            )
            total += 1
            print(
                f"steps={steps} d={d}: order={r_pred} (certified >={r_pred} for D<={DMAX}), "
                f"least_deg={D_found}, leading_poly=P_* OK",
                flush=True,
            )
    print(f"ALL {total} CASES VERIFIED (orders and exact forced leading polynomials match)")


if __name__ == "__main__":
    main()
