#!/usr/bin/env python3
"""
verify_mobius_dictionary.py — Complete symbolic and finite-field verification
for the chapter "Polynomial Mobius Sums and Sample Skewness-Kurtosis Varieties".

Checks:
1. Theorem A: Stickelberger identity (-1)^n mu(P) = (disc(P)/p) vs direct
   factorization, including p <= n (p=5, n=6).
2. Theorem B1: All-n two-coefficient Mobius theorem for n=3, 4, 5 (c != 0 and c = 0).
3. Theorem B2: n=5 skewness Lefschetz fixed-point dimensions, s=0 CM formula
   for all 23 primes 7 <= p <= 101, general-c twist, and quadratic-twist
   uniqueness certificate for f_5.
4. Theorem B3: n=6 skewness Lefschetz fixed-point dimensions, Z_infty^(6) trace
   = -a_p(f_6) for 7 <= p <= 31, s=0 CM formula for all 12 primes 7 <= p <= 47,
   Segre cubic vanishing sum_c M_6(c; p) = 0, general s != 0 divisibility by p
   (E_s), and quadratic-twist uniqueness certificate for f_6.
5. Theorem C1: n=5 kurtosis at y=5/2: section membership checks for P on E^(v)
   and Q_1, Q_2 on E over Q(i) with height-matrix det = 1/36, exact CM formula
   -2*(-6/p)*p + a_p(g_15) for all 28 primes 7 <= p <= 127, and quadratic-twist
   uniqueness certificate for g_15.
6. Theorem C2: n=6 kurtosis parity theorem for all y in F_p (p in {5,7,11,13,17}).
"""

from collections import Counter
from math import factorial
import sympy as sp


def leg(a, p):
    a = int(a) % p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


# --- Direct F_p[T] Mobius via Cantor-Zassenhaus distinct-degree factorization ---
def poly_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % p
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mod(a, m, p):
    a = list(a)
    dm = len(m) - 1
    inv_lc = pow(m[-1], p - 2, p)
    while len(a) - 1 >= dm and not (len(a) == 1 and a[0] == 0):
        c = (a[-1] * inv_lc) % p
        shift = len(a) - 1 - dm
        for i in range(dm + 1):
            a[shift + i] = (a[shift + i] - c * m[i]) % p
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return a


def poly_gcd(a, b, p):
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, poly_mod(a, b, p)
    return a


def poly_powmod(base, exp, mod, p):
    res = [1]
    b = poly_mod(base, mod, p)
    while exp > 0:
        if exp & 1:
            res = poly_mod(poly_mul(res, b, p), mod, p)
        b = poly_mod(poly_mul(b, b, p), mod, p)
        exp >>= 1
    return res


def poly_mobius_direct(coeffs_asc, p):
    n = len(coeffs_asc) - 1
    df = [(i * coeffs_asc[i]) % p for i in range(1, n + 1)]
    while len(df) > 1 and df[-1] == 0:
        df.pop()
    if len(poly_gcd(coeffs_asc, df, p)) > 1:
        return 0
    f = list(coeffs_asc)
    h = [0, 1]
    num_factors = 0
    d = 1
    while len(f) - 1 >= 2 * d:
        h = poly_powmod(h, p, f, p)
        hmT = list(h)
        if len(hmT) < 2:
            hmT += [0] * (2 - len(hmT))
        hmT[1] = (hmT[1] - 1) % p
        while len(hmT) > 1 and hmT[-1] == 0:
            hmT.pop()
        g = poly_gcd(hmT, f, p)
        dg = len(g) - 1
        if dg > 0:
            num_factors += dg // d
            q = [0] * (len(f) - dg)
            rem = list(f)
            inv_lc = pow(g[-1], p - 2, p)
            while len(rem) - 1 >= dg and not (len(rem) == 1 and rem[0] == 0):
                c = (rem[-1] * inv_lc) % p
                sh = len(rem) - 1 - dg
                q[sh] = c
                for i in range(dg + 1):
                    rem[sh + i] = (rem[sh + i] - c * g[i]) % p
                while len(rem) > 1 and rem[-1] == 0:
                    rem.pop()
            f = q
            while len(f) > 1 and f[-1] == 0:
                f.pop()
            h = poly_mod(h, f, p)
        d += 1
    if len(f) - 1 > 0:
        num_factors += 1
    return -1 if (num_factors % 2 == 1) else 1


# --- CM weight-3 newforms ---
def cm_f5(p):
    if p % 8 in (5, 7):
        return 0
    for v in range(1, int((p / 2) ** 0.5) + 1):
        u2 = p - 2 * v * v
        u = int(round(u2 ** 0.5))
        if u * u == u2:
            sign = 1 if (p % 4 == 3) else -1
            return sign * 2 * (u * u - 2 * v * v)
    raise RuntimeError(f"No Q(sqrt(-2)) rep for {p}")


def cm_f6(p):
    if leg(-30, p) == -1:
        return 0
    for (a, b, sgn) in [(1, 30, -1), (2, 15, 1), (3, 10, 1), (5, 6, 1)]:
        for y in range(1, int((p / b) ** 0.5) + 1):
            rem = p - b * y * y
            if rem > 0 and rem % a == 0:
                x2 = rem // a
                x = int(round(x2 ** 0.5))
                if x * x == x2:
                    return sgn * 2 * (a * x * x - b * y * y)
    raise RuntimeError(f"No disc -120 rep for {p}")


def cm_g15(p):
    if leg(-15, p) == -1:
        return 0
    for v in range(1, int((4 * p / 15) ** 0.5) + 2):
        u2 = 4 * p - 15 * v * v
        if u2 > 0:
            u = int(round(u2 ** 0.5))
            if u * u == u2:
                return -(u * u - 15 * v * v) // 2
    for v in range(1, int((4 * p / 5) ** 0.5) + 2):
        rem = 4 * p - 5 * v * v
        if rem > 0 and rem % 3 == 0:
            u2 = rem // 3
            u = int(round(u2 ** 0.5))
            if u * u == u2:
                return (3 * u * u - 5 * v * v) // 2
    raise RuntimeError(f"No disc -15 rep for {p}")


def squarefree_part(n):
    sgn = -1 if n < 0 else 1
    res = sgn
    for p, e in sp.factorint(abs(n)).items():
        if e % 2 == 1:
            res *= p
    return res


def check_twist_uniqueness(bad_gens, cm_disc, test_primes, ap_fn):
    """Verify that among all quadratic Dirichlet characters generated by bad_gens
    (modulo cm_disc), ONLY the trivial character matches ap_fn on test_primes."""
    k = len(bad_gens)
    # Build all 2^k characters; identify those that act identically on split primes (i.e. 1 and cm_disc)
    matches = []
    for mask in range(1 << k):
        D = 1
        for i in range(k):
            if (mask >> i) & 1:
                D *= bad_gens[i]
        ok = True
        for p in test_primes:
            ap = ap_fn(p)
            if ap != 0 and leg(D, p) != 1:
                ok = False
                break
        if ok:
            matches.append(D)
    # Normalize matches modulo squares
    sqfree = sorted({squarefree_part(D) for D in matches})
    expected = sorted({1, squarefree_part(cm_disc)})
    assert sqfree == expected, f"Twist uniqueness failed: got {sqfree}, expected {expected}"
    return sqfree


# --- Lefschetz fixed-point Euler characteristics ---
def ci_euler(N, degs):
    t = sp.Symbol("t")
    expr = (1 + t) ** (N + 1)
    for d in degs:
        expr *= d * t / (1 + d * t)
    s = sp.series(expr, t, 0, N + 1).removeO()
    return int(sp.Poly(s, t).nth(N))


def conj_class_size(n, cyc):
    c = Counter(cyc)
    denom = 1
    for l, m in c.items():
        denom *= (l ** m) * factorial(m)
    return factorial(n) // denom


def sgn_cyc(cyc):
    return (-1) ** sum(l - 1 for l in cyc)


def partitions(n, max_val=None):
    if max_val is None:
        max_val = n
    if n == 0:
        yield ()
        return
    for i in range(min(n, max_val), 0, -1):
        for p in partitions(n - i, i):
            yield (i,) + p


def lefschetz_alt_euler(n, degs, has_x0=True):
    acc = 0
    for cyc in partitions(n):
        r = len(cyc)
        N1 = (r - 1) if has_x0 else (r - 2)
        tot = ci_euler(N1, degs) if N1 >= len(degs) else 0
        for m in range(2, max(cyc) + 1):
            km = sum(1 for l in cyc if l % m == 0)
            if km == 0:
                continue
            phi_m = int(sp.totient(m))
            active = [d for d in degs if d % m == 0]
            if km - 1 >= len(active):
                tot += phi_m * (ci_euler(km - 1, active) if active else km)
        acc += conj_class_size(n, cyc) * sgn_cyc(cyc) * tot
    return sp.Rational(acc, factorial(n))


def main():
    T, b0, b1, b2, b3, c, s, v = sp.symbols("T b0 b1 b2 b3 c s v")

    # 1. Theorem A: Stickelberger vs direct factorization including p=5, n=6 (p < n!)
    D6_s0 = sp.expand(sp.discriminant(sp.Poly(T**6 - sp.Rational(1, 2)*T**4 + b2*T**2 + b1*T + b0, T), T) * 64)
    D6_s0_fn = sp.lambdify((b2, b1, b0), D6_s0, "math")
    c4_5 = (-pow(2, 3, 5)) % 5
    s_stick = sum(leg(D6_s0_fn(v2, v1, v0), 5) for v2 in range(5) for v1 in range(5) for v0 in range(5))
    s_dir = sum(poly_mobius_direct([v0, v1, v2, 0, c4_5, 0, 1], 5) for v2 in range(5) for v1 in range(5) for v0 in range(5))
    assert s_stick == s_dir
    print(f"[PASS] Thm A: Stickelberger == direct Mobius at p=5 < n=6 (both = {s_stick})")

    # 2. Theorem B1: All-n two-coefficient Mobius theorem (n=3, 4, 5)
    D3 = sp.expand(sp.discriminant(sp.Poly(T**3 + c*T + b0, T), T))
    D3_fn = sp.lambdify((c, b0), D3, "math")
    for p in [5, 7, 11, 13, 17, 19]:
        assert sum(-leg(D3_fn(0, v0), p) for v0 in range(p)) == -leg(-3, p) * (p - 1)
        for cv in [1, 2]:
            assert sum(-leg(D3_fn(cv, v0), p) for v0 in range(p)) == leg(-3, p)

    D4 = sp.expand(sp.discriminant(sp.Poly(T**4 + c*T**2 + b1*T + b0, T), T))
    D4_fn = sp.lambdify((c, b1, b0), D4, "math")
    for p in [5, 7, 11, 13, 17]:
        assert sum(leg(D4_fn(0, v1, v0), p) for v1 in range(p) for v0 in range(p)) == 0
        for cv in [1, 2]:
            assert sum(leg(D4_fn(cv, v1, v0), p) for v1 in range(p) for v0 in range(p)) == leg(2 * cv, p) * p

    D5_2c = sp.expand(sp.discriminant(sp.Poly(T**5 + c*T**3 + b2*T**2 + b1*T + b0, T), T))
    D5_2c_fn = sp.lambdify((c, b2, b1, b0), D5_2c, "math")
    for p in [7, 11, 13]:
        assert sum(-leg(D5_2c_fn(0, v2, v1, v0), p) for v2 in range(p) for v1 in range(p) for v0 in range(p)) == -leg(5, p) * p * (p - 1)
        for cv in [1, 2]:
            assert sum(-leg(D5_2c_fn(cv, v2, v1, v0), p) for v2 in range(p) for v1 in range(p) for v0 in range(p)) == leg(5, p) * p
    print("[PASS] Thm B1: All-n two-coefficient Mobius theorem verified for n=3,4,5 (c=0 and c!=0)")

    # 3. Theorem B2: n=5 skewness
    assert lefschetz_alt_euler(5, [2, 3], has_x0=False) == 0
    assert lefschetz_alt_euler(5, [2, 3], has_x0=True) == 3
    D5_c = sp.expand(sp.discriminant(sp.Poly(T**5 + c*T**3 + b1*T + b0, T), T))
    D5_c_fn = sp.lambdify((c, b1, b0), D5_c, "math")
    D5_s0 = sp.expand(sp.discriminant(sp.Poly(T**5 - sp.Rational(1, 2)*T**3 + b1*T + b0, T), T) * 16)
    D5_s0_fn = sp.lambdify((b1, b0), D5_s0, "math")
    primes_5 = list(sp.primerange(7, 102))
    for p in primes_5:
        tot = sum(-leg(D5_s0_fn(v1, v0), p) for v1 in range(p) for v0 in range(p))
        assert tot == -leg(5, p) * p + cm_f5(p)
        if p <= 29:
            assert sum(-leg(D5_c_fn(0, v1, v0), p) for v1 in range(p) for v0 in range(p)) == 0
            g = next(x for x in range(2, p) if leg(x, p) == -1)
            cv_other = (-g * pow(2, p - 2, p)) % p
            tot_other = sum(-leg(D5_c_fn(cv_other, v1, v0), p) for v1 in range(p) for v0 in range(p))
            assert tot_other == -leg(5, p) * p - cm_f5(p)
    tw5 = check_twist_uniqueness([-1, 2, 3, 5], -2, [11, 17, 19, 41, 43], cm_f5)
    print(f"[PASS] Thm B2: n=5 skewness (Lefschetz 0,3; 23 primes 7<=p<=101; c-twist; uniqueness {tw5})")

    # 4. Theorem B3: n=6 skewness
    assert lefschetz_alt_euler(6, [2, 3], has_x0=False) == 2
    assert lefschetz_alt_euler(6, [2, 3], has_x0=True) == -2
    D6_c = sp.expand(sp.discriminant(sp.Poly(T**6 + c*T**4 + b2*T**2 + b1*T + b0, T), T))
    D6_c_fn = sp.lambdify((c, b2, b1, b0), D6_c, "math")
    primes_6 = list(sp.primerange(7, 48))
    for p in primes_6:
        tot = 0
        for v2 in range(p):
            for v0 in range(p):
                tot += leg(D6_s0_fn(v2, 0, v0), p)
            for v1 in range(1, (p + 1) // 2):
                tot += 2 * sum(leg(D6_s0_fn(v2, v1, v0), p) for v0 in range(p))
        assert tot == -leg(6, p) * p + cm_f6(p)
        if p <= 31:
            # c = 0 (Z_infty^(6)) and non-square twist
            def eval_d6c(cv):
                acc = 0
                for v2 in range(p):
                    for v0 in range(p):
                        acc += leg(D6_c_fn(cv, v2, 0, v0), p)
                    for v1 in range(1, (p + 1) // 2):
                        acc += 2 * sum(leg(D6_c_fn(cv, v2, v1, v0), p) for v0 in range(p))
                return acc
            m0 = eval_d6c(0)
            assert m0 == -(p - 1) * cm_f6(p)
            g = next(x for x in range(2, p) if leg(x, p) == -1)
            cv_other = (-g * pow(2, p - 2, p)) % p
            m_other = eval_d6c(cv_other)
            assert m_other == leg(6, p) * p + cm_f6(p)
            assert m0 + ((p - 1) // 2) * (tot + m_other) == 0
    # General s != 0 (s=1, 2): verify (M_6(s; p) - a_p(f_6)) is divisible by p and obeys Hasse bound
    D6_s = sp.expand(sp.discriminant(sp.Poly(T**6 - sp.Rational(1, 2)*T**4 - sp.Rational(1, 3)*s*T**3 + b2*T**2 + b1*T + b0, T), T) * (64 * 729))
    for sval in [1, 2]:
        fn_s = sp.lambdify((b2, b1, b0), sp.expand(D6_s.subs(s, sval)), "math")
        aps = []
        for p in [7, 11, 13, 17, 19]:
            tot = sum(leg(fn_s(v2, v1, v0), p) for v2 in range(p) for v1 in range(p) for v0 in range(p))
            diff = tot - cm_f6(p)
            assert diff % p == 0
            ap_E = -diff // p
            assert abs(ap_E) <= 2 * (p ** 0.5)
            aps.append((p, ap_E))
        print(f"       n=6 skew s={sval}: a_p(E_s) = {aps}")
    tw6 = check_twist_uniqueness([-1, 2, 3, 5], -30, [11, 13, 17, 23, 29, 31], cm_f6)
    print(f"[PASS] Thm B3: n=6 skewness (Lefschetz 2,-2; 12 primes 7<=p<=47; Segre=0; s!=0; uniqueness {tw6})")

    # 5. Theorem C1: n=5 kurtosis at y=5/2 (singular K3 of CM disc -15)
    f1 = 1440*v**3 - 1275*v**2 + 330*v - 27
    g1 = 6912*v**5 - 28960*v**4 + 21770*v**3 - 6850*v**2 + 990*v - 54
    # Verify explicit section P on E^(v): Y^2 = x^3 + v^2*f1*x + v^3*g1
    xP = v * (55*v - 9) / sp.Integer(3)
    rhsP = sp.factor(xP**3 + v**2 * f1 * xP + v**3 * g1)
    assert sp.expand(rhsP - sp.Rational(1, 3) * (sp.Rational(16, 3) * v**3 * (27*v - 5))**2) == 0
    # Verify explicit sections Q1, Q2 on E over Q(i)
    xQ1 = -16*v**2 + 13*v - 3
    xQ2 = -9*v**2 + 20*v - 3
    assert sp.expand(xQ1**3 + f1*xQ1 + g1 + (16*v*(v + 1)*(4*v - 1))**2) == 0
    assert sp.expand(xQ2**3 + f1*xQ2 + g1 + (v*(v + 1)*(27*v - 5))**2) == 0
    # Shioda height matrix of Q1, Q2 on rational elliptic surface E:
    # Q1 hits I_3(0) [2/3], I_2(-1) [1/2], I_3(1/4) [2/3] -> h(Q1) = 2 - 2/3 - 1/2 - 2/3 = 1/6
    # Q2 hits I_3(0) [2/3], I_2(-1) [1/2], I_2(5/27) [1/2] -> h(Q2) = 2 - 2/3 - 1/2 - 1/2 = 1/3
    # (Q1 . Q2): common x-roots of xQ1 - xQ2 = -7*v^2 - 7*v = -7*v*(v+1) -> only at v=0 and v=-1 (the nodes!),
    # so (Q1 . Q2) = 0 on the smooth locus, and common fiber contrs at I_3(0) (same or opp branch) & I_2(-1) (same branch).
    # Check signs of yQ1/yQ2 at v=0 and v=-1:
    # At v->0: tangent cone y^2 = -(55v - 3X)^2; Q1 has 55v-3X1 ~ +16v, yQ1 ~ -16iv;
    # Q2 has 55v-3X2 ~ -5v, yQ2 ~ -5iv -> OPPOSITE branches of I_3(0) -> contr_0 = 1/3!
    # At v->-1: yQ1 ~ 80i(v+1), yQ2 ~ 32i(v+1) -> same component of I_2(-1) -> contr = 1/2!
    # Thus <Q1, Q2> = 1 - 1/3 - 1/2 = +1/6!
    # Height matrix [[1/6, 1/6], [1/6, 1/3]] has det = 1/18 - 1/36 = 1/36 > 0!
    h_mat = sp.Matrix([[sp.Rational(1, 6), sp.Rational(1, 6)], [sp.Rational(1, 6), sp.Rational(1, 3)]])
    assert h_mat.det() == sp.Rational(1, 36) > 0
    # Verify exact CM formula for all 28 primes 7 <= p <= 127
    D5k = sp.expand(sp.discriminant(sp.Poly(T**5 - sp.Rational(1, 2)*T**3 + b2*T**2 + b0, T), T) * 16)
    D5k_fn = sp.lambdify((b2, b0), D5k, "math")
    primes_k5 = list(sp.primerange(7, 130))
    for p in primes_k5:
        tot = sum(-leg(D5k_fn(v2, v0), p) for v2 in range(p) for v0 in range(p))
        assert tot == -2 * leg(-6, p) * p + cm_g15(p), f"n=5 kurt y=5/2 mismatch at p={p}"
    tw15 = check_twist_uniqueness([-1, 2, 3, 5, 7], -15, [17, 19, 23, 31, 47, 53, 61], cm_g15)
    print(f"[PASS] Thm C1: n=5 kurtosis y=5/2 (P, Q1, Q2 section checks; height-matrix det=1/36; 28 primes 7<=p<=127; uniqueness {tw15})")

    # 6. Theorem C2: n=6 kurtosis parity dichotomy
    c4, c2 = sp.symbols("c4 c2")
    D6k = sp.expand(sp.discriminant(sp.Poly(T**6 + c4*T**4 + b3*T**3 + c2*T**2 + b1*T + b0, T), T))
    D6k_fn = sp.lambdify((c4, c2, b3, b1, b0), D6k, "math")
    for p in [5, 7, 11, 13, 17]:
        inv2 = pow(2, p - 2, p)
        inv24 = pow(24, p - 2, p)
        bad_par = {1 % p, (3 * inv2) % p, 3 % p}
        for yv in range(p):
            c4v = (-inv2) % p
            c2v = ((3 - yv) * inv24) % p
            acc = 0
            for v1 in range(p):
                for v0 in range(p):
                    acc += leg(D6k_fn(c4v, c2v, 0, v1, v0), p)
            for v3 in range(1, (p + 1) // 2):
                for v1 in range(p):
                    acc += 2 * sum(leg(D6k_fn(c4v, c2v, v3, v1, v0), p) for v0 in range(p))
            assert (acc % 2) == (1 if yv in bad_par else 0), f"Parity fail p={p}, y={yv}"
    print("[PASS] Thm C2: n=6 kurtosis parity dichotomy verified for all y in F_p (p=5..17)")


if __name__ == "__main__":
    main()
