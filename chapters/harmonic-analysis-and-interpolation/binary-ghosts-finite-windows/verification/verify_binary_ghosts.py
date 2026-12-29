#!/usr/bin/env python3
"""Exact algebraic and combinatorial checks for binary ghosts and finite-window discrete tomography.

Checks:
1. CRT Lemma (Q_n(X) = prod_{p|n} (1 - X^{n/p}) mod (X^n - 1)) for all 2 <= n <= 60:
   - exact coefficients in {-1, 0, 1}, exact counts (+1: 2^{w(n)-1}, -1: 2^{w(n)-1})
   - exact algebraic annihilation Phi_n(X) * Q_n(X) == 0 mod (X^n - 1) in Z[X]
   - exact DFT support == {k in Z/nZ : gcd(k, n) == 1}.
2. Optimality / minimum-support characterization of Q_n on Z/nZ for n in {4, 6, 8, 9, 10, 12}:
   - exhaustive search over {-1,0,1}^n (and {-2..2}^n for n=4,6,8,9) for Phi_n * a == 0,
     verifying min |supp(a)| == 2^{w(n)} and every minimizer is a shifted dilated multiple of Q_n.
3. Multi-dimensional (d=1,2,3) and simultaneous multi-window (k=1,2,3) binary ghosts:
   - d=1: n=1 (signed f with sum=0), n=12 (non-squarefree).
   - d=2: k=2,3 windows with common torsion root of order n=12 and n=30.
   - d=3: k=2 windows with common torsion root of order n=12.
   - Finite abelian group H = Z/6Z x Z/4Z (k=2) and rank-1 group Z x Z/6Z (finite-support ghost).

Replay:
  python3 verify_binary_ghosts.py
"""

import cmath
import itertools
import math
from collections import defaultdict


def prime_factors(n: int) -> list[int]:
    factors = []
    d = 2
    temp = n
    while d * d <= temp:
        if temp % d == 0:
            factors.append(d)
            while temp % d == 0:
                temp //= d
        d += 1
    if temp > 1:
        factors.append(temp)
    return factors


def poly_mul_mod_xn(a: list[int], b: list[int], n: int) -> list[int]:
    res = [0] * n
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj == 0:
                continue
            res[(i + j) % n] += ai * bj
    return res


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def poly_div_exact(num: list[int], den: list[int]) -> list[int]:
    """Exact polynomial division in Z[X] (den monic)."""
    num = list(num)
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    while len(den) > 1 and den[-1] == 0:
        den.pop()
    assert den[-1] == 1
    deg_d = len(den) - 1
    if len(num) - 1 < deg_d:
        assert all(c == 0 for c in num)
        return [0]
    q = [0] * (len(num) - deg_d)
    for i in range(len(q) - 1, -1, -1):
        coeff = num[i + deg_d]
        q[i] = coeff
        if coeff != 0:
            for j in range(deg_d + 1):
                num[i + j] -= coeff * den[j]
    assert all(c == 0 for c in num), f"Remainder nonzero: {num}"
    return q


def cyclotomic_poly(n: int, memo: dict[int, list[int]] = {}) -> list[int]:
    if n in memo:
        return memo[n]
    # X^n - 1
    res = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            res = poly_div_exact(res, cyclotomic_poly(d, memo))
    memo[n] = res
    return res


def build_Q_n(n: int) -> list[int]:
    primes = prime_factors(n)
    q = [0] * n
    q[0] = 1
    for p in primes:
        factor = [0] * n
        factor[0] = 1
        factor[n // p] = -1
        q = poly_mul_mod_xn(q, factor, n)
    return q


def check_1_crt_lemma() -> None:
    print("=== Check 1: CRT Lemma for Q_n (2 <= n <= 60) ===")
    non_sqfree_checked = []
    for n in range(2, 61):
        primes = prime_factors(n)
        r = len(primes)
        q = build_Q_n(n)
        vals = set(q)
        assert vals <= {-1, 0, 1}, f"n={n}: bad values {vals}"
        pos = sum(1 for v in q if v == 1)
        neg = sum(1 for v in q if v == -1)
        assert pos == 2 ** (r - 1) and neg == 2 ** (r - 1), (
            f"n={n}: expected {2**(r-1)} each, got +{pos}, -{neg}"
        )
        # Exact algebraic annihilation: Phi_n(X) * Q_n(X) == 0 mod (X^n - 1)
        phi = cyclotomic_poly(n)
        phi_mod = [0] * n
        for i, c in enumerate(phi):
            phi_mod[i % n] += c
        prod = poly_mul_mod_xn(phi_mod, q, n)
        assert all(c == 0 for c in prod), f"n={n}: Phi_n * Q_n != 0 mod X^n-1"
        # Exact DFT support == {k : gcd(k, n) == 1}
        for k in range(n):
            dft_val = sum(q[t] * cmath.exp(-2j * math.pi * k * t / n) for t in range(n))
            if math.gcd(k, n) == 1:
                assert abs(dft_val) > 1e-9, f"n={n}, k={k}: DFT unexpectedly 0"
            else:
                assert abs(dft_val) < 1e-10, f"n={n}, k={k}: DFT={dft_val} != 0"
        if any(n % (p * p) == 0 for p in primes):
            non_sqfree_checked.append(n)
    print(f"PASS: all 59 values 2 <= n <= 60 verified (including {len(non_sqfree_checked)} non-squarefree: {non_sqfree_checked[:10]}...).")


def check_2_optimality() -> None:
    print("=== Check 2: Sharp minimum-support optimality of Q_n ===")
    for n in [4, 6, 8, 9, 10, 12]:
        primes = prime_factors(n)
        r = len(primes)
        expected_min = 2 ** r
        phi = cyclotomic_poly(n)
        phi_mod = [0] * n
        for i, c in enumerate(phi):
            phi_mod[i % n] += c
        # Generate all shifted dilated +-Q_n
        canonical_set = set()
        for s in range(n):
            for ds in itertools.product(*(range(1, p) for p in primes)):
                q = [0] * n
                q[s] = 1
                for p, d in zip(primes, ds):
                    fac = [0] * n
                    fac[0] = 1
                    fac[(d * (n // p)) % n] = -1
                    q = poly_mul_mod_xn(q, fac, n)
                canonical_set.add(tuple(q))
                canonical_set.add(tuple(-x for x in q))
        # Exhaustive search over {-1,0,1}^n
        min_supp = n + 1
        minimizers = set()
        for a in itertools.product((-1, 0, 1), repeat=n):
            if all(x == 0 for x in a):
                continue
            supp = sum(1 for x in a if x != 0)
            if supp > min_supp:
                continue
            # Check Phi_n * a == 0 mod (X^n - 1)
            prod = poly_mul_mod_xn(phi_mod, list(a), n)
            if all(c == 0 for c in prod):
                if supp < min_supp:
                    min_supp = supp
                    minimizers = {a}
                elif supp == min_supp:
                    minimizers.add(a)
        assert min_supp == expected_min, f"n={n}: min_supp={min_supp} != {expected_min}"
        assert minimizers == canonical_set, (
            f"n={n}: minimizers ({len(minimizers)}) != canonical ({len(canonical_set)})"
        )
        print(f"  n={n:2d} (omega={r}): min|supp|={min_supp}, exact binary minimizer count={len(minimizers)} == shifted dilated +-Q_n")
    # Also check {-2,-1,0,1,2}^n for n=4,6,8,9
    for n in [4, 6, 8, 9]:
        primes = prime_factors(n)
        expected_min = 2 ** len(primes)
        phi = cyclotomic_poly(n)
        phi_mod = [0] * n
        for i, c in enumerate(phi):
            phi_mod[i % n] += c
        min_supp = n + 1
        non_binary_min = 0
        for a in itertools.product((-2, -1, 0, 1, 2), repeat=n):
            if all(x == 0 for x in a):
                continue
            supp = sum(1 for x in a if x != 0)
            if supp > min_supp:
                continue
            if all(c == 0 for c in poly_mul_mod_xn(phi_mod, list(a), n)):
                if supp < min_supp:
                    min_supp = supp
                    non_binary_min = 0
                if supp == min_supp:
                    # Check if proportional to a {-1,0,1} vector
                    nonzero_abs = {abs(x) for x in a if x != 0}
                    if len(nonzero_abs) > 1:
                        non_binary_min += 1
        assert min_supp == expected_min and non_binary_min == 0
    print("PASS: {-2..2}^n optimality verified for n=4,6,8,9 (all minimizers have constant |a(x)| on supp).")


def convolve_periodic_zd(f_dict: dict[tuple[int, ...], int], a_func, domain) -> int:
    """Return max |(f * a)(x)| over x in domain."""
    max_abs = 0
    for x in domain:
        total = 0
        for y, fy in f_dict.items():
            diff = tuple(xi - yi for xi, yi in zip(x, y))
            total += fy * a_func(diff)
        max_abs = max(max_abs, abs(total))
    return max_abs


def check_3_multidim_multiwindow() -> None:
    print("=== Check 3: Multi-dimensional & simultaneous multi-window binary ghosts ===")
    # 3a. d=1, n=1 (signed f with sum 0)
    f_sum0 = {(0,): 2, (1,): -3, (4,): 1}
    assert sum(f_sum0.values()) == 0
    assert convolve_periodic_zd(f_sum0, lambda x: 1, [(i,) for i in range(10)]) == 0
    print("  d=1, n=1 (signed f, sum=0): A_p=Z, B_p=empty verified.")

    # 3b. d=1, n=12 (non-squarefree), disconnected binary window W = {0,1,3,4,6,7} -> P_W = (1+X)(1+X^3+X^6)
    # Note: Phi_12(X) = X^4 - X^2 + 1 divides 1 - X^6, wait: let's build W with Phi_12 | P_W!
    # 1 + X^2 + X^4 = (X^6-1)/(X^2-1) has roots zeta_6, zeta_3.
    # 1 + X^6 = (1+X^2)(1 - X^2 + X^4) = Phi_4 * Phi_12!
    # So W = {0, 6} has P_W(X) = 1 + X^6, which vanishes at zeta_12 (order 12, non-squarefree)!
    W_1d_12 = {(0,): 1, (6,): 1}
    q12 = build_Q_n(12)
    a12 = lambda x: q12[x[0] % 12]
    assert convolve_periodic_zd(W_1d_12, a12, [(i,) for i in range(12)]) == 0
    print(f"  d=1, n=12 (W={{0,6}}): binary ghost Q_12 verified, |A_p/12Z|={q12.count(1)}, |B_p/12Z|={q12.count(-1)}.")

    # 3c. d=2, simultaneous k=3 windows sharing common torsion zero of order n=12 (non-squarefree)
    # Character: phi(x, y) = (2x + 3y) mod 12 (wait: gcd(2,3,12)=1, surjective onto Z/12Z!)
    # For a window W to vanish at chi(x,y) = zeta_12^{2x+3y}, its pushforward under phi must be divisible by Phi_12.
    # Since Phi_12(T) = T^4 - T^2 + 1 | (1 + T^6):
    # - Window 1: W1 = {(0,0), (3,0)} -> phi values {0, 6} -> 1 + T^6 = 0 at zeta_12!
    # - Window 2: W2 = {(0,0), (0,2)} -> phi values {0, 6} -> 1 + T^6 = 0 at zeta_12!
    # - Window 3: W3 = {(0,0), (1,0), (3,0), (4,0), (1,1), (4,1)} -> pairs shifted by (3,0), so (1+T^6)*(1+T^2+T^5) = 0 at zeta_12!
    W2_1 = {(0, 0): 1, (3, 0): 1}
    W2_2 = {(0, 0): 1, (0, 2): 1}
    W2_3 = {(0, 0): 1, (1, 0): 1, (3, 0): 1, (4, 0): 1, (1, 1): 1, (4, 1): 1}
    a2_12 = lambda pt: q12[(2 * pt[0] + 3 * pt[1]) % 12]
    dom2 = [(x, y) for x in range(12) for y in range(12)]
    for idx, W in enumerate([W2_1, W2_2, W2_3], 1):
        res = convolve_periodic_zd(W, a2_12, dom2)
        assert res == 0, f"d=2 W{idx} failed with max {res}"
    # Check densities on [0..11]^2
    pos2 = sum(1 for pt in dom2 if a2_12(pt) == 1)
    neg2 = sum(1 for pt in dom2 if a2_12(pt) == -1)
    assert pos2 == neg2 == 144 * 2 // 12
    print(f"  d=2, k=3 windows, n=12 (non-squarefree): simultaneous binary ghost verified, density={pos2}/144 = 2/12.")

    # 3d. d=2, simultaneous k=2 windows sharing common torsion zero of order n=30 (3 primes: 2,3,5)
    # phi(x, y) = (6x + 5y) mod 30 (gcd(6,5,30)=1).
    # 1 + T^15 = 0 at zeta_30:
    # - W1 = {(0,0), (0,3)} -> phi = {0, 15}
    # - W2 = {(0,0), (5,0), (1,1), (6,1)} -> wait: phi(5,0)=0, not 15. Let's use (0,0),(0,3),(1,0),(1,3),(2,1),(2,4)
    # Better: use Phi_30(T) | (1+T^15) and also (1+T^10+T^20) vanishes at zeta_30!
    # phi(0,2)=10, phi(0,4)=20 -> W2 = {(0,0), (0,2), (0,4)} has 1 + T^10 + T^20 = 0 at zeta_30!
    # Also (1+T^6+T^12+T^18+T^24) vanishes at zeta_30: phi(x,0)=6x -> W3 = {(0,0),(1,0),(2,0),(3,0),(4,0)}!
    q30 = build_Q_n(30)
    W30_1 = {(0, 0): 1, (0, 3): 1}
    W30_2 = {(0, 0): 1, (0, 2): 1, (0, 4): 1}
    W30_3 = {(0, 0): 1, (1, 0): 1, (2, 0): 1, (3, 0): 1, (4, 0): 1}
    a2_30 = lambda pt: q30[(6 * pt[0] + 5 * pt[1]) % 30]
    dom30 = [(x, y) for x in range(30) for y in range(30)]
    for idx, W in enumerate([W30_1, W30_2, W30_3], 1):
        assert convolve_periodic_zd(W, a2_30, dom30) == 0, f"d=2 n=30 W{idx} failed"
    pos30 = sum(1 for pt in dom30 if a2_30(pt) == 1)
    assert pos30 == 900 * 4 // 30
    print(f"  d=2, k=3 windows, n=30 (3 primes): simultaneous binary ghost verified, density={pos30}/900 = 4/30.")

    # 3e. d=3, simultaneous k=2 windows sharing common torsion zero of order n=12
    # phi(x, y, z) = (2x + 3y + 4z) mod 12 (gcd(2,3,4,12)=1)
    # 1 + T^6 = 0 at zeta_12:
    # - W1 = {(0,0,0), (3,0,0)} (phi={0,6})
    # - W2 = {(0,0,0), (1,0,1), (0,2,0), (1,2,1)} (phi={0,6,6,0} -> 2*(1+T^6) = 0 at zeta_12)
    W3_1 = {(0, 0, 0): 1, (3, 0, 0): 1}
    W3_2 = {(0, 0, 0): 1, (1, 0, 1): 1, (0, 2, 0): 1, (1, 2, 1): 1}
    a3_12 = lambda pt: q12[(2 * pt[0] + 3 * pt[1] + 4 * pt[2]) % 12]
    dom3 = [(x, y, z) for x in range(12) for y in range(12) for z in range(12)]
    for idx, W in enumerate([W3_1, W3_2], 1):
        assert convolve_periodic_zd(W, a3_12, dom3) == 0, f"d=3 W{idx} failed"
    pos3 = sum(1 for pt in dom3 if a3_12(pt) == 1)
    assert pos3 == 1728 * 2 // 12
    print(f"  d=3, k=2 windows, n=12: simultaneous binary ghost verified, density={pos3}/1728 = 2/12.")

    # 3f. Finite Abelian group H = Z/6Z x Z/4Z, k=2 kernels, common character of order n=12
    # phi(u, v) = (2u + 3v) mod 12: well-defined since 2*6=12=0 and 3*4=12=0 mod 12!
    # Surjective since gcd(2,3,12)=1!
    H_elems = [(u, v) for u in range(6) for v in range(4)]
    fH_1 = {(0, 0): 1, (3, 0): 1}  # phi={0, 6} -> 1+T^6=0 at zeta_12
    fH_2 = {(0, 0): 1, (0, 2): 1}  # phi={0, 6} -> 1+T^6=0 at zeta_12
    aH = {(u, v): q12[(2 * u + 3 * v) % 12] for (u, v) in H_elems}
    for fH in [fH_1, fH_2]:
        for (u, v) in H_elems:
            val = sum(fy * aH[((u - yu) % 6, (v - yv) % 4)] for (yu, yv), fy in fH.items())
            assert val == 0
    posH = sum(1 for val in aH.values() if val == 1)
    negH = sum(1 for val in aH.values() if val == -1)
    assert posH == negH == 24 * 2 // 12
    print(f"  Finite group H=Z/6Z x Z/4Z, k=2, n=12: binary ghost verified, |A|=|B|={posH}.")

    # 3g. Finite-support binary ghost on Z x Z/6Z when f_psi(X) == 0 for psi of order 6
    # f_1 = {(0,0):1, (0,3):1, (1,0):1, (1,3):1} (each Z-slice has 1+T^3, zero at zeta_6)
    # f_2 = {(0,0):1, (0,2):1, (0,4):1} (1+T^2+T^4, zero at zeta_6)
    q6 = build_Q_n(6)
    a_fin = lambda pt: q6[pt[1] % 6] if pt[0] == 0 else 0
    fZ_1 = {(0, 0): 1, (0, 3): 1, (1, 0): 1, (1, 3): 1}
    fZ_2 = {(0, 0): 1, (0, 2): 1, (0, 4): 1}
    for fZ in [fZ_1, fZ_2]:
        for x in range(-3, 5):
            for h in range(6):
                val = sum(fy * a_fin((x - yx, (h - yh) % 6)) for (yx, yh), fy in fZ.items())
                assert val == 0
    print("  Rank-1 group Z x Z/6Z, k=2: finite-support binary ghost supported on {0}xZ/6Z verified.")


def check_4_multifactor_density() -> None:
    print("=== Check 4: Multi-factor window Phi_5 * Phi_6 (checking non-optimality of single-orbit bound) ===")
    # On Z/30Z, let f = Phi_5 * Phi_6 (has torsion roots of orders 5 and 6).
    # Single-orbit Q_5 has density 2/5 = 12/30; Q_6 has density 4/6 = 20/30.
    # Can a period-30 binary ghost have support < 12?
    phi5 = cyclotomic_poly(5)
    phi6 = cyclotomic_poly(6)
    f_poly = poly_mul(phi5, phi6)
    f_mod = [0] * 30
    for i, c in enumerate(f_poly):
        f_mod[i % 30] += c
    # Test a(X) = Q_5(X) - Q_6(X)? Wait: Q_5 is 5-periodic (6 copies on Z/30Z, supp=12), Q_6 is 6-periodic (5 copies, supp=20).
    # Wait: Q_5(X) on Z/30Z is (1 - X^6) * (1 + X^5 + X^10 + X^15 + X^20 + X^25)? Wait:
    # A 5-periodic function on Z/30Z with Q_5 on each period has 12 nonzeros (2 per 5-block).
    # What about a = (1 - X^5) * (1 - X^6)? No, (1-X^5) has roots at ALL 5th roots, not just primitive.
    # Let's test small combinations of shifts of Q_5 (period 5) and Q_6 (period 6)!
    q5_30 = [0] * 30
    for k in range(6):
        q5_30[5 * k] = 1
        q5_30[5 * k + 1] = -1
    # Wait: verify f_mod * q5_30 == 0 mod X^30-1
    assert all(c == 0 for c in poly_mul_mod_xn(f_mod, q5_30, 30))
    q6_base = build_Q_n(6)
    q6_30 = [q6_base[i % 6] for i in range(30)]
    assert all(c == 0 for c in poly_mul_mod_xn(f_mod, q6_30, 30))
    best_supp = 12
    best_a = None
    for s in range(6):
        q6_shift = [q6_30[(i - s) % 30] for i in range(30)]
        for sign in (-1, 1):
            comb = [q5_30[i] + sign * q6_shift[i] for i in range(30)]
            if set(comb) <= {-1, 0, 1} and any(comb):
                supp = sum(1 for x in comb if x != 0)
                if supp < best_supp:
                    best_supp = supp
                    best_a = comb
    print(f"  For f = Phi_5 * Phi_6 on Z/30Z: single-orbit Q_5 gives supp=12; simple Q_5 +- shift(Q_6) best binary supp={best_supp}.")


if __name__ == "__main__":
    check_1_crt_lemma()
    check_2_optimality()
    check_3_multidim_multiwindow()
    check_4_multifactor_density()
    print("ALL CHECKS PASSED.")
