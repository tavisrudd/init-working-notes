#!/usr/bin/env python3
"""Exact rational verification for stable-belief-in-random-credences (standard library only).
1. Exact finite renewal laws q_{n,m}(1) for n = 2..7 (verifying positivity, sum 1, and q_{n,0}(1) = 0).
2. Certified outward enclosures for w_1(1), w_2(1), w_3(1), mean at r = 1, and w_0(2) via the
   proved (e - 2)-contraction bound at truncation L = 50.
3. Exact verification of the five KLM rules at n = 3, t = 3/5 on the three rational witnesses
   of Remark rem:above-half.
Replay: python3 check.py"""
from fractions import Fraction as F
from math import ceil, comb, factorial, floor


def a(n, m, r):
    return F(comb(n, m), (1 + (n - m) * r) ** m)


def finite_renewal(n, r=F(1)):
    q = [F(0)] * n
    for m in range(n - 1, -1, -1):
        q[m] = a(n, m, r) - sum(
            q[m + j] * comb(m + j, m) / (1 + j * r) ** m
            for j in range(1, n - m)
        )
    return q


# 1. Exact small-n renewal laws at r = 1
for n in range(2, 8):
    q = finite_renewal(n, F(1))
    assert sum(q) == 1 and all(x >= 0 for x in q) and q[0] == 0
    sizes = {n - m: str(q[m]) for m in range(n - 1, -1, -1)}
    print(f"n={n} least 1-stable size law: {sizes}")


# 2. Certified truncation at L = 50 via exact rational post-fixed-point iteration
def certified_limit(r, L=50):
    w = [F(0)] * (L + 1)
    for m in range(L, -1, -1):
        w[m] = F(1, factorial(m) * r ** m) - sum(
            w[m + j] * comb(m + j, m) / (1 + j * r) ** m
            for j in range(1, L - m + 1)
        )
    # Exact componentwise error bound on e_m = |D_m - D_m^(L)| (1 <= m <= L), where
    # D_m = m! r^m w_m and D_m^(L) = m! r^m w_m^(L).
    # Since 0 <= w_k <= 1/(k! r^k), we have |D_k| <= 1 for k > L, so e <= tail + C e,
    # where C is strictly upper triangular (nilpotent of index L) and nonnegative.
    # For each m >= 1, sum_{j = L-m+1}^\infty 1/(j! r^j (1+jr)^m) <= 2 / ((L-m+1)! r^(L-m+1) (1+(L-m+1)r)^m)
    # because 1/((j+1)! r^(j+1)) <= (1/2) / (j! r^j) for j >= 1 and r >= 1.
    # Starting from any U >= 0 and verifying T(U) <= U certifies e <= U rigorously
    # because e - U <= C(e - U) <= ... <= C^L(e - U) = 0.
    U = [F(4)] * (L + 1)
    tail = [F(0)] * (L + 1)
    for m in range(1, L + 1):
        j0 = L - m + 1
        tail[m] = F(2, factorial(j0) * r ** j0 * (1 + j0 * r) ** m)
    for _ in range(40):
        U_new = [F(0)] * (L + 1)
        for m in range(L, 0, -1):
            U_new[m] = tail[m] + sum(
                U[m + j] / (factorial(j) * r ** j * (1 + j * r) ** m)
                for j in range(1, L - m + 1)
            )
        U = U_new
    for m in range(1, L + 1):
        t_m = tail[m] + sum(
            U[m + j] / (factorial(j) * r ** j * (1 + j * r) ** m)
            for j in range(1, L - m + 1)
        )
        assert t_m <= U[m]
    err_w = [F(0)] * (L + 1)
    for m in range(1, L + 1):
        err_w[m] = U[m] / (factorial(m) * r ** m)
    # Tail of w_m for m > L: sum_{m > L} 1/(m! r^m) <= 2 / ((L+1)! r^(L+1))
    err_tail_sum = F(2, factorial(L + 1) * r ** (L + 1))
    err_w[0] = sum(err_w[1:]) + err_tail_sum
    # Mean error: sum_{m=1}^L m err_w[m] + sum_{m > L} m/(m! r^m) <= ... + 2 / (L! r^(L+1))
    err_mean = sum(m * err_w[m] for m in range(1, L + 1)) + F(2, factorial(L) * r ** (L + 1))
    mean_val = sum(m * w[m] for m in range(L + 1))
    return w, err_w, mean_val, err_mean


def enclose(val, err, digits=6):
    scale = 10 ** digits
    lo_i = floor((val - err) * scale)
    hi_i = ceil((val + err) * scale)
    assert lo_i >= 0 and hi_i >= lo_i
    return f"[{lo_i // scale}.{lo_i % scale:0{digits}d}, {hi_i // scale}.{hi_i % scale:0{digits}d}]"


w1, e1, mean1, emean1 = certified_limit(F(1), L=50)
assert w1[0] == 0
print(
    f"r=1 limit: w1 in {enclose(w1[1], e1[1])}, w2 in {enclose(w1[2], e1[2])}, "
    f"w3 in {enclose(w1[3], e1[3])}, mean in {enclose(mean1, emean1)}"
)
w2, e2, mean2, emean2 = certified_limit(F(2), L=50)
print(
    f"r=2 limit: w0 in {enclose(w2[0], e2[0])}, w1 in {enclose(w2[1], e2[1])}, "
    f"mean in {enclose(mean2, emean2)}"
)


# 3. Exact verification of KLM rules at n = 3, t = 3/5
def check_klm(p, t):
    n = len(p)
    N = 1 << n
    P = [sum(p[i] for i in range(n) if (A >> i) & 1) for A in range(N)]

    def acc(A, B):
        return P[A & B] > t * P[A]

    And = all(acc(A, B & C) for A in range(1, N) for B in range(N) for C in range(N) if acc(A, B) and acc(A, C))
    CM = all(acc(A & B, C) for A in range(1, N) for B in range(N) for C in range(N) if (A & B) and acc(A, B) and acc(A, C))
    Cut = all(acc(A, C) for A in range(1, N) for B in range(N) for C in range(N) if (A & B) and acc(A, B) and acc(A & B, C))
    Or = all(acc(A | B, C) for A in range(1, N) for B in range(1, N) for C in range(N) if acc(A, C) and acc(B, C))
    RM = all(acc(A & B, C) for A in range(1, N) for B in range(N) for C in range(N) if (A & B) and acc(A, C) and not acc(A, (N - 1) ^ B))
    return dict(And=And, CM=CM, Cut=Cut, Or=Or, RM=RM)


t = F(3, 5)
witnesses = [
    [F(5, 12), F(4, 12), F(3, 12)],
    [F(11, 20), F(5, 20), F(4, 20)],
    [F(13, 20), F(4, 20), F(3, 20)],
]
for p in witnesses:
    assert all(x > 0 for x in p) and sum(p) == 1
    N = 1 << len(p)
    P_sub = [sum(p[i] for i in range(len(p)) if (A >> i) & 1) for A in range(N)]
    assert all(P_sub[U] != P_sub[V] for U in range(1, N) for V in range(1, N) if (U & V) == 0)

rA, rB, rC = (check_klm(p, t) for p in witnesses)
assert rA == dict(And=False, CM=False, Cut=False, Or=True, RM=False)
assert rB == dict(And=False, CM=True, Cut=False, Or=False, RM=False)
assert rC == dict(And=True, CM=True, Cut=True, Or=True, RM=True)
print("n=3, t=3/5 KLM separation witnesses: (5/12,4/12,3/12)->Or only; (11/20,5/20,4/20)->CM only; (13/20,4/20,3/20)->all five")
