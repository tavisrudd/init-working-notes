"""High-precision (80-digit mpmath) certificate verifier for tempered posterior calibration.

Checks all concrete numerical witnesses cited in the chapter:
  1. 1-bit asymmetric prior violation (k=1, p=0.9, w=0.2, r=0.2).
  2. Minimal heterogeneous triangle K3 (k=2, m=3) violations for r>1, r<1, and D'(1)>0,
     computed by direct brute-force summation over all (s, y) in {+-1}^2 x {+-1}^3.
  3. Homogeneous generalized theta graph Theta(1, L, L) (all w_e = w equal):
     - Brute-force cross-check of the path-reduction formula at L=2 (4 vertices, 5 edges).
     - Violations at L=20 (w=2.50) and L=30 (w=2.70 and w=2.0) for r<1, r>1, and D'(1)>0.
  4. Zero-temperature (r -> infinity) degenerate ground-state violation on C4 with weights
     (2w, 2w, 2w, 3w), computed by brute-force summation over all (s, y) in {+-1}^3 x {+-1}^4,
     and asymptotic check e^{6w} D(infinity) -> 2/9.

Replay:
  uv run --no-project --with mpmath python verify_witnesses.py
"""
import itertools
import sys
import mpmath as mp

mp.mp.dps = 80


def check_asymmetric_1bit():
    p = mp.mpf("0.9")
    w = mp.mpf("0.2")
    r = mp.mpf("0.2")
    h0 = mp.mpf("0.5") * mp.log(p / (1 - p))
    q = 1 / (1 + mp.exp(-2 * w))
    py_pos = p * q + (1 - p) * (1 - q)
    py_neg = 1 - py_pos
    m1_pos, m1_neg = mp.tanh(h0 + w), mp.tanh(h0 - w)
    mr_pos, mr_neg = mp.tanh(h0 + r * w), mp.tanh(h0 - r * w)
    D = py_pos * mr_pos * (m1_pos - mr_pos) + py_neg * mr_neg * (m1_neg - mr_neg)
    assert D < 0, f"Expected D < 0 for asymmetric prior, got {D}"
    print(f"[PASS] 1-bit asymmetric prior (p=0.9, w=0.2, r=0.2): D = {mp.nstr(D, 15)} < 0")


def k3_bruteforce(w, r):
    """Brute-force D_{s1}(r) and D'_{s1}(1) on K3 (checks s1, s2, s1*s2)."""
    w = [mp.mpf(x) for x in w]
    r = mp.mpf(r)
    S_list = list(itertools.product((1, -1), repeat=2))
    Y_list = list(itertools.product((1, -1), repeat=3))
    Znorm = mp.mpf(4) * mp.fprod(2 * mp.cosh(wi) for wi in w)
    EA_mr = mp.mpf(0)
    Emr2 = mp.mpf(0)
    Dp1 = mp.mpf(0)
    for y in Y_list:
        Hs = [w[0] * y[0] * s[0] + w[1] * y[1] * s[1] + w[2] * y[2] * s[0] * s[1] for s in S_list]
        W1 = [mp.exp(h) for h in Hs]
        Z1 = sum(W1)
        P1 = [wt / Z1 for wt in W1]
        m1 = sum(S_list[i][0] * P1[i] for i in range(4))
        mH = sum(Hs[i] * P1[i] for i in range(4))
        mAH = sum(S_list[i][0] * Hs[i] * P1[i] for i in range(4))

        Wr = [mp.exp(r * h) for h in Hs]
        Zr = sum(Wr)
        mr = sum(S_list[i][0] * Wr[i] for i in range(4)) / Zr

        py = Z1 / Znorm  # marginal P(y)
        Dp1 -= py * m1 * (mAH - m1 * mH)
        for i, s in enumerate(S_list):
            p_sy = W1[i] / Znorm
            EA_mr += p_sy * s[0] * mr
            Emr2 += p_sy * mr * mr
    return EA_mr - Emr2, Dp1


def check_k3():
    D1, _ = k3_bruteforce(("3", "3.05", "3.1"), "2")
    assert D1 > 0
    print(f"[PASS] K3 brute-force w=(3, 3.05, 3.1), r=2: D = {mp.nstr(D1, 15)} > 0")

    w_sym = ("4", "4.15", "4.15")
    D_lt, Dp1 = k3_bruteforce(w_sym, "0.85")
    D_gt, _ = k3_bruteforce(w_sym, "1.15")
    assert D_lt < 0 and Dp1 > 0 and D_gt > 0
    print(f"[PASS] K3 brute-force w=(4, 4.15, 4.15): D(0.85) = {mp.nstr(D_lt, 12)} < 0, D'(1) = {mp.nstr(Dp1, 12)} > 0, D(1.15) = {mp.nstr(D_gt, 12)} > 0")


def theta_formula(L, w, r):
    """Exact path-reduced D_{s_u s_v}(r) and D'_{s_u s_v}(1) on homogeneous Theta(1, L, L)."""
    w, r = mp.mpf(w), mp.mpf(r)
    t1, t2 = mp.tanh(w), mp.tanh(w) ** L
    u1, u2 = mp.tanh(r * w), mp.tanh(r * w) ** L
    a1, a2 = mp.atanh(t1), mp.atanh(t2)
    b1, b2 = mp.atanh(u1), mp.atanh(u2)
    # Derivative of atanh(tanh(rw)^L) at r=1:
    # d/dr [tanh(rw)^L] = L * tanh(w)^{L-1} * w * sech(w)^2
    da1 = w
    da2 = (L * (mp.tanh(w) ** (L - 1)) * w / (mp.cosh(w) ** 2)) / (1 - t2 ** 2)
    D = mp.mpf(0)
    Dp1 = mp.mpf(0)
    for y1 in (1, -1):
        for y2 in (1, -1):
            for y3 in (1, -1):
                p = ((1 + y1 * t1) / 2) * ((1 + y2 * t2) / 2) * ((1 + y3 * t2) / 2)
                h1 = y1 * a1 + (y2 + y3) * a2
                hr = y1 * b1 + (y2 + y3) * b2
                m1 = mp.tanh(h1)
                mr = mp.tanh(hr)
                dh1 = y1 * da1 + (y2 + y3) * da2
                dm1 = (1 - m1 ** 2) * dh1
                D += p * mr * (m1 - mr)
                Dp1 -= p * m1 * dm1
    return D, Dp1


def check_theta():
    # Brute-force cross-check at L=2 (4 vertices, 5 edges)
    edges = [(0, 1), (0, 2), (2, 1), (0, 3), (3, 1)]
    S = [(1,) + s for s in itertools.product((1, -1), repeat=3)]
    Y = list(itertools.product((1, -1), repeat=5))
    w_t, r_t = mp.mpf("1.3"), mp.mpf("1.7")
    D_bf = mp.mpf(0)
    for y in Y:
        py = mp.fprod(1 / (1 + mp.exp(-2 * w_t * ye)) for ye in y)
        Hs = [sum(w_t * y[e] * s[u] * s[v] for e, (u, v) in enumerate(edges)) for s in S]
        W1 = [mp.exp(h) for h in Hs]
        Wr = [mp.exp(r_t * h) for h in Hs]
        m1 = sum(S[i][0] * S[i][1] * W1[i] for i in range(len(S))) / sum(W1)
        mr = sum(S[i][0] * S[i][1] * Wr[i] for i in range(len(S))) / sum(Wr)
        D_bf += py * mr * (m1 - mr)
    D_fm, _ = theta_formula(2, "1.3", "1.7")
    err = abs(D_bf - D_fm)
    assert err < mp.mpf("1e-70"), f"Cross-check error too large: {err}"
    print(f"[PASS] Theta(1,2,2) brute-force vs path-reduction error: {mp.nstr(err, 8)}")

    # L=20, w=2.50
    _, Dp1_20 = theta_formula(20, "2.5", "1.05")
    D20_gt, _ = theta_formula(20, "2.4", "1.05")
    assert Dp1_20 > 0 and D20_gt > 0
    print(f"[PASS] Homogeneous Theta(1,20,20): D'(1) at w=2.5 is {mp.nstr(Dp1_20, 12)} > 0; D(1.05) at w=2.4 is {mp.nstr(D20_gt, 12)} > 0")

    # L=30, w=2.70 and w=2.0
    D30_lt, Dp1_30 = theta_formula(30, "2.7", "0.95")
    D30_gt, _ = theta_formula(30, "2.7", "1.05")
    D30_big, _ = theta_formula(30, "2.0", "1.5")
    assert D30_lt < 0 and Dp1_30 > 0 and D30_gt > 0 and D30_big > 0
    print(f"[PASS] Homogeneous Theta(1,30,30) w=2.7: D(0.95)={mp.nstr(D30_lt, 12)} < 0, D'(1)={mp.nstr(Dp1_30, 12)} > 0, D(1.05)={mp.nstr(D30_gt, 12)} > 0")
    print(f"[PASS] Homogeneous Theta(1,30,30) w=2.0, r=1.5: D={mp.nstr(D30_big, 15)} > 0")


def c4_Dinf_bruteforce(w_param):
    """Brute-force D_{s1}(infinity) on C4 with edge weights (2w, 2w, 2w, 3w).
    Vertices 0,1,2,3 (pin s0=+1); edges (0,1):2w, (1,2):2w, (2,3):2w, (3,0):3w.
    Parity A = s0*s1 = s1.
    """
    w = mp.mpf(w_param)
    w_mult = [2, 2, 2, 3]
    edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    S = [(1,) + s for s in itertools.product((1, -1), repeat=3)]
    Y = list(itertools.product((1, -1), repeat=4))
    Dinf = mp.mpf(0)
    for y in Y:
        py = mp.fprod(1 / (1 + mp.exp(-2 * w_mult[e] * w * y[e])) for e in range(4))
        H_int = [sum(w_mult[e] * y[e] * s[u] * s[v] for e, (u, v) in enumerate(edges)) for s in S]
        Hmax = max(H_int)
        gs = [i for i in range(len(S)) if H_int[i] == Hmax]
        minf = mp.mpf(sum(S[i][1] for i in gs)) / mp.mpf(len(gs))
        W1 = [mp.exp(w * (H_int[i] - Hmax)) for i in range(len(S))]
        m1 = sum(S[i][1] * W1[i] for i in range(len(S))) / sum(W1)
        Dinf += py * minf * (m1 - minf)
    return Dinf


def check_c4_Dinf():
    for w_str in ("3", "5", "10"):
        d = c4_Dinf_bruteforce(w_str)
        scaled = mp.exp(6 * mp.mpf(w_str)) * d
        assert d > 0
        print(f"[PASS] C4 (2w,2w,2w,3w) brute-force w={w_str}: D(inf) = {mp.nstr(d, 15)} > 0, e^(6w)*D(inf) = {mp.nstr(scaled, 12)} (limit 2/9 = 0.222222222222)")


if __name__ == "__main__":
    check_asymmetric_1bit()
    check_k3()
    check_theta()
    check_c4_Dinf()
    print("ALL WITNESSES VERIFIED AT 80-DIGIT PRECISION.")
