#!/usr/bin/env python3
"""
Zero-float exact rational B-PEP verifier for Exact B-PEP Comb Records, Prefix-Sharing Deterministic-Horizon Schedules, and the Continuum-Spine Obstruction.

Checks all 7 exact rational B-PEP certificates in certs_rso5.json using ONLY
Python standard library (fractions.Fraction, integer arithmetic; parse_float disabled):
  1. comb-6block-13002   : 6-block comb (D=2),  p = 6501/5000  = 1.3002  (7 squares)
  2. comb-8block-1304    : 8-block comb (D=3),  p = 163/125    = 1.304   (10 squares)
  3. comb-12block-1308   : 12-block comb (D=5), p = 327/250    = 1.308   (16 squares)
  4. comb-14block-13085  : 14-block comb (D=6), p = 2617/2000  = 1.3085  (19 squares)
  5. comb-14block-13088  : 14-block comb (D=6), p = 818/625    = 1.3088  (19 squares)
  6. det-comb-9node-1284 : 9-node prefix det-horizon 4-block comb,
                           p = 321/250 = 1.284  (13 squares, strictly deterministic N(M))
  7. det-comb-9node-1285 : 9-node prefix det-horizon 4-block comb,
                           p = 257/200 = 1.285  (13 squares, strictly deterministic N(M))

For each certificate, verifies:
  - Topological validity (p_c < c, positive rational masses/connectors/weights, sum w_l == 1)
  - (T1) Exact path mass == 1 for every root-to-leaf path
  - (T2) Exact integer-power node bounds q_b^p_num >= m_b^p_den and strict contraction sum node_prob(b)*q_b < 1
  - Exact admissible base threshold M_base = ceil(1 / min m_b) and K verifying
    (k+1)^p_num <= K^p_num * k^p_den for all integers 1 <= k < M_base
  - (Det-horizon only) Exact multiset invariance of {m_b : b in {0} U path(l)} across all leaves
  - (C1) Exact potential cancellation sum mu_k p^(k) == p_target in Q^Nsub with mu_k >= 0
  - (C2) Exact leaf-gradient decoupling (zero off-diagonal, nonnegative diagonal s_l >= 0)
  - (C3) Exact linear-function nullspace S_K u_k == 0 in Q^mk and exact rational LDL^T
         factorization S_sub == L D L^T with strictly positive pivots D_r > 0
  - Independent raw-definition check of the simultaneous gradient-norm inequality
    C(sigma; x_in) + M^2 G_e <= 2 M (f_0 - f*) on exact rational trajectories in Q^2.

Usage:
  python3 -B verify_rso5.py --check
  python3 -B verify_rso5.py
"""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path


def _reject_float(s):
    raise RuntimeError(f"Floating-point literal rejected in exact certificate: {s}")


def _to_frac(pair):
    if not (isinstance(pair, list) and len(pair) == 2 and isinstance(pair[0], int) and isinstance(pair[1], int)):
        raise RuntimeError(f"Invalid rational pair: {pair}")
    if pair[1] <= 0:
        raise RuntimeError(f"Nonpositive denominator: {pair}")
    return Fraction(pair[0], pair[1])


def rational_ldlt(S):
    n = len(S)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        L[j][j] = Fraction(1)
        s = S[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        if s <= 0:
            raise RuntimeError(f"Nonpositive LDL^T pivot at index {j}: {float(s):.3e}")
        D[j] = s
        for i in range(j + 1, n):
            s2 = S[i][j]
            for k in range(j):
                s2 -= L[i][k] * L[j][k] * D[k]
            L[i][j] = s2 / D[j]
    # Exact reconstruction check
    for i in range(n):
        for j in range(n):
            rec = sum(L[i][k] * D[k] * L[j][k] for k in range(min(i, j) + 1))
            if rec != S[i][j]:
                raise RuntimeError(f"LDL^T reconstruction mismatch at ({i},{j})")
    return L, D


def verify_one_cert(cert):
    cid = cert["id"]
    p_num = cert["p_num"]
    p_den = cert["p_den"]
    parents = cert["parents"]
    masses_q = [_to_frac(x) for x in cert["masses"]]
    conns_q = [_to_frac(x) for x in cert["connectors"]]
    weights_q = [_to_frac(x) for x in cert["weights"]]
    q_bounds_q = [_to_frac(x) for x in cert["q_bounds"]]
    mu_q = [_to_frac(x) for x in cert["mu"]]
    M_base = cert["M_base"]
    K_q = _to_frac(cert["K"])
    det_flag = cert["deterministic_horizon"]

    Nsub = len(parents) - 1
    if parents[0] != -1:
        raise RuntimeError(f"{cid}: root parent must be -1")
    for c in range(1, Nsub + 1):
        if not (0 <= parents[c] < c):
            raise RuntimeError(f"{cid}: invalid topological parent at node {c}")
    if any(m <= 0 for m in masses_q):
        raise RuntimeError(f"{cid}: nonpositive mass")
    if conns_q[0] != 0 or any(u <= 0 for u in conns_q[1:]):
        raise RuntimeError(f"{cid}: invalid connectors")
    if any(w <= 0 for w in weights_q) or sum(weights_q) != Fraction(1):
        raise RuntimeError(f"{cid}: invalid leaf weights")
    if any(x < 0 for x in mu_q):
        raise RuntimeError(f"{cid}: negative multiplier")

    children = [[] for _ in range(Nsub + 1)]
    for c in range(1, Nsub + 1):
        children[parents[c]].append(c)
    leaves = [b for b in range(1, Nsub + 1) if len(children[b]) == 0]
    leaf_set = set(leaves)
    if len(leaves) != len(weights_q):
        raise RuntimeError(f"{cid}: leaf count mismatch")

    paths = [[] for _ in range(Nsub + 1)]
    for c in range(1, Nsub + 1):
        paths[c] = paths[parents[c]] + [c]

    # (T1) Exact path mass == 1
    S_mass = [Fraction(0)] * (Nsub + 1)
    S_mass[0] = masses_q[0]
    for c in range(1, Nsub + 1):
        S_mass[c] = S_mass[parents[c]] + conns_q[c] + masses_q[c]
    for l in leaves:
        if S_mass[l] != Fraction(1):
            raise RuntimeError(f"{cid}: leaf {l} path mass = {S_mass[l]} != 1")

    # Deterministic-horizon multiset invariance check
    if det_flag:
        ref_ms = sorted([masses_q[0]] + [masses_q[c] for c in paths[leaves[0]]])
        for l in leaves[1:]:
            ms = sorted([masses_q[0]] + [masses_q[c] for c in paths[l]])
            if ms != ref_ms:
                raise RuntimeError(f"{cid}: multiset mismatch on leaf {l}")

    # (T2) Exact rational cost contraction
    node_prob = [Fraction(0)] * (Nsub + 1)
    node_prob[0] = Fraction(1)
    for li, l in enumerate(leaves):
        for c in paths[l]:
            node_prob[c] += weights_q[li]
    for b in range(Nsub + 1):
        if q_bounds_q[b] <= 0 or q_bounds_q[b] ** p_num < masses_q[b] ** p_den:
            raise RuntimeError(f"{cid}: q_b bound failed at node {b}")
    cost_ub = sum(node_prob[b] * q_bounds_q[b] for b in range(Nsub + 1))
    if cost_ub >= Fraction(1):
        raise RuntimeError(f"{cid}: cost_ub = {float(cost_ub)} >= 1")

    # Base threshold M_base and admissible constant K
    m_min = min(masses_q)
    if M_base < math.ceil(1 / m_min):
        raise RuntimeError(f"{cid}: M_base too small")
    for k in range(1, M_base):
        if Fraction(k + 1) ** p_num > (K_q ** p_num) * (Fraction(k) ** p_den):
            raise RuntimeError(f"{cid}: K bound failed at k={k}")

    # Build exact B-PEP matrices
    t_rel = [S_mass[b] - masses_q[0] for b in range(Nsub + 1)]
    m = 2 * Nsub + 1
    def idx_y(b): return b - 1
    def idx_g(b): return Nsub + b

    p_target = [Fraction(0)] * Nsub
    S0 = [[Fraction(0)] * m for _ in range(m)]
    for li, l in enumerate(leaves):
        wl = weights_q[li]
        for c in paths[l]:
            pc = parents[c]
            cp_val = wl * 2 * (S_mass[pc] + conns_q[c])
            if pc >= 1:
                p_target[pc - 1] += cp_val
            p_target[c - 1] -= cp_val
            S0[idx_g(pc)][idx_g(pc)] += wl * (masses_q[pc] ** 2 - conns_q[c] ** 2)
        S0[idx_g(l)][idx_g(l)] -= wl * (Fraction(1) - masses_q[l] ** 2)

    ineq_p = []
    ineq_M = []
    for c in range(1, Nsub + 1):
        pc = parents[c]
        uc = conns_q[c]
        mc = masses_q[c]
        for v in range(0, Nsub + 1):
            pv = [Fraction(0)] * Nsub
            if v >= 1: pv[v - 1] += 2 * mc
            pv[c - 1] -= 2 * mc
            a1 = [Fraction(0)] * m
            if pc >= 1: a1[idx_y(pc)] += 1
            a1[idx_g(pc)] -= uc
            if v >= 1: a1[idx_y(v)] -= 1
            a2 = [Fraction(0)] * m
            if c >= 1: a2[idx_y(c)] += 1
            if v >= 1: a2[idx_y(v)] -= 1
            Mmat = [[Fraction(0)] * m for _ in range(m)]
            nz1 = [(i, val) for i, val in enumerate(a1) if val != 0]
            nz2 = [(i, val) for i, val in enumerate(a2) if val != 0]
            for i, vi in nz1:
                for j, vj in nz1:
                    Mmat[i][j] += vi * vj
            for i, vi in nz2:
                for j, vj in nz2:
                    Mmat[i][j] -= vi * vj
            Mmat[idx_g(c)][idx_g(c)] -= mc * mc
            ineq_p.append(pv)
            ineq_M.append(Mmat)

    half = Fraction(1, 2)
    for i in range(0, Nsub + 1):
        if i in leaf_set:
            continue
        for j in range(0, Nsub + 1):
            if j == i:
                continue
            pv = [Fraction(0)] * Nsub
            if j >= 1: pv[j - 1] += 1
            if i >= 1: pv[i - 1] -= 1
            Mmat = [[Fraction(0)] * m for _ in range(m)]
            gi = idx_g(i)
            if j >= 1:
                yj = idx_y(j)
                Mmat[gi][yj] -= half
                Mmat[yj][gi] -= half
            if i >= 1:
                yi = idx_y(i)
                Mmat[gi][yi] += half
                Mmat[yi][gi] += half
            ineq_p.append(pv)
            ineq_M.append(Mmat)

    n_mu = len(ineq_p)
    if len(mu_q) != n_mu:
        raise RuntimeError(f"{cid}: mu length {len(mu_q)} != {n_mu}")

    # (C1) Exact potential cancellation
    for r in range(Nsub):
        lhs = sum(mu_q[k] * ineq_p[k][r] for k in range(n_mu) if mu_q[k] != 0)
        if lhs != p_target[r]:
            raise RuntimeError(f"{cid}: C1 failed at r={r}")

    # Residual S
    S = [[S0[i][j] - sum(mu_q[k] * ineq_M[k][i][j] for k in range(n_mu) if mu_q[k] != 0)
          for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(m):
            if S[i][j] != S[j][i]:
                raise RuntimeError(f"{cid}: S not symmetric at ({i},{j})")

    # (C2) Leaf-gradient decoupling
    leaf_g_idxs = [idx_g(l) for l in leaves]
    for g in leaf_g_idxs:
        for j in range(m):
            if j == g:
                if S[g][g] < 0:
                    raise RuntimeError(f"{cid}: negative leaf diag at {g}")
            else:
                if S[g][j] != 0:
                    raise RuntimeError(f"{cid}: nonzero leaf off-diag at ({g},{j})")

    # (C3) Nullspace + exact LDL^T
    K_idx = [k for k in range(m) if k not in leaf_g_idxs]
    mk = len(K_idx)
    u_lin = [-t_rel[b] for b in range(1, Nsub + 1)] + [Fraction(1)] * (Nsub + 1)
    u_k = [u_lin[k] for k in K_idx]
    for a in range(mk):
        val = sum(S[K_idx[a]][K_idx[b]] * u_k[b] for b in range(mk))
        if val != 0:
            raise RuntimeError(f"{cid}: nullspace failed at {a}")

    S_sub = [[S[K_idx[a]][K_idx[b]] for b in range(mk - 1)] for a in range(mk - 1)]
    L, D = rational_ldlt(S_sub)
    min_D = min(D)
    print(f"  [OK] {cid:20s}: p={p_num}/{p_den}={p_num/p_den:.6f}, cost_ub={float(cost_ub):.8f}<1, "
          f"M_base={M_base:2d}, K={K_q}, sq={len(D):2d}, min_D={float(min_D):.3e}, det={det_flag}")


def verify_gradient_transfer_raw():
    """Exact rational Q^2 check of the simultaneous gradient-norm transfer lemma (thm:bpep-grad-transfer)."""
    # 1-smooth convex quadratic f(x1, x2) = (1/2)*lam1*x1^2 + (1/2)*lam2*x2^2 with 0 < lam1, lam2 <= 1
    lam = (Fraction(1, 3), Fraction(4, 5))
    x0 = (Fraction(7, 2), Fraction(-5, 3))
    steps = [Fraction(3, 5), Fraction(7, 4), Fraction(2, 3), Fraction(5, 4)]
    M = Fraction(1) + sum(steps)

    xs = [x0]
    for h in steps:
        x = xs[-1]
        g = (lam[0] * x[0], lam[1] * x[1])
        xs.append((x[0] - h * g[0], x[1] - h * g[1]))

    def fval(x):
        return Fraction(1, 2) * (lam[0] * x[0] ** 2 + lam[1] * x[1] ** 2)
    def gval(x):
        return (lam[0] * x[0], lam[1] * x[1])
    def n2(v):
        return v[0] ** 2 + v[1] ** 2

    fe = fval(xs[-1])
    ge = gval(xs[-1])
    Ge = n2(ge)
    # Signed credit C(sigma; x_0)
    C = Fraction(0)
    for i, h in enumerate(steps):
        fi = fval(xs[i])
        Gi = n2(gval(xs[i]))
        C += h * (2 * (fi - fe) + (1 - h) * Gi)
    C -= M * (M - 1) * Ge

    # Exact identity at (v, w) = (y_0, p_0):
    f0 = fval(xs[0])
    g0 = gval(xs[0])
    G0 = n2(g0)
    y0 = (xs[0][0] - g0[0], xs[0][1] - g0[1])
    p0 = f0 - Fraction(1, 2) * G0
    ye = (xs[-1][0] - ge[0], xs[-1][1] - ge[1])
    pe = fe - Fraction(1, 2) * Ge
    I_block = n2((xs[0][0] - y0[0], xs[0][1] - y0[1])) - n2((ye[0] - y0[0], ye[1] - y0[1])) - 2 * M * (pe - p0) - M * M * Ge - C
    if I_block < 0:
        raise RuntimeError(f"I_block < 0: {I_block}")
    # Check C + M^2 * G_e <= 2 * M * (f_0 - f*)
    lhs = C + M * M * Ge
    rhs = 2 * M * f0
    if lhs > rhs:
        raise RuntimeError(f"Gradient transfer failed: {lhs} > {rhs}")
    print(f"  [OK] Raw Q^2 gradient-transfer check: I_block={float(I_block):.6f}>=0, C+M^2*G_e={float(lhs):.6f} <= 2*M*f_0={float(rhs):.6f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="Fast zero-float exact rational verification")
    args = ap.parse_args()

    cert_path = Path(__file__).parent / "certs_rso5.json"
    with open(cert_path, "r") as f:
        certs = json.load(f, parse_float=_reject_float)

    print("=== Zero-Float Exact Rational B-PEP Verification ===")
    for cert in certs:
        verify_one_cert(cert)
    verify_gradient_transfer_raw()
    print("\nALL EXACT RATIONAL B-PEP CHECKS PASSED.")


if __name__ == "__main__":
    main()
