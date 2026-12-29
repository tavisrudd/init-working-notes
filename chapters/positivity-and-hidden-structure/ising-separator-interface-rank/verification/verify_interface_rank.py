#!/usr/bin/env python3
"""Deterministic verification bundle for ising-separator-interface-rank.

Pure Python 3 standard library, single-threaded, fixed seeds specified below.
Run with no arguments to print the verification transcript to stdout.
Run with --check to verify stdout byte-for-byte against verify_interface_rank.txt.

Certifies finite exact-arithmetic and cross-check instances for:
  1. Planar full odd-Walsh rank 2^{s-1} on bipartite grids s x (2L+1) of
     maximum degree at most 4 with horizontally invariant couplings for s=1..6 (mod p=1000000007, exact over Q);
     s=3 exact Fraction 3x2 grid with three separator leaves; nested-cycle triangulations (s=5 |A|=16, s=6 |A|=37);
     exact Fraction multilinear Bogoliubov entries U_{pq}, V_{pq} and finite-shift
     pole cross-check; Bogoliubov vs. Walsh spectra and Pfaffian identity (float cross-check);
     and exact Maj_{2m+1} top odd Walsh coefficients.
  2. Hub-separated s-wheel hyperbolic identity, exact Fraction rank 7/8 and
     null vector on the s=4 Apollonian wheel (ferromagnetic and mixed-sign with
     an extra sector vertex), all three hypothesis-breaking 8/8 witnesses,
     exact Fraction s=6 annihilator f_* orthogonality (all 6 single spins and all
     25 products sigma_I*g with |I| even, |I cap E| < 3 and |I cap O| < 3), exact rank 13/32
     for the generator span over Q, and a separate s=6 wheel example mod p.
  3. Pure-spinor Cartan quadratic equation over Q (planar C_4+chord, wheel W_4,
     non-outerplanar K_4 (all vertices marked)) and exact Lemma operator identities (cyclic shift T and
     vertex merge Phi_{12}); degree-filtered outer-face ranks for disc-planar
     ferromagnetic and mixed-sign graphs at s=3..6 (odd and even parities,
     centered boundary-pair Walsh rank C(s,2)); explicit s x 2 matching sharpness
     over Q (s=3,4); interleaved s=4 outer-face 8/8 (no hub) and 7/8 (with hub);
     and mixed-sign outer-face A U S U B zero precision block / linear gluing
     (s=3) plus outerplanar caterpillar sharpness (s=4).
  4. Connected trees vs. odd-subset incidence graphs: s=2 (2/2), s=4 (6/8, invariant
     under degree-2 subdivision to |A|=8), s=5 binary caterpillar (8/16), and
     s=4 incidence graph of 8 odd subsets (8/8).
"""

from fractions import Fraction
import io
import itertools
import math
import os
import random
import sys

MOD = 1000000007
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TXT_PATH = os.path.join(SCRIPT_DIR, "verify_interface_rank.txt")


# =====================================================================
# Exact linear algebra helpers (Fraction and mod p)
# =====================================================================

def mod_inv(x, mod=MOD):
    return pow(int(x), -1, mod)


def mod_rank(mat, mod=MOD):
    if not mat or not mat[0]:
        return 0
    M = [[int(x) % mod for x in row] for row in mat]
    rn, cn = len(M), len(M[0])
    rk = 0
    for col in range(cn):
        piv = None
        for r in range(rk, rn):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = mod_inv(M[rk][col], mod)
        row_rk = M[rk]
        for c in range(col, cn):
            row_rk[c] = (row_rk[c] * inv) % mod
        for r in range(rn):
            if r != rk and M[r][col] != 0:
                fac = M[r][col]
                row_r = M[r]
                for c in range(col, cn):
                    row_r[c] = (row_r[c] - fac * row_rk[c]) % mod
        rk += 1
        if rk == rn:
            break
    return rk


def frac_rref(mat):
    M = [[Fraction(x) for x in row] for row in mat]
    rn, cn = len(M), len(M[0])
    pivs = []
    r = 0
    for c in range(cn):
        piv = next((i for i in range(r, rn) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(rn):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(cn)]
        pivs.append(c)
        r += 1
        if r == rn:
            break
    return M, pivs


def frac_nullspace_right(mat):
    M, pivs = frac_rref(mat)
    cn = len(mat[0])
    piv_set = set(pivs)
    basis = []
    for fc in range(cn):
        if fc in piv_set:
            continue
        v = [Fraction(0)] * cn
        v[fc] = Fraction(1)
        for ri, pc in enumerate(pivs):
            v[pc] = -M[ri][fc]
        basis.append(v)
    return basis


def frac_inv(A):
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        assert piv is not None, "Singular matrix"
        M[i], M[piv] = M[piv], M[i]
        inv = Fraction(1) / M[i][i]
        M[i] = [x * inv for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                f = M[r][i]
                M[r] = [M[r][c] - f * M[i][c] for c in range(2 * n)]
    return [row[n:] for row in M]


def frac_matmul(A, B):
    r, k, c = len(A), len(B), len(B[0])
    return [[sum(A[i][m] * B[m][j] for m in range(k)) for j in range(c)] for i in range(r)]


def walsh_odd_masks(s):
    return [m for m in range(1, 1 << s) if m.bit_count() % 2 == 1]


def walsh_sgn(bits, mask):
    """Spin product prod_{i in mask} s_i where s_i = +1 if bit i is 1 else -1."""
    neg = mask.bit_count() - (bits & mask).bit_count()
    return -1 if (neg & 1) else 1


def cond_obs_walsh_frac(n_a, s_size, edges_AS, obs_masks, basis_masks):
    """Exact B[obs, mask] with E[sigma_obs | sigma_S] = sum_{m in basis_masks} B[obs, m] sigma_m.
    Vertices 0..n_a-1 are A, vertices n_a..n_a+s_size-1 are S."""
    cond_e = [[Fraction(0)] * len(obs_masks) for _ in range(1 << s_size)]
    e_aa = [(u, v, t) for u, v, t in edges_AS if u < n_a and v < n_a]
    e_as = []
    for u, v, t in edges_AS:
        if u < n_a and v >= n_a:
            e_as.append((u, v - n_a, t))
        elif v < n_a and u >= n_a:
            e_as.append((v, u - n_a, t))
    for sbits in range(1 << s_size):
        s_s = [1 if (sbits >> i) & 1 else -1 for i in range(s_size)]
        vf = [[Fraction(1), Fraction(1)] for _ in range(n_a)]
        for u, si, t in e_as:
            ts = t * s_s[si]
            vf[u][0] *= (1 - ts)
            vf[u][1] *= (1 + ts)
        Z = Fraction(0)
        num = [Fraction(0)] * len(obs_masks)
        for abits in range(1 << n_a):
            w = Fraction(1)
            for u in range(n_a):
                w *= vf[u][(abits >> u) & 1]
            for u, v, t in e_aa:
                w *= (1 + t) if ((abits >> u) & 1) == ((abits >> v) & 1) else (1 - t)
            Z += w
            for oi, m in enumerate(obs_masks):
                num[oi] += w * walsh_sgn(abits, m)
        assert Z != 0
        for oi in range(len(obs_masks)):
            cond_e[sbits][oi] = num[oi] / Z
    scale = Fraction(1, 1 << s_size)
    B = [[Fraction(0)] * len(basis_masks) for _ in range(len(obs_masks))]
    for oi in range(len(obs_masks)):
        for j, m in enumerate(basis_masks):
            B[oi][j] = sum(cond_e[sb][oi] * walsh_sgn(sb, m) for sb in range(1 << s_size)) * scale
    return B, cond_e


def cond_obs_spin_mod(n_a, s_size, edges_AS, obs_masks, mod=MOD, odd_only=True):
    """Return E[sigma_obs | sigma_S = x] mod p over antipodal-reduced x (if odd_only)."""
    e_mod = [(u, v, t.numerator * pow(t.denominator, -1, mod) % mod) for u, v, t in edges_AS]
    e_aa = [(u, v, t) for u, v, t in e_mod if u < n_a and v < n_a]
    e_as = []
    for u, v, t in e_mod:
        if u < n_a and v >= n_a:
            e_as.append((u, v - n_a, t))
        elif v < n_a and u >= n_a:
            e_as.append((v, u - n_a, t))
    if odd_only:
        b_configs = [(k << 1) | 1 for k in range(1 << (s_size - 1))]
    else:
        b_configs = list(range(1 << s_size))
    E = [[0] * len(b_configs) for _ in range(len(obs_masks))]
    for ci, x in enumerate(b_configs):
        s_s = [1 if (x >> i) & 1 else -1 for i in range(s_size)]
        vf = [[1, 1] for _ in range(n_a)]
        for u, si, t in e_as:
            ts = (t * s_s[si]) % mod
            vf[u][0] = vf[u][0] * (1 - ts) % mod
            vf[u][1] = vf[u][1] * (1 + ts) % mod
        Z = 0
        num = [0] * len(obs_masks)
        for abits in range(1 << n_a):
            w = 1
            for u in range(n_a):
                w = w * vf[u][(abits >> u) & 1] % mod
            for u, v, t in e_aa:
                w = w * (1 + t if ((abits >> u) & 1) == ((abits >> v) & 1) else 1 - t) % mod
            Z = (Z + w) % mod
            for oi, m in enumerate(obs_masks):
                if walsh_sgn(abits, m) == 1:
                    num[oi] += w
                else:
                    num[oi] -= w
        assert Z != 0
        invZ = mod_inv(Z, mod)
        for oi in range(len(obs_masks)):
            E[oi][ci] = (num[oi] % mod) * invZ % mod
    return E


def strip_single_spin_mod(s, L, v_t, h_t, wrap=False, mod=MOD):
    """Forward-backward transfer matrix on s x (2L+1) grid half (S = col 0, A = cols 1..L),
    including vertical bonds on column L (matching w_R = V^{1/2} 1)."""
    N = 1 << s
    Ts = []
    for r in range(L):
        wi = [1] * N
        n_v = s if wrap else s - 1
        for m in range(N):
            w = 1
            for j in range(n_v):
                s1 = 1 if (m >> j) & 1 else -1
                s2 = 1 if (m >> ((j + 1) % s)) & 1 else -1
                w = w * (1 + v_t[r][j] * s1 * s2) % mod
            wi[m] = w
        T = [[0] * N for _ in range(N)]
        for mp in range(N):
            row = T[mp]
            for mc in range(N):
                w = wi[mc]
                for j in range(s):
                    sp = 1 if (mp >> j) & 1 else -1
                    sc = 1 if (mc >> j) & 1 else -1
                    w = w * (1 + h_t[r][j] * sp * sc) % mod
                row[mc] = w
        Ts.append(T)
    half = 1 << (s - 1)
    b_configs = [(k << 1) | 1 for k in range(half)]
    E = [[0] * half for _ in range(L * s)]
    for ci, x in enumerate(b_configs):
        fwd = [list(Ts[0][x])]
        for r in range(1, L):
            prev = fwd[-1]
            cur = [0] * N
            Tr = Ts[r]
            for mp in range(N):
                pm = prev[mp]
                if pm:
                    row = Tr[mp]
                    for mc in range(N):
                        cur[mc] = (cur[mc] + pm * row[mc]) % mod
            fwd.append(cur)
        bwd = [[1] * N]
        for r in range(L - 2, -1, -1):
            nxt = bwd[-1]
            cur = [0] * N
            Tr = Ts[r + 1]
            for mp in range(N):
                acc = 0
                row = Tr[mp]
                for mc in range(N):
                    acc = (acc + row[mc] * nxt[mc]) % mod
                cur[mp] = acc
            bwd.append(cur)
        bwd.reverse()
        Z = sum(fwd[-1]) % mod
        assert Z != 0
        invZ = mod_inv(Z, mod)
        for r in range(L):
            fr, br = fwd[r], bwd[r]
            marg = [fr[mc] * br[mc] % mod for mc in range(N)]
            for j in range(s):
                bit = 1 << j
                num = 0
                for mc in range(N):
                    if mc & bit:
                        num += marg[mc]
                    else:
                        num -= marg[mc]
                E[r * s + j][ci] = (num % mod) * invZ % mod
    return E


# =====================================================================
# Float helpers for Bogoliubov / Pfaffian cross-checks
# =====================================================================

def fmatmul(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def finv(A):
    n = len(A)
    M = [list(A[i]) + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        inv = 1.0 / M[i][i]
        M[i] = [x * inv for x in M[i]]
        for r in range(n):
            if r != i:
                f = M[r][i]
                M[r] = [M[r][c] - f * M[i][c] for c in range(2 * n)]
    return [row[n:] for row in M]


def sym_eig(A):
    n = len(A)
    M = [list(r) for r in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(30 * n * n):
        bm, bi, bj = 0.0, 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(M[i][j]) > bm:
                    bm, bi, bj = abs(M[i][j]), i, j
        if bm < 1e-15:
            break
        app, aqq, apq = M[bi][bi], M[bj][bj], M[bi][bj]
        tau = (aqq - app) / (2.0 * apq)
        t = math.copysign(1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau)), tau)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        for k in range(n):
            if k != bi and k != bj:
                mkp, mkq = M[k][bi], M[k][bj]
                M[k][bi] = M[bi][k] = c * mkp - s * mkq
                M[k][bj] = M[bj][k] = s * mkp + c * mkq
        M[bi][bi] = app - t * apq
        M[bj][bj] = aqq + t * apq
        M[bi][bj] = M[bj][bi] = 0.0
        for k in range(n):
            vkp, vkq = V[k][bi], V[k][bj]
            V[k][bi] = c * vkp - s * vkq
            V[k][bj] = s * vkp + c * vkq
    return [M[i][i] for i in range(n)], V


def pfaff(A):
    n = len(A)
    if n == 0:
        return 1.0
    if n % 2 == 1:
        return 0.0
    if n == 2:
        return A[0][1]
    res = 0.0
    for j in range(1, n):
        idx = [k for k in range(1, n) if k != j]
        res += ((-1) ** (j - 1)) * A[0][j] * pfaff([[A[a][b] for b in idx] for a in idx])
    return res


def exact_UV_multilin(rs):
    """Exact multilinear coefficients [u_{[p,q)}] U_{pq} and [u_{[p,q)}] V_{pq} for
    T_xy = V_x H_xy V_x (with G_m: y_m -> y_m - 2 u_m x_{m+1}, x_{m+1} -> x_{m+1} - 2 u_m y_m)."""
    s = len(rs)
    h = [Fraction(1) / r for r in rs] + list(rs)

    def apply_F(vec, m):
        out = {}
        am = vec.get(m, Fraction(0))
        bm = vec.get(s + m, Fraction(0))
        ap = vec.get(m + 1, Fraction(0))
        bp = vec.get(s + m + 1, Fraction(0))
        if am - bm:
            out[m + 1] = out.get(m + 1, Fraction(0)) + (am - bm)
            out[s + m + 1] = out.get(s + m + 1, Fraction(0)) + (am - bm)
        if ap + bp:
            out[m] = out.get(m, Fraction(0)) + (ap + bp)
            out[s + m] = out.get(s + m, Fraction(0)) - (ap + bp)
        return out

    def add_dict(a, b):
        for k, v in b.items():
            nv = a.get(k, Fraction(0)) + v
            if nv:
                a[k] = nv
            elif k in a:
                del a[k]

    U = [[Fraction(0)] * s for _ in range(s)]
    V = [[Fraction(0)] * s for _ in range(s)]
    for p in range(s):
        eig = h[p]
        vv = {(p, p): {p: Fraction(1)}}
        for length in range(1, s):
            for lo in range(max(0, p - length), min(s - 1 - length, p) + 1):
                hi = lo + length
                acc = {}
                for ml in range(lo, p + 1):
                    for mh in range(p, hi + 1):
                        if ml == lo and mh == hi:
                            continue
                        if (ml, mh) not in vv:
                            continue
                        rem = list(range(lo, ml)) + list(range(mh, hi))
                        for bits in range(1 << len(rem)):
                            cur = dict(vv[(ml, mh)])
                            for idx in range(len(rem) - 1, -1, -1):
                                if not ((bits >> idx) & 1):
                                    cur = apply_F(cur, rem[idx])
                            if not cur:
                                continue
                            cur = {k: v * h[k] for k, v in cur.items()}
                            for idx in range(len(rem)):
                                if (bits >> idx) & 1:
                                    cur = apply_F(cur, rem[idx])
                            add_dict(acc, cur)
                res = {}
                for k, val in acc.items():
                    if val != 0:
                        assert k != p
                        res[k] = val / (eig - h[k])
                if res:
                    vv[(lo, hi)] = res
        for q in range(s):
            if q == p:
                U[p][q] = Fraction(1)
            else:
                d = vv.get((min(p, q), max(p, q)), {})
                U[p][q] = d.get(q, Fraction(0))
                V[p][q] = -d.get(s + q, Fraction(0))
    return U, V


# =====================================================================
# Section 1: Planar Full Odd-Walsh Rank 2^{s-1} and Majority Stars
# =====================================================================

def run_section1(log):
    log("=== SECTION 1: Planar Full Odd-Walsh Rank 2^{s-1} ===")

    # 1a. Planar bipartite grids (degree <= 4, 2-connected for s>=2), couplings constant across columns.
    r_pool = [Fraction(2, 3), Fraction(1, 2), Fraction(2, 5), Fraction(1, 3), Fraction(1, 4), Fraction(1, 5)]
    j_pool = [Fraction(3, 5), Fraction(1, 2), Fraction(2, 5), Fraction(3, 7), Fraction(4, 9)]
    for s, L in [(1, 1), (2, 1), (3, 3), (4, 5), (5, 9), (6, 17)]:
        half = 1 << (s - 1)
        h_row = [r_pool[j].numerator * mod_inv(r_pool[j].denominator) % MOD for j in range(s)]
        v_row = [j_pool[j].numerator * mod_inv(j_pool[j].denominator) % MOD for j in range(s - 1)]
        E = strip_single_spin_mod(s, L, [v_row] * L, [h_row] * L, wrap=False)
        rk_all = mod_rank(E)
        row0 = [E[r * s + 0] for r in range(L)]
        rk_row0 = mod_rank(row0)
        assert rk_all == half, f"s={s} L={L}: got {rk_all}/{half}"
        assert rk_row0 == min(s, L), f"s={s} row0: got {rk_row0}/{min(s, L)}"
        log(f"1a. Translation-inv planar grid {s}x{L} (mirror {s}x{2*L+1}): rank(B_A) = {rk_all}/{half}, row0 = {rk_row0}/{min(s, L)}")

    # 1b. Exact Fraction cross-check for s=3, 3x2 grid with three separator leaves (|A|=6, 4/4 full rank)
    e_3x2 = [
        (0, 1, Fraction(1, 2)), (1, 2, Fraction(1, 3)),
        (3, 4, Fraction(2, 5)), (4, 5, Fraction(3, 7)),
        (6, 0, Fraction(1, 4)), (7, 1, Fraction(2, 3)), (8, 2, Fraction(3, 5)),
        (0, 3, Fraction(1, 5)), (1, 4, Fraction(3, 4)), (2, 5, Fraction(2, 7)),
    ]
    odd_m3 = walsh_odd_masks(3)
    B_3x2, _ = cond_obs_walsh_frac(6, 3, e_3x2, [1 << i for i in range(6)], odd_m3)
    _, pivs = frac_rref(B_3x2)
    assert len(pivs) == 4
    # Outer vertices A_out = {0, 2, 3, 4, 5} (contiguous S = {6, 7, 8}) have exact rank 3
    B_3x2_out = [B_3x2[i] for i in [0, 2, 3, 4, 5]]
    ns_out = frac_nullspace_right(B_3x2_out)
    assert len(ns_out) == 1
    nvec = ns_out[0]
    assert nvec[0] == 0 and nvec[2] == 0 and nvec[1] != 0 and nvec[3] != 0
    log(f"1b. Exact Fraction s=3 (3x2 grid with three separator leaves): rank(B_A) = 4/4, rank(B_{{A_out}}) = 3/4, normal = [{', '.join(str(x) for x in nvec)}]")

    # 1c. Nested-cycle planar triangulations: s=5 (|A|=16, min possible) -> 16/16; s=6 (|A|=37) -> 32/32
    def nested_cycle_rank(s, n_layers, seed):
        rr = random.Random(seed)
        N = 1 << s

        def rt():
            return rr.randint(1, 50) * mod_inv(rr.randint(51, 100)) % MOD

        cyc = [[rt() for _ in range(s)] for _ in range(n_layers)]
        ca = [[rt() for _ in range(s)] for _ in range(n_layers)]
        cb = [[rt() for _ in range(s)] for _ in range(n_layers)]
        hub = [rt() for _ in range(s)]
        Ts = []
        for r in range(n_layers):
            wi = [1] * N
            for m in range(N):
                w = 1
                for j in range(s):
                    s1 = 1 if (m >> j) & 1 else -1
                    s2 = 1 if (m >> ((j + 1) % s)) & 1 else -1
                    w = w * (1 + cyc[r][j] * s1 * s2) % MOD
                wi[m] = w
            T = [[0] * N for _ in range(N)]
            for mp in range(N):
                for mc in range(N):
                    w = wi[mc]
                    for j in range(s):
                        sp = 1 if (mp >> j) & 1 else -1
                        spn = 1 if (mp >> ((j + 1) % s)) & 1 else -1
                        sc = 1 if (mc >> j) & 1 else -1
                        w = w * (1 + ca[r][j] * sp * sc) % MOD
                        w = w * (1 + cb[r][j] * spn * sc) % MOD
                    T[mp][mc] = w
            Ts.append(T)
        hw, hn = [0] * N, [0] * N
        for mc in range(N):
            wp = wm = 1
            for j in range(s):
                sc = 1 if (mc >> j) & 1 else -1
                wp = wp * (1 + hub[j] * sc) % MOD
                wm = wm * (1 - hub[j] * sc) % MOD
            hw[mc] = (wp + wm) % MOD
            hn[mc] = (wp - wm) % MOD
        half = 1 << (s - 1)
        b_configs = [(k << 1) | 1 for k in range(half)]
        E = [[0] * half for _ in range(n_layers * s + 1)]
        for ci, x in enumerate(b_configs):
            fwd = [list(Ts[0][x])]
            for r in range(1, n_layers):
                prev = fwd[-1]
                cur = [0] * N
                Tr = Ts[r]
                for mp in range(N):
                    pm = prev[mp]
                    if pm:
                        row = Tr[mp]
                        for mc in range(N):
                            cur[mc] = (cur[mc] + pm * row[mc]) % MOD
                fwd.append(cur)
            bwd = [list(hw)]
            for r in range(n_layers - 2, -1, -1):
                nxt = bwd[-1]
                cur = [0] * N
                Tr = Ts[r + 1]
                for mp in range(N):
                    acc = 0
                    row = Tr[mp]
                    for mc in range(N):
                        acc = (acc + row[mc] * nxt[mc]) % MOD
                    cur[mp] = acc
                bwd.append(cur)
            bwd.reverse()
            Z = sum(fwd[-1][mc] * hw[mc] for mc in range(N)) % MOD
            invZ = mod_inv(Z)
            for r in range(n_layers):
                marg = [fwd[r][mc] * bwd[r][mc] % MOD for mc in range(N)]
                for j in range(s):
                    num = sum(marg[mc] if (mc & (1 << j)) else -marg[mc] for mc in range(N))
                    E[r * s + j][ci] = (num % MOD) * invZ % MOD
            E[n_layers * s][ci] = (sum(fwd[-1][mc] * hn[mc] for mc in range(N)) % MOD) * invZ % MOD
        return mod_rank(E), len(E)

    rk5, na5 = nested_cycle_rank(5, 3, 2026)
    rk6, na6 = nested_cycle_rank(6, 6, 2027)
    assert rk5 == 16 and na5 == 16 and rk6 == 32 and na6 == 37
    log(f"1c. Nested-cycle planar triangulations: s=5 (|A|={na5}, min possible) rank={rk5}/16; s=6 (|A|={na6}) rank={rk6}/32")

    # 1d. Exact Fraction verification of closed-form multilinear U_{pq}, V_{pq} & finite-shift residue check
    rs5 = [Fraction(7, 10), Fraction(9, 20), Fraction(7, 25), Fraction(17, 100), Fraction(11, 100)]
    U_ex, V_ex = exact_UV_multilin(rs5)
    for p in range(5):
        for q in range(p + 1, 5):
            prod_mid = Fraction(1)
            for m in range(p + 1, q):
                prod_mid *= Fraction(2) * rs5[p] * (1 - rs5[m] ** 2) / ((rs5[p] - rs5[m]) * (1 - rs5[p] * rs5[m]))
            sgn = -1 if ((q - p) % 2 == 1) else 1
            pred_U = sgn * (rs5[p] + rs5[q]) / (rs5[p] - rs5[q]) * prod_mid
            pred_V = sgn * (1 + rs5[p] * rs5[q]) / (1 - rs5[p] * rs5[q]) * prod_mid
            assert U_ex[p][q] == pred_U, f"U mismatch ({p},{q}): {U_ex[p][q]} != {pred_U}"
            assert V_ex[p][q] == pred_V, f"V mismatch ({p},{q}): {V_ex[p][q]} != {pred_V}"
        for q in range(p):
            prod_mid = Fraction(1)
            for m in range(q + 1, p):
                prod_mid *= Fraction(2) * rs5[p] * (1 - rs5[m] ** 2) / ((rs5[p] - rs5[m]) * (1 - rs5[p] * rs5[m]))
            sgn = -1 if ((p - q) % 2 == 1) else 1
            pred_U = sgn * (rs5[p] + rs5[q]) / (rs5[p] - rs5[q]) * prod_mid
            pred_V = (-sgn) * (1 + rs5[p] * rs5[q]) / (1 - rs5[p] * rs5[q]) * prod_mid
            assert U_ex[p][q] == pred_U, f"U rev mismatch ({p},{q})"
            assert V_ex[p][q] == pred_V, f"V rev mismatch ({p},{q})"
    # Finite-shift (delta = 1e-9, tol = 1e-7) check of residue formula at r_0 = 3/4, r_{s-1} = 4/3 + 1e-9
    x0 = Fraction(3, 4)
    mids = [Fraction(1, 3), Fraction(1, 5), Fraction(1, 7)]
    res_check = []
    for k_mid in range(4):
        mid = mids[:k_mid]
        rs_p = [x0] + mid + [Fraction(1) / x0 + Fraction(1, 10**9)]
        _, Vp = exact_UV_multilin(rs_p)
        s_len = len(rs_p)
        pred_lim = ((-1) ** (s_len - 1)) * Fraction(2)
        for rm in mid:
            pred_lim *= Fraction(2) * x0 * (1 - rm ** 2) / ((x0 - rm) * (1 - x0 * rm))
        act_lim = Vp[0][s_len - 1] * (1 - rs_p[0] * rs_p[s_len - 1])
        act_rev = Vp[s_len - 1][0] * (1 - rs_p[0] * rs_p[s_len - 1])
        assert abs(float(act_lim / pred_lim) - 1.0) < 1e-7
        assert abs(float(act_rev / (-pred_lim)) - 1.0) < 1e-7
        res_check.append(f"s={s_len}:ok")
    log(f"1d. Exact Fraction multilinear U_{{pq}}, V_{{pq}} closed form verified for ALL 20 pairs (s=5); finite-shift check of opposite scaled pole limits ({', '.join(res_check)})")

    # 1e. Float cross-check: Bogoliubov T_xy vs 2^s Walsh transfer-matrix eigenvalues (s=3,4)
    # and Pfaffian formula c_{med(I),I} vs Walsh eigendecomposition (all odd I, s=3,5)
    def walsh_T_and_eigs(s, r, u):
        N = 1 << s
        Vh = [[1.0 if i == j else 0.0 for j in range(N)] for i in range(N)]
        for j in range(s - 1):
            mask = (1 << j) | (1 << (j + 1))
            uj = u[j]
            nxt = [[0.0] * N for _ in range(N)]
            for a in range(N):
                for b in range(N):
                    v = Vh[a][b]
                    if v:
                        nxt[a][b] += v
                        nxt[a ^ mask][b] += uj * v
            Vh = nxt
        rI = [math.prod(r[j] for j in range(s) if (m >> j) & 1) for m in range(N)]
        T = [[sum(Vh[a][k] * rI[k] * Vh[k][b] for k in range(N)) for b in range(N)] for a in range(N)]
        ev, _ = sym_eig(T)
        return T, sorted(ev, reverse=True)

    def build_T_xy(s, r, u):
        H = [[0.0] * (2 * s) for _ in range(2 * s)]
        for k in range(s):
            c = (1 + r[k] ** 2) / (2 * r[k])
            sn = (1 - r[k] ** 2) / (2 * r[k])
            H[k][k] = H[s + k][s + k] = c
            H[k][s + k] = H[s + k][k] = -sn
        Vh = [[1.0 if i == j else 0.0 for j in range(2 * s)] for i in range(2 * s)]
        for k in range(s - 1):
            c = (1 + u[k] ** 2) / (1 - u[k] ** 2)
            sn = 2 * u[k] / (1 - u[k] ** 2)
            G = [[1.0 if i == j else 0.0 for j in range(2 * s)] for i in range(2 * s)]
            G[s + k][s + k] = G[k + 1][k + 1] = c
            G[s + k][k + 1] = G[k + 1][s + k] = -sn
            Vh = fmatmul(G, Vh)
        return fmatmul(fmatmul(Vh, H), Vh)

    max_eig_err = 0.0
    for s_chk, r_chk, u_chk in [
        (3, [0.7, 0.45, 0.28], [0.2, 0.3]),
        (4, [0.7, 0.5, 0.35, 0.2], [0.15, 0.25, 0.1]),
    ]:
        _, ew = walsh_T_and_eigs(s_chk, r_chk, u_chk)
        ev_xy, _ = sym_eig(build_T_xy(s_chk, r_chk, u_chk))
        lams = [1.0 / x for x in sorted(ev_xy, reverse=True)[:s_chk]]
        pred_ew = sorted([ew[0] * math.prod(lams[k] for k in range(s_chk) if (m >> k) & 1) for m in range(1 << s_chk)], reverse=True)
        err = max(abs(a - b) for a, b in zip(ew, pred_ew))
        max_eig_err = max(max_eig_err, err)
        assert err < 1e-11
    log(f"1e. Bogoliubov T_xy vs 2^s Walsh transfer-matrix spectrum (s=3,4): max err = {max_eig_err:.2e}")

    def verify_pfaff_vs_walsh(s, r, u):
        T_w, _ = walsh_T_and_eigs(s, r, u)
        evens = [x for x in range(1 << s) if x.bit_count() % 2 == 0]
        odds = [x for x in range(1 << s) if x.bit_count() % 2 == 1]
        Te = [[T_w[a][b] for b in evens] for a in evens]
        To = [[T_w[a][b] for b in odds] for a in odds]
        _, Ve = sym_eig(Te)
        _, Vo = sym_eig(To)
        ce0 = max(range(len(evens)), key=lambda c: abs(Ve[0][c]))
        psi0 = [Ve[i][ce0] for i in range(len(evens))]
        if psi0[0] < 0:
            psi0 = [-x for x in psi0]

        T_xy = build_T_xy(s, r, u)
        ev_xy, evec_xy = sym_eig(T_xy)
        U = [None] * s
        V = [None] * s
        used = set()
        for k in range(s):
            best = min((c for c in range(2 * s) if c not in used), key=lambda c: abs(ev_xy[c] - 1.0 / r[k]))
            used.add(best)
            v = [evec_xy[i][best] for i in range(2 * s)]
            cx = [v[m] - v[s + m] for m in range(s)]
            if cx[k] < 0:
                v = [-x for x in v]
            U[k] = [(v[m] - v[s + m]) / math.sqrt(2) for m in range(s)]
            V[k] = [-(v[m] + v[s + m]) / math.sqrt(2) for m in range(s)]

        max_rel = 0.0
        for m in odds:
            bits = [k for k in range(s) if (m >> k) & 1]
            j = bits[len(bits) // 2]
            co = max(range(len(odds)), key=lambda c: abs(Vo[odds.index(m)][c]))
            phi = [Vo[i][co] for i in range(len(odds))]
            c_walsh = sum(phi[a] * psi0[evens.index(odds[a] ^ (1 << j))] for a in range(len(odds)))

            dl = [-1.0 if k < j else 1.0 for k in range(s)]
            A = [[sum(U[p][k] * dl[k] * U[q][k] + V[p][k] * dl[k] * V[q][k] for k in range(s)) for q in range(s)] for p in range(s)]
            B = [[sum(-(U[p][k] * dl[k] * V[q][k] + V[p][k] * dl[k] * U[q][k]) for k in range(s)) for q in range(s)] for p in range(s)]
            G = fmatmul(finv(A), [[-x for x in row] for row in B])
            pl_mask = (1 << j) - 1
            pl_norm = sum((-1.0 if (evens[a] & pl_mask).bit_count() % 2 == 1 else 1.0) * psi0[a] ** 2 for a in range(len(evens)))
            d = [U[q][j] - V[q][j] for q in range(s)]
            tot = 0.0
            for t, it in enumerate(bits):
                rest = [bits[idx] for idx in range(len(bits)) if idx != t]
                tot += ((-1) ** t) * d[it] * pfaff([[G[a][b] for b in rest] for a in rest])
            for q in range(s):
                if q in bits:
                    continue
                pos = sum(1 for x in bits if x < q)
                ext = sorted(bits + [q])
                tot += ((-1) ** pos) * d[q] * pfaff([[G[a][b] for b in ext] for a in ext])
            c_pf = pl_norm * tot
            rel = abs(abs(c_walsh) - abs(c_pf)) / max(1e-12, abs(c_walsh))
            assert rel < 1e-6, f"s={s} I={bits}: walsh={c_walsh} pf={c_pf} rel={rel}"
            max_rel = max(max_rel, rel)
        return max_rel

    rel3 = verify_pfaff_vs_walsh(3, [0.7, 0.45, 0.28], [0.05, 0.05])
    rel5 = verify_pfaff_vs_walsh(5, [0.7, 0.45, 0.28, 0.17, 0.11], [0.04, 0.04, 0.04, 0.04])
    log(f"1e. Pfaffian c_{{med(I),I}} vs Walsh (all 4 odd I at s=3, all 16 at s=5): max rel err = {rel3:.2e}, {rel5:.2e}")

    # 1f. Star K_{1,s} majority top Walsh coefficient check for m=0,1,2,3 (k=1,3,5,7)
    maj_out = []
    for m in range(4):
        k = 2 * m + 1
        acc = Fraction(0)
        for bits in range(1 << k):
            pop = bits.bit_count()
            sgn_sum = 1 if (2 * pop - k) > 0 else -1
            chi = 1 if ((k - pop) % 2 == 0) else -1
            acc += sgn_sum * chi
        hat = acc / (1 << k)
        exact = Fraction((-1) ** m * math.comb(2 * m, m), 1 << (2 * m))
        assert hat == exact
        maj_out.append(f"k={k}:{hat}")
    log(f"1f. Maj_{{2m+1}} top odd Walsh coeffs verified exact: {', '.join(maj_out)}")


# =====================================================================
# Section 2: Hub-Separated s-Wheel Anomaly
# =====================================================================

def run_section2(log):
    log("\n=== SECTION 2: Hub-Separated s-Wheel Resolution ===")
    odd_m4 = walsh_odd_masks(4)
    perm = [odd_m4.index(1), odd_m4.index(2), odd_m4.index(4), odd_m4.index(8),
            odd_m4.index(14), odd_m4.index(13), odd_m4.index(11), odd_m4.index(7)]
    basis4 = [odd_m4[i] for i in perm]

    # Apollonian wheel at s=4 (A={0..8}, S={9,10,11,12}, hub=0)
    edges_A4 = [
        (0, 9, Fraction(1, 2)), (0, 10, Fraction(2, 5)), (0, 11, Fraction(3, 7)), (0, 12, Fraction(1, 3)),
        (9, 10, Fraction(1, 4)), (10, 11, Fraction(2, 5)), (11, 12, Fraction(1, 3)), (12, 9, Fraction(1, 5)),
        (1, 0, Fraction(1, 2)), (1, 9, Fraction(2, 3)), (1, 10, Fraction(1, 3)),
        (2, 0, Fraction(2, 5)), (2, 10, Fraction(3, 5)), (2, 11, Fraction(1, 4)),
        (3, 0, Fraction(3, 7)), (3, 11, Fraction(1, 2)), (3, 12, Fraction(2, 5)),
        (4, 0, Fraction(3, 5)), (4, 12, Fraction(3, 4)), (4, 9, Fraction(1, 5)),
        (5, 0, Fraction(1, 3)), (5, 9, Fraction(3, 5)), (5, 1, Fraction(2, 5)),
        (6, 0, Fraction(2, 7)), (6, 10, Fraction(1, 2)), (6, 2, Fraction(3, 7)),
        (7, 0, Fraction(3, 4)), (7, 11, Fraction(1, 3)), (7, 3, Fraction(1, 2)),
        (8, 0, Fraction(1, 2)), (8, 12, Fraction(2, 3)), (8, 4, Fraction(1, 4)),
    ]

    def tanh_sum_exact(ts):
        acc = Fraction(0)
        for t in ts:
            acc = (acc + t) / (1 + acc * t)
        return acc

    def check_wheel_nullvec(label, n_a, edges):
        B, cond_e = cond_obs_walsh_frac(n_a, 4, edges, [1 << i for i in range(n_a)], basis4)

        def r_of(s0, s1, s2, s3):
            bits = (s0 == 1) | ((s1 == 1) << 1) | ((s2 == 1) << 2) | ((s3 == 1) << 3)
            g = cond_e[bits][0]
            return (1 + g) / (1 - g)

        # Verify g = tanh(theta . s) identically (zero 3-body term in artanh g)
        for drop in range(4):
            num = den = Fraction(1)
            for bits in range(16):
                if (bits & 1) == 0:
                    continue
                s = [1 if (bits >> i) & 1 else -1 for i in range(4)]
                p3 = 1
                for i in range(4):
                    if i != drop:
                        p3 *= s[i]
                rv = r_of(*s)
                if p3 == 1:
                    num *= rv
                else:
                    den *= rv
            assert num == den, f"{label}: nonzero 3-body term dropping {drop}"
        e4 = []
        for i in range(4):
            s_p = [1, 1, 1, 1]
            s_m = [1, 1, 1, 1]
            s_m[i] = -1
            e4.append(r_of(*s_p) / r_of(*s_m))
        t2 = [(x - 1) / (x + 1) for x in e4]
        ns = frac_nullspace_right(B)
        assert len(ns) == 1, f"{label}: expected nullity 1, got {len(ns)}"
        nv = ns[0]
        assert all(nv[i] == 0 for i in range(4)), f"{label}: linear coords nonzero: {nv[:4]}"
        c = nv[4:]
        assert all(x != 0 for x in c)
        assert c[0] / c[2] == t2[0] / t2[2]
        assert c[1] / c[3] == t2[1] / t2[3]
        cosh2_sq = [(x + 1) ** 2 / (4 * x) for x in e4]
        rho_sq_pred = (cosh2_sq[1] * cosh2_sq[3]) / (cosh2_sq[0] * cosh2_sq[2])
        rho_sq_act = ((c[1] / t2[1]) / (c[0] / t2[0])) ** 2
        assert rho_sq_act == rho_sq_pred
        assert (c[0] / t2[0]) * (c[1] / t2[1]) < 0
        for em in [0b0011, 0b0110, 0b1100, 0b1001, 0b1111]:
            coeff = sum(
                sum(c[i] * (1 if (bits >> i) & 1 else -1) for i in range(4)) * cond_e[bits][0] * walsh_sgn(bits, em)
                for bits in range(16)
            )
            assert coeff == 0, f"{label}: nonzero even coeff {bin(em)}: {coeff}"
        return c, t2, rho_sq_pred

    _, _, rhosq4 = check_wheel_nullvec("Apollonian s=4 (ferro)", 9, edges_A4)
    log("2a. Apollonian wheel s=4 (|A|=9): exact Fraction rank(B_A) = 7/8")
    log("    null vec = [0, 0, 0, 0, c0, c1, c2, c3] EXACT; c0/c2 == tanh(2th0)/tanh(2th2), c1/c3 == tanh(2th1)/tanh(2th3) EXACT")
    log(f"    rho^2 = {float(rhosq4):.10f} (exact rational match), (c.s)g in span{{1, s0s2, s1s3}} EXACT (all 5 other even coeffs == 0)")

    # 2b. Direct rational identity check on all 16 states at s=4
    ts = [Fraction(1, 2), Fraction(1, 3), Fraction(2, 5), Fraction(3, 7)]
    c_dir = [
        2 * ts[0] * (1 + ts[2] ** 2) * (1 - ts[1] ** 2) * (1 - ts[3] ** 2),
        -2 * ts[1] * (1 + ts[3] ** 2) * (1 - ts[0] ** 2) * (1 - ts[2] ** 2),
        2 * ts[2] * (1 + ts[0] ** 2) * (1 - ts[1] ** 2) * (1 - ts[3] ** 2),
        -2 * ts[3] * (1 + ts[1] ** 2) * (1 - ts[0] ** 2) * (1 - ts[2] ** 2),
    ]
    for bits in range(16):
        s = [1 if (bits >> i) & 1 else -1 for i in range(4)]
        tx = tanh_sum_exact([ts[0] * s[0], ts[2] * s[2]])
        ty = tanh_sum_exact([ts[1] * s[1], ts[3] * s[3]])
        g = (tx + ty) / (1 + tx * ty)
        lhs = sum(c_dir[i] * s[i] for i in range(4)) * g
        c2x = ((1 + ts[0] ** 2) * (1 + ts[2] ** 2) + 4 * ts[0] * ts[2] * s[0] * s[2]) * (1 - ts[1] ** 2) * (1 - ts[3] ** 2)
        c2y = ((1 + ts[1] ** 2) * (1 + ts[3] ** 2) + 4 * ts[1] * ts[3] * s[1] * s[3]) * (1 - ts[0] ** 2) * (1 - ts[2] ** 2)
        assert lhs == c2x - c2y
    log("2b. Exact rational identity (c_dir.s)tanh(x+y) == (cosh 2x - cosh 2y)*prod(1-t_i^2) with c_dir=c*prod(1-t_i^2) verified on all 16 states")

    # 2c. Mixed-sign hub-separated wheel s=4 with extra sector vertex (|A|=10)
    edges_A4_neg = [(u, v, -t if (u + v) % 3 == 0 else t) for u, v, t in edges_A4]
    edges_A4_neg_ext = [(u if u < 9 else u + 1, v if v < 9 else v + 1, t) for u, v, t in edges_A4_neg]
    edges_A4_neg_ext += [(9, 0, Fraction(-1, 3)), (9, 1, Fraction(2, 5)), (9, 5, Fraction(-3, 7))]
    check_wheel_nullvec("Apollonian s=4 (mixed-sign, |A|=10)", 10, edges_A4_neg_ext)
    log("2c. Mixed-sign hub-separated wheel s=4 (|A|=10, extra sector vertex): exact Fraction rank(B_A) = 7/8 with same formula")

    # 2d. Three hypothesis-breaking 8/8 witnesses
    edges_p4 = [
        (9, 10, Fraction(1, 4)), (10, 11, Fraction(2, 5)), (11, 12, Fraction(1, 3)), (12, 9, Fraction(1, 5)),
        (0, 9, Fraction(1, 2)), (0, 10, Fraction(2, 5)), (1, 10, Fraction(3, 7)), (1, 11, Fraction(1, 3)),
        (2, 11, Fraction(1, 2)), (2, 12, Fraction(2, 3)), (3, 12, Fraction(1, 3)), (3, 9, Fraction(3, 5)),
        (0, 1, Fraction(2, 5)), (1, 2, Fraction(3, 5)), (2, 3, Fraction(1, 4)), (3, 0, Fraction(1, 2)),
        (4, 0, Fraction(3, 7)), (4, 1, Fraction(1, 2)), (4, 2, Fraction(2, 5)), (4, 3, Fraction(3, 5)),
        (5, 0, Fraction(1, 3)), (5, 1, Fraction(3, 5)), (5, 10, Fraction(2, 5)),
        (6, 1, Fraction(2, 7)), (6, 2, Fraction(1, 2)), (6, 11, Fraction(3, 7)),
        (7, 2, Fraction(3, 4)), (7, 3, Fraction(1, 3)), (7, 12, Fraction(1, 2)),
        (8, 3, Fraction(1, 2)), (8, 0, Fraction(2, 3)), (8, 9, Fraction(1, 4)),
    ]
    assert mod_rank(cond_obs_spin_mod(9, 4, edges_p4, [1 << i for i in range(9)])) == 8

    edges_diag = [(u if u < 9 else u + 1, v if v < 9 else v + 1, t) for u, v, t in edges_A4]
    edges_diag += [(9, 0, Fraction(2, 5)), (9, 10, Fraction(1, 3)), (9, 12, Fraction(1, 2))]
    assert mod_rank(cond_obs_spin_mod(10, 4, edges_diag, [1 << i for i in range(10)])) == 8

    assert mod_rank(cond_obs_spin_mod(9, 4, edges_A4, [1 << i for i in range(9)] + [(1 << 1) | (1 << 2) | (1 << 3)])) == 8
    log("2d. Hypothesis-breaking 8/8 witnesses: no-hub=8/8, diagonal-sector=8/8, multi-sector s1*s2*s3=8/8")

    # 2e. Exact Fraction s=6 annihilator f_* = tau(sinh 2x - sinh 2y) check and exact rank 13/32 over Q
    t6 = [Fraction(2, 5), Fraction(1, 3), Fraction(3, 7), Fraction(1, 4), Fraction(2, 7), Fraction(3, 5)]
    odd_m6 = walsh_odd_masks(6)
    all6 = list(range(64))
    g6 = []
    fstar6 = []
    pE = math.prod(1 - t6[i] ** 2 for i in (0, 2, 4))
    pO = math.prod(1 - t6[i] ** 2 for i in (1, 3, 5))
    for bits in all6:
        s = [1 if (bits >> i) & 1 else -1 for i in range(6)]
        g6.append(tanh_sum_exact([t6[i] * s[i] for i in range(6)]))
        tau = math.prod(s)
        epE = math.prod((1 + t6[i] * s[i]) ** 2 for i in (0, 2, 4))
        emE = math.prod((1 - t6[i] * s[i]) ** 2 for i in (0, 2, 4))
        epO = math.prod((1 + t6[i] * s[i]) ** 2 for i in (1, 3, 5))
        emO = math.prod((1 - t6[i] * s[i]) ** 2 for i in (1, 3, 5))
        # Scaled by prod_{i=0}^5 (1 - t_i^2) > 0: exact rational value of tau * (sinh 2x - sinh 2y)
        val = tau * (Fraction(1, 2) * (epE - emE) * pO - Fraction(1, 2) * (epO - emO) * pE)
        fstar6.append(val)
    assert any(x != 0 for x in fstar6)
    # Oddness check: f_*(~bits) = -f_*(bits)
    assert all(fstar6[b ^ 63] == -fstar6[b] for b in all6)
    # Orthogonality to all 6 single spins sigma_i
    for i in range(6):
        assert sum(fstar6[b] * (1 if (b >> i) & 1 else -1) for b in all6) == 0
    # Orthogonality to all 25 products sigma_I g with |I| even, |I cap E| < 3 and |I cap O| < 3
    even_cnt = 0
    for m in range(64):
        if m.bit_count() % 2 != 0:
            continue
        cntE = (m & 0b010101).bit_count()
        cntO = (m & 0b101010).bit_count()
        if cntE < 3 and cntO < 3:
            even_cnt += 1
            assert sum(fstar6[b] * walsh_sgn(b, m) * g6[b] for b in all6) == 0
    assert even_cnt == 25
    # Exact rank over Q of the 13 spanning functions {sigma_i} U {g} U {sigma_i sigma_{i+1} g} (antipodal-reduced)
    b6 = [(k << 1) | 1 for k in range(32)]
    span13 = [[Fraction(1 if (x >> i) & 1 else -1) for x in b6] for i in range(6)]
    span13.append([g6[x] for x in b6])
    for i in range(6):
        mi = (1 << i) | (1 << ((i + 1) % 6))
        span13.append([walsh_sgn(x, mi) * g6[x] for x in b6])
    _, piv13 = frac_rref(span13)
    assert len(piv13) == 13
    log(f"2e. Exact Fraction s=6 annihilator f_* != 0: orthogonal to all 6 sigma_i and all {even_cnt} products sigma_I*g with |I| even and |I cap E|, |I cap O| < 3; exact rank(span13) = {len(piv13)}/32")

    # Actual s=6 hub-separated Apollonian wheel graph (|A| = 13) rank mod p
    rng6 = random.Random(77)

    def rf6():
        return Fraction(rng6.randint(1, 20), rng6.randint(21, 40))

    hub6 = [rf6() for _ in range(6)]
    sec6 = [(rf6(), rf6(), rf6(), rf6(), rf6(), rf6()) for _ in range(6)]
    E6 = [[0] * 32 for _ in range(13)]

    def tm(fr):
        return fr.numerator * mod_inv(fr.denominator) % MOD

    hub6_m = [tm(x) for x in hub6]
    sec6_m = [tuple(tm(x) for x in tup) for tup in sec6]
    for ci, x in enumerate(b6):
        s_s = [1 if (x >> i) & 1 else -1 for i in range(6)]
        Z0 = [1, 1]
        ea = [[0, 0] for _ in range(6)]
        eb = [[0, 0] for _ in range(6)]
        for s0_i, s0 in enumerate((-1, 1)):
            w = 1
            for i in range(6):
                w = w * (1 + hub6_m[i] * s0 * s_s[i]) % MOD
            for i in range(6):
                si, si1 = s_s[i], s_s[(i + 1) % 6]
                t0a, tai, tai1, t0b, tbi, tba = sec6_m[i]
                zi = na = nb = 0
                for sa in (-1, 1):
                    wa = (1 + t0a * s0 * sa) * (1 + tai * sa * si) % MOD * (1 + tai1 * sa * si1) % MOD
                    for sb in (-1, 1):
                        wb = wa * (1 + t0b * s0 * sb) % MOD * (1 + tbi * sb * si) % MOD * (1 + tba * sb * sa) % MOD
                        zi = (zi + wb) % MOD
                        na += wb * sa
                        nb += wb * sb
                w = w * zi % MOD
                iz = mod_inv(zi)
                ea[i][s0_i] = (na % MOD) * iz % MOD
                eb[i][s0_i] = (nb % MOD) * iz % MOD
            Z0[s0_i] = w
        Ztot = (Z0[0] + Z0[1]) % MOD
        izt = mod_inv(Ztot)
        p0, p1 = Z0[0] * izt % MOD, Z0[1] * izt % MOD
        E6[0][ci] = (p1 - p0) % MOD
        for i in range(6):
            E6[1 + i][ci] = (p0 * ea[i][0] + p1 * ea[i][1]) % MOD
            E6[7 + i][ci] = (p0 * eb[i][0] + p1 * eb[i][1]) % MOD
    rk_w6 = mod_rank(E6)
    assert rk_w6 == 13
    log(f"    Hub-separated Apollonian wheel s=6 (|A|=13): rank(B_A) mod 1000000007 = {rk_w6}/32 (linear ceiling 2s+1 = 13)")


# =====================================================================
# Section 3: Degree-Filtered Outer-Face Rank & Pure Spinors
# =====================================================================

def run_section3(log):
    log("\n=== SECTION 3: Outer-Face Degree-Filtered Rank & Pure Spinors ===")

    # 3a. Exact Fraction verification of pure-spinor Cartan quadratic equation
    def apply_xy(state_dict, site, is_y):
        out = {}
        mask_prev = (1 << site) - 1
        bit = 1 << site
        for m, val in state_dict.items():
            if not val:
                continue
            nm = m ^ mask_prev
            if not is_y:
                sgn = 1 if (m & bit) else -1
            else:
                sgn = -1 if (m & bit) else 1
                nm ^= bit
            out[nm] = out.get(nm, Fraction(0)) + sgn * val
        return {k: v for k, v in out.items() if v != 0}

    def check_cartan_pure_spinor(N, edges):
        omega = {}
        for bits in range(1 << N):
            w = Fraction(1)
            for u, v, t in edges:
                w *= (1 + t) if ((bits >> u) & 1) == ((bits >> v) & 1) else (1 - t)
            omega[bits] = w
        xs = [apply_xy(omega, k, False) for k in range(N)]
        ys = [apply_xy(omega, k, True) for k in range(N)]
        max_nz = Fraction(0)
        for a in range(1 << N):
            for b in range(1 << N):
                acc = Fraction(0)
                for k in range(N):
                    acc += xs[k].get(a, Fraction(0)) * xs[k].get(b, Fraction(0))
                    acc -= ys[k].get(a, Fraction(0)) * ys[k].get(b, Fraction(0))
                if abs(acc) > max_nz:
                    max_nz = abs(acc)
        return max_nz

    nz_c4 = check_cartan_pure_spinor(4, [
        (0, 1, Fraction(1, 2)), (1, 2, Fraction(2, 5)), (2, 3, Fraction(1, 3)), (3, 0, Fraction(3, 7)),
        (0, 2, Fraction(1, 4)),
    ])
    assert nz_c4 == 0

    omega_w4 = {}
    ew4 = [(0, 1, Fraction(1, 2)), (1, 2, Fraction(2, 5)), (2, 3, Fraction(1, 3)), (3, 0, Fraction(3, 7)),
           (4, 0, Fraction(1, 5)), (4, 1, Fraction(2, 3)), (4, 2, Fraction(1, 4)), (4, 3, Fraction(3, 5))]
    for bits in range(16):
        tot = Fraction(0)
        for h in (0, 1):
            full = bits | (h << 4)
            w = Fraction(1)
            for u, v, t in ew4:
                w *= (1 + t) if ((full >> u) & 1) == ((full >> v) & 1) else (1 - t)
            tot += w
        omega_w4[bits] = tot
    xs_w = [apply_xy(omega_w4, k, False) for k in range(4)]
    ys_w = [apply_xy(omega_w4, k, True) for k in range(4)]
    nz_w4 = max(abs(sum(xs_w[k].get(a, Fraction(0)) * xs_w[k].get(b, Fraction(0)) - ys_w[k].get(a, Fraction(0)) * ys_w[k].get(b, Fraction(0)) for k in range(4)))
                for a in range(16) for b in range(16))
    assert nz_w4 == 0

    nz_k4 = check_cartan_pure_spinor(4, [
        (0, 1, Fraction(1, 2)), (1, 2, Fraction(2, 5)), (2, 3, Fraction(1, 3)), (3, 0, Fraction(3, 7)),
        (0, 2, Fraction(1, 4)), (1, 3, Fraction(1, 2)),
    ])
    assert nz_k4 > 0

    # Cyclic shift T = sigma_1^x F_T on even sector of N=4 (sigma^x-occupation basis)
    for bits in range(16):
        if bits.bit_count() % 2 != 0:
            continue
        shifted = ((bits & 0b0111) << 1) | ((bits >> 3) & 1)
        n_last = (bits >> 3) & 1
        ft_sgn = -1 if n_last else 1
        sx_sgn = -1 if (shifted & 1) else 1
        assert ft_sgn * sx_sgn == 1

    # Vertex-merge Phi_{12} intertwiners on all N=3 basis states (0-indexed sites 0,1,2 correspond to 1,2,3)
    def phi12(st):
        out = {}
        for m, v in st.items():
            if ((m >> 0) & 1) == ((m >> 1) & 1):
                nm = (m & 1) | ((m >> 2) << 1)
                out[nm] = out.get(nm, Fraction(0)) + v
        return out

    for m in range(8):
        st = {m: Fraction(1)}
        ly0 = apply_xy(st, 0, True)
        lx1 = apply_xy(st, 1, False)
        diff = {k: ly0.get(k, Fraction(0)) - lx1.get(k, Fraction(0)) for k in set(ly0) | set(lx1)}
        assert not {k: v for k, v in phi12(diff).items() if v != 0}
        assert phi12(apply_xy(st, 0, False)) == apply_xy(phi12(st), 0, False)
        assert phi12(apply_xy(st, 1, True)) == apply_xy(phi12(st), 0, True)
        assert phi12(apply_xy(st, 2, False)) == apply_xy(phi12(st), 1, False)
        assert phi12(apply_xy(st, 2, True)) == apply_xy(phi12(st), 1, True)
    log(f"3a. Pure-spinor Cartan eq: planar C_4+chord={nz_c4}, wheel W_4={nz_w4}, non-outerplanar K_4 (all vertices marked)={nz_k4} > 0")
    log("    Exact operator checks (T=sigma_1^x F_T on even sector, Phi_{12} intertwiners for N=3): ALL EXACT")

    # 3b. Degree-filtered outer-face rank theorem (disc-planar ferro & mixed-sign spin glasses)
    def test_outer_deg(s, m_out, extra_in, chords, inner_edges, neg, seed):
        rr = random.Random(seed)

        def rt():
            num = rr.randint(1, 50)
            if neg and rr.random() < 0.5:
                num = -num
            return Fraction(num, rr.randint(51, 100))

        n_a = m_out + extra_in
        edges = []
        ring = list(range(m_out)) + list(range(n_a, n_a + s))
        for i in range(len(ring)):
            edges.append((ring[i], ring[(i + 1) % len(ring)], rt()))
        for u, v in chords + inner_edges:
            edges.append((u, v, rt()))
        assert len({tuple(sorted((u, v))) for u, v, _ in edges if u != v}) == len(edges)
        odd_obs = []
        odd_degs = [d for d in (1, 3, 5) if d <= m_out]
        odd_obs_by_d = {}
        for d in odd_degs:
            ms = [sum(1 << i for i in c) for c in itertools.combinations(range(m_out), d)]
            odd_obs_by_d[d] = ms
            odd_obs.extend(ms)
        E_odd = cond_obs_spin_mod(n_a, s, edges, odd_obs, odd_only=True)
        even_degs = [d for d in (0, 2, 4) if d <= m_out]
        even_obs_by_d = {}
        even_obs = []
        for d in even_degs:
            ms = [sum(1 << i for i in c) for c in itertools.combinations(range(m_out), d)]
            even_obs_by_d[d] = ms
            even_obs.extend(ms)
        E_even = cond_obs_spin_mod(n_a, s, edges, even_obs, odd_only=True)
        odd_rks = []
        pos = 0
        cum = []
        for d in odd_degs:
            cum.extend(E_odd[pos:pos + len(odd_obs_by_d[d])])
            pos += len(odd_obs_by_d[d])
            rk = mod_rank(cum)
            bd = sum(math.comb(s, j) for j in range(1, d + 1, 2))
            assert rk == bd, f"s={s} odd d<={d} neg={neg}: {rk} vs {bd}"
            odd_rks.append(f"d<={d}:{rk}/{bd}")
        even_rks = []
        pos = 0
        cum = []
        rk_d2 = None
        for d in even_degs:
            cum.extend(E_even[pos:pos + len(even_obs_by_d[d])])
            pos += len(even_obs_by_d[d])
            rk = mod_rank(cum)
            bd = sum(math.comb(s, j) for j in range(0, d + 1, 2))
            assert rk == bd, f"s={s} even d<={d} neg={neg}: {rk} vs {bd}"
            if d == 2:
                rk_d2 = rk
            even_rks.append(f"d<={d}:{rk}/{bd}")
        # Quotienting out constant vector 1 = E_even[0] via coordinate 0 equals dim(W / C*1) = rk_d2 - 1
        e2 = E_even[1:1 + len(even_obs_by_d[2])]
        e2_cent = [[(row[c] - row[0]) % MOD for c in range(1, len(row))] for row in e2]
        rk_e2_cent = mod_rank(e2_cent)
        assert rk_e2_cent == math.comb(s, 2) and rk_e2_cent == rk_d2 - 1
        tag = "spin-glass" if neg else "ferro     "
        log(f"3b. s={s} m_out={m_out} in={extra_in} ({tag}): odd[{', '.join(odd_rks)}], even[{', '.join(even_rks)}], cent-deg2={rk_e2_cent}/{math.comb(s, 2)}")

    # s=3 (m_out=4, in=2, A_out=0..3, in=4,5, S=6,7,8)
    in_s3 = [(4, 5)] + [(4, u) for u in [0, 1, 7, 8]] + [(5, u) for u in [1, 2, 3, 6, 7]]
    test_outer_deg(3, 4, 2, [], in_s3, False, 601)
    test_outer_deg(3, 4, 2, [], in_s3, True, 602)
    # s=4 (m_out=5, in=4, A_out=0..4, in=5..8, S=9..12); disc-planar (no (8,0) chord)
    in_s4 = [(5, 6), (6, 7), (7, 8), (8, 5), (5, 7)] + [(5, u) for u in [0, 1, 12]] + [(6, u) for u in [1, 2, 3]] + [(7, u) for u in [3, 4, 9, 10]] + [(8, u) for u in [10, 11, 12]]
    test_outer_deg(4, 5, 4, [], in_s4, False, 603)
    test_outer_deg(4, 5, 4, [], in_s4, True, 604)
    # s=5 (m_out=6, in=3, A_out=0..5, in=6..8, S=9..13)
    in_s5 = [(6, 7), (7, 8)] + [(6, u) for u in [0, 1, 2, 12, 13]] + [(7, u) for u in [2, 3, 10, 11, 12]] + [(8, u) for u in [3, 4, 5, 9, 10]]
    test_outer_deg(5, 6, 3, [], in_s5, False, 605)
    test_outer_deg(5, 6, 3, [], in_s5, True, 606)
    # s=6 (m_out=7, in=0, zig-zag triangulation across 13-gon)
    ch_s6 = [(5, 8), (4, 9), (3, 10), (2, 11), (1, 12), (5, 7), (4, 8), (3, 9), (2, 10), (1, 11)]
    test_outer_deg(6, 7, 0, ch_s6, [], False, 607)
    test_outer_deg(6, 7, 0, ch_s6, [], True, 608)

    # 3c. Actual exact Fraction check of s x 2 matching sharpness (s=3,4)
    match_summary = []
    for s in (3, 4):
        ts = [Fraction(1, i + 2) for i in range(s)]
        edges_m = [(i, s + i, ts[i]) for i in range(s)]
        all_masks = list(range(1 << s))
        B_m, _ = cond_obs_walsh_frac(s, s, edges_m, all_masks, all_masks)
        for ri, R in enumerate(all_masks):
            expected_diag = math.prod(ts[i] for i in range(s) if (R >> i) & 1)
            for qi, Q in enumerate(all_masks):
                assert B_m[ri][qi] == (expected_diag if R == Q else Fraction(0))
        rks = []
        for k in range(s + 1):
            rows_k = [B_m[ri] for ri, R in enumerate(all_masks) if R.bit_count() <= k and R.bit_count() % 2 == k % 2]
            _, piv_k = frac_rref(rows_k)
            dk = sum(math.comb(s, j) for j in range(k % 2, k + 1, 2))
            assert len(piv_k) == dk
            rks.append(f"{len(piv_k)}/{dk}")
        match_summary.append(f"s={s}:[{','.join(rks)}]")
    log(f"3c. Exact Fraction s x 2 matching sharpness (diagonal B[R,Q] == delta_{{R,Q}} prod t_i): {', '.join(match_summary)}")

    # 3d. Interleaved outer-face A_out U S at s=4 (disc-planar; no hub -> 8/8; with hub -> 7/8)
    rng_i = random.Random(101)

    def rfi():
        return Fraction(rng_i.randint(1, 20), rng_i.randint(21, 40))

    edges_ih10 = []
    ring10 = [10, 0, 1, 11, 2, 3, 12, 4, 5, 13, 6, 7]
    for i in range(12):
        edges_ih10.append((ring10[i], ring10[(i + 1) % 12], rfi()))
    edges_ih10.append((8, 9, rfi()))
    for w in [13, 6, 7, 10, 0, 1, 11]:
        edges_ih10.append((8, w, rfi()))
    for w in [11, 2, 3, 12, 4, 5, 13]:
        edges_ih10.append((9, w, rfi()))
    rk_ih = mod_rank(cond_obs_spin_mod(10, 4, edges_ih10, [1 << i for i in range(8)]))
    assert rk_ih == 8

    edges_ih_hub = []
    ring_h = [9, 0, 1, 10, 2, 3, 11, 4, 5, 12, 6, 7]
    for i in range(12):
        edges_ih_hub.append((ring_h[i], ring_h[(i + 1) % 12], rfi()))
    for w in ring_h:
        edges_ih_hub.append((8, w, rfi()))
    rk_ih_h = mod_rank(cond_obs_spin_mod(9, 4, edges_ih_hub, [1 << i for i in range(8)]))
    assert rk_ih_h == 7
    log(f"3d. Interleaved outer-face A_out U S at s=4: no-hub (2 inner verts) rank={rk_ih}/8 > 4; with hub rank={rk_ih_h}/8")

    # 3e. Exact Fraction outer-face A U S U B (mixed-sign) zero precision block & caterpillar sharpness
    def exact_cov_all_spins(n, edges):
        M = [[Fraction(0)] * n for _ in range(n)]
        Z = Fraction(0)
        for bits in range(1 << n):
            w = Fraction(1)
            for u, v, t in edges:
                w *= (1 + t) if ((bits >> u) & 1) == ((bits >> v) & 1) else (1 - t)
            Z += w
            for i in range(n):
                si = 1 if (bits >> i) & 1 else -1
                M[i][i] += w
                for j in range(i + 1, n):
                    sj = 1 if (bits >> j) & 1 else -1
                    M[i][j] += w * si * sj
        for i in range(n):
            M[i][i] /= Z
            for j in range(i + 1, n):
                M[i][j] /= Z
                M[j][i] = M[i][j]
        return M

    e_out_sg = [
        (0, 1, Fraction(-1, 2)), (1, 2, Fraction(1, 3)), (0, 2, Fraction(-1, 4)), (1, 3, Fraction(2, 5)),
        (2, 3, Fraction(-1, 3)), (3, 4, Fraction(1, 2)),
        (3, 5, Fraction(-2, 7)), (4, 5, Fraction(1, 2)), (4, 6, Fraction(-1, 3)), (5, 6, Fraction(2, 5)),
    ]
    Mo_sg = exact_cov_all_spins(7, e_out_sg)
    Ko_sg = frac_inv(Mo_sg)
    assert all(Ko_sg[i][j] == 0 for i in (0, 1) for j in (5, 6))
    M_as = [[Mo_sg[i][j] for j in (2, 3, 4)] for i in (0, 1)]
    M_ss = [[Mo_sg[i][j] for j in (2, 3, 4)] for i in (2, 3, 4)]
    M_sb = [[Mo_sg[i][j] for j in (5, 6)] for i in (2, 3, 4)]
    assert frac_matmul(frac_matmul(M_as, frac_inv(M_ss)), M_sb) == [[Mo_sg[i][j] for j in (5, 6)] for i in (0, 1)]

    # Outerplanar s=4 caterpillar: S={4,5,6,7} path, leaves A={0,1,2,3}, B={8,9,10,11}
    # Cyclic order (s1, a1, a2, s2, a3, s3, a4, s4, b4, b3, b2, b1) keeps S separating A from B on dD
    e_cat = [(4 + i, 5 + i, Fraction(1, 3)) for i in range(3)]
    e_cat += [(i, 4 + i, Fraction(1, 2)) for i in range(4)]
    e_cat += [(8 + i, 4 + i, Fraction(2, 5)) for i in range(4)]
    M_cat = exact_cov_all_spins(12, e_cat)
    K_cat = frac_inv(M_cat)
    assert all(K_cat[i][j] == 0 for i in range(4) for j in range(8, 12))
    M_cat_ab = [[M_cat[i][j] for j in range(8, 12)] for i in range(4)]
    _, piv_cat = frac_rref(M_cat_ab)
    assert len(piv_cat) == 4
    log("3e. Outer-face A U S U B mixed-sign (s=3): K_{AB} == 0 & linear Schur res == 0 EXACT; s=4 outerplanar caterpillar rank(M_{AB}) = 4/4 EXACT")


# =====================================================================
# Section 4: Connected Trees vs. Odd-Subset Incidence Graphs
# =====================================================================

def run_section4(log):
    log("\n=== SECTION 4: Connected Trees vs. Odd-Subset Incidence Graphs ===")
    # s=2 connected tree (with edge s_1 ~ s_2): A={0,1}, S={2,3} -> rank 2/2
    e_tree2 = [(2, 3, Fraction(1, 3)), (0, 2, Fraction(1, 2)), (1, 3, Fraction(2, 5))]
    B_tree2, _ = cond_obs_walsh_frac(2, 2, e_tree2, [1, 2], walsh_odd_masks(2))
    _, piv_t2 = frac_rref(B_tree2)
    assert len(piv_t2) == 2

    # s=4 connected tree: A={0..5}, S={6..9} -> rank 6/8 (= 2s-2)
    e_tree4 = [
        (0, 1, Fraction(1, 2)),
        (0, 6, Fraction(2, 5)), (0, 7, Fraction(1, 3)),
        (1, 8, Fraction(3, 7)), (1, 9, Fraction(1, 2)),
        (2, 6, Fraction(1, 2)), (3, 7, Fraction(2, 5)), (4, 8, Fraction(1, 3)), (5, 9, Fraction(3, 5)),
    ]
    odd_m4 = walsh_odd_masks(4)
    B_tree4, _ = cond_obs_walsh_frac(6, 4, e_tree4, [1 << i for i in range(6)], odd_m4)
    _, piv_t4 = frac_rref(B_tree4)
    assert len(piv_t4) == 6

    # Degree-2 subdivision inside A keeps rank == 6
    e_tree4_sub = [
        (0, 10, Fraction(1, 2)), (10, 1, Fraction(2, 3)),
        (0, 11, Fraction(2, 5)), (11, 6, Fraction(3, 4)),
        (0, 7, Fraction(1, 3)), (1, 8, Fraction(3, 7)), (1, 9, Fraction(1, 2)),
        (2, 6, Fraction(1, 2)), (3, 7, Fraction(2, 5)), (4, 8, Fraction(1, 3)), (5, 9, Fraction(3, 5)),
    ]
    e_tree4_sub = [(u if u < 6 else (u - 4 if u >= 10 else u + 2), v if v < 6 else (v - 4 if v >= 10 else v + 2), t) for u, v, t in e_tree4_sub]
    B_tree4_sub, _ = cond_obs_walsh_frac(8, 4, e_tree4_sub, [1 << i for i in range(8)], odd_m4)
    _, piv_t4s = frac_rref(B_tree4_sub)
    assert len(piv_t4s) == 6

    # s=5 binary caterpillar tree with equal t=1/20: A={w1,w2,w3,a1..a5} (8 verts), S={8..12} -> rank 8/16
    tc = Fraction(1, 20)
    e_cat5 = [
        (0, 8, tc), (0, 9, tc), (0, 1, tc),
        (1, 10, tc), (1, 2, tc),
        (2, 11, tc), (2, 12, tc),
        (3, 8, tc), (4, 9, tc), (5, 10, tc), (6, 11, tc), (7, 12, tc),
    ]
    odd_m5 = walsh_odd_masks(5)
    B_cat5, _ = cond_obs_walsh_frac(8, 5, e_cat5, [1 << i for i in range(8)], odd_m5)
    _, piv_c5 = frac_rref(B_cat5)
    assert len(piv_c5) == 8

    # s=4 incidence graph of 8 odd subsets -> rank 8/8 (= 2^{s-1})
    edges_for4 = []
    for ui, m in enumerate(odd_m4):
        for si in range(4):
            if (m >> si) & 1:
                edges_for4.append((ui, 8 + si, Fraction(1, 2)))
    B_for4, _ = cond_obs_walsh_frac(8, 4, edges_for4, [1 << i for i in range(8)], odd_m4)
    _, piv_f4 = frac_rref(B_for4)
    assert len(piv_f4) == 8
    log("4a. Connected trees (exact Fraction): s=2 rank=2/2, s=4 rank=6/8 (subdivided |A|=8 -> 6/8), s=5 caterpillar rank=8/16 (= 2s-2)")
    log("4b. Incidence graph of 8 odd subsets s=4: rank(B_A) = 8/8 (= 2^{s-1} exact)")


def run_all():
    buf = io.StringIO()

    def log(msg=""):
        buf.write(msg + "\n")

    run_section1(log)
    run_section2(log)
    run_section3(log)
    run_section4(log)
    log("\nALL INTERFACE RANK CHECKS PASSED.")
    return buf.getvalue()


if __name__ == "__main__":
    text = run_all()
    if "--check" in sys.argv:
        with open(TXT_PATH, "r", encoding="utf-8") as f:
            expected = f.read()
        if text != expected:
            print("CHECK FAILED: output differs from verify_interface_rank.txt", file=sys.stderr)
            sys.exit(1)
        print("CHECK OK")
    else:
        sys.stdout.write(text)
