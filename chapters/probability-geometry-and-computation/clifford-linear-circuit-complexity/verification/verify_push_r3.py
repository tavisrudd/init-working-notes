#!/usr/bin/env python3
r"""
Verification of general finite abelian Clifford complexity and AME(6,2)
local-Clifford orbit spectrum:
1. General Finite Abelian Clifford Complexity Law:
   Constructs random Clifford unitaries U in Cliff(A) for composite and
   mixed-dimension finite abelian groups A in {Z/4Z, (Z/4Z)^2, Z/6Z, Z/9Z,
   Z/2Z x Z/4Z} directly from elementary generators (automorphisms, quadratic
   phases, partial Fourier transforms on direct summands, and Weyl-Heisenberg
   operators), extracts the Z->X block B: A^hat -> A, computes im(B) and its
   exact order M_B = |im(B)|, and verifies directly that U is monomially
   equivalent to I_{|A|/M_B} \otimes F_{im(B)} (exact block-Fourier test and
   support/max-entry identity |supp(U|x>)| = M_B, ||U||_max = M_B^{-1/2}).
2. Cut-Independent Support-Dimension Law & LC-Orbit Spectrum of AME(6,2):
   Constructs a 6-qubit graph-state AME(6, 2), verifies all 20 balanced cuts
   have det(Gamma_{BA}) = 1 mod 2, and exhaustively evaluates all 3^6 = 729
   local-Clifford cosets V in {I, H, HS}^{\otimes 6} to determine the exact
   LC-orbit Fourier-rank spectrum R(|psi_6>) and confirm cut-independence
   r_phase((V|psi_6>)_{A->B}) = k(V|psi_6>) - 3 >= 1 across all 729 frames
   and all 20 balanced cuts.

Replay command (from verification/):
  uv run --no-project --with numpy python3 verify_push_r3.py --seed 20261230
Fast certificate check:
  uv run --no-project --with numpy python3 verify_push_r3.py --check verify_push_r3.out
"""

import argparse
import itertools
import json
import math
import numpy as np


# ---------------------------------------------------------------------------
# Part 1: General finite abelian group A = Z/d_1 Z x ... x Z/d_n Z
# ---------------------------------------------------------------------------

def group_elements(moduli):
    return list(itertools.product(*(range(d) for d in moduli)))


def elem_to_idx(v, moduli):
    idx = 0
    for x, d in zip(v, moduli):
        idx = idx * d + (int(x) % d)
    return idx


def add_mod(u, v, moduli):
    return tuple((a + b) % d for a, b, d in zip(u, v, moduli))


def sub_mod(u, v, moduli):
    return tuple((a - b) % d for a, b, d in zip(u, v, moduli))


def pairing(a, b, moduli):
    """Canonical nondegenerate pairing A x A -> U(1): exp(2 pi i sum a_j b_j / d_j)."""
    angle = sum((x * y) / d for x, y, d in zip(a, b, moduli))
    return np.exp(2j * np.pi * angle)


def weyl_X(a, moduli):
    elems = group_elements(moduli)
    N = len(elems)
    P = np.zeros((N, N), dtype=complex)
    for ix, x in enumerate(elems):
        y = add_mod(x, a, moduli)
        P[elem_to_idx(y, moduli), ix] = 1.0
    return P


def weyl_Z(b, moduli):
    elems = group_elements(moduli)
    d = np.array([pairing(b, x, moduli) for x in elems], dtype=complex)
    return np.diag(d)


def dft_1d(d):
    w = np.exp(2j * np.pi / d)
    return np.array([[w ** ((i * j) % d) for j in range(d)] for i in range(d)], dtype=complex) / np.sqrt(d)


def partial_fourier(moduli, wire):
    U = np.array([[1.0 + 0j]])
    for j, d in enumerate(moduli):
        U = np.kron(U, dft_1d(d) if j == wire else np.eye(d, dtype=complex))
    return U


def phase_gate_1d(d, k):
    """Diagonal Clifford on Z/dZ with M = [[1, 0], [k, 1]]: |x> -> exp(pi i k x^2 / d) for even d,
    or exp(2 pi i (inv2 * k) x^2 / d) for odd d (using (d+1)/2)."""
    if d % 2 == 1:
        inv2 = (d + 1) // 2
        w = np.exp(2j * np.pi / d)
        return np.diag([w ** ((inv2 * k * x * x) % d) for x in range(d)])
    else:
        # exp(pi i k x (x + d) / d) = exp(pi i k x^2 / d) * (-1)^{k x} -> check:
        # For x -> x+1: (x+1)^2 - x^2 = 2x + 1, so exp(pi i k (2x+1)/d) = exp(pi i k/d) * omega_d^{k x}!
        # Check periodicity in x -> x+d: (x+d)^2 - x^2 = 2dx + d^2 = d(2x+d); for even d, d^2/(2d) = d/2 is integer!
        # Wait: exp(pi i k (x+d)^2 / d) = exp(pi i k x^2 / d) * exp(2 pi i k x + pi i k d) = exp(pi i k x^2 / d) since d is even!
        return np.diag([np.exp(1j * np.pi * k * x * x / d) for x in range(d)])


def diag_phase_wire(moduli, wire, k):
    U = np.array([[1.0 + 0j]])
    for j, d in enumerate(moduli):
        U = np.kron(U, phase_gate_1d(d, k) if j == wire else np.eye(d, dtype=complex))
    return U


def cz_gate(moduli, w1, w2, k):
    """Symmetric cross-phase |x> -> exp(2 pi i k x_{w1} x_{w2} / gcd(d1, d2)) (valid Clifford!)."""
    g = math.gcd(moduli[w1], moduli[w2])
    elems = group_elements(moduli)
    diag = [np.exp(2j * np.pi * k * x[w1] * x[w2] / g) for x in elems]
    return np.diag(diag)


def cnot_gate(moduli, ctrl, targ, k):
    """Linear shear x_targ -> x_targ + k * (d_targ / g) * x_ctrl (well-defined mod d_targ)."""
    d_c, d_t = moduli[ctrl], moduli[targ]
    g = math.gcd(d_c, d_t)
    step = (d_t // g) * k
    elems = group_elements(moduli)
    N = len(elems)
    P = np.zeros((N, N), dtype=complex)
    for ix, x in enumerate(elems):
        y = list(x)
        y[targ] = (y[targ] + step * x[ctrl]) % d_t
        P[elem_to_idx(y, moduli), ix] = 1.0
    return P


def random_abelian_clifford(moduli, rng, steps=12):
    N = math.prod(moduli)
    n = len(moduli)
    U = np.eye(N, dtype=complex)
    for _ in range(steps):
        choice = int(rng.integers(0, 5))
        if choice == 0:
            w = int(rng.integers(0, n))
            U = partial_fourier(moduli, w) @ U
        elif choice == 1:
            w = int(rng.integers(0, n))
            k = int(rng.integers(1, moduli[w]))
            U = diag_phase_wire(moduli, w, k) @ U
        elif choice == 2 and n >= 2:
            w1, w2 = rng.choice(n, size=2, replace=False)
            k = int(rng.integers(1, math.gcd(moduli[w1], moduli[w2]) + 1))
            U = cz_gate(moduli, int(w1), int(w2), k) @ U
        elif choice == 3 and n >= 2:
            w1, w2 = rng.choice(n, size=2, replace=False)
            k = int(rng.integers(1, math.gcd(moduli[w1], moduli[w2]) + 1))
            U = cnot_gate(moduli, int(w1), int(w2), k) @ U
        else:
            a = tuple(int(rng.integers(0, d)) for d in moduli)
            b = tuple(int(rng.integers(0, d)) for d in moduli)
            U = weyl_Z(b, moduli) @ weyl_X(a, moduli) @ U
    return U


def verify_abelian_bruhat(U, moduli):
    r"""Extract B: A^hat -> A by conjugating Z(e_j), compute im(B), and verify
    Theorem 4 directly: U = P1 D1 (I_{N/M_B} \otimes F_{im(B)}) D2 P2."""
    elems = group_elements(moduli)
    N = len(elems)
    n = len(moduli)
    # Build Pauli lookup for Z(b) X(a)
    paulis = []
    for a in elems:
        Xa = weyl_X(a, moduli)
        for b in elems:
            Zb = weyl_Z(b, moduli)
            paulis.append((a, b, Zb @ Xa))

    def identify(W):
        for a, b, op in paulis:
            if abs(abs(np.vdot(op, W)) - N) < 1e-7:
                return a, b
        raise ValueError("Not a Weyl-Heisenberg operator!")

    # Compute B on generators e_j of A^hat = A
    B_gens = []
    for j in range(n):
        ej = tuple(1 if i == j else 0 for i in range(n))
        a_out, _ = identify(U @ weyl_Z(ej, moduli) @ U.conj().T)
        B_gens.append(a_out)

    def apply_B(b):
        res = tuple(0 for _ in range(n))
        for bj, g in zip(b, B_gens):
            for _ in range(bj):
                res = add_mod(res, g, moduli)
        return res

    # Compute im(B) and B^\vee (dual map: chi(B^\vee psi) = psi(B chi))
    im_B = sorted({apply_B(b) for b in elems})
    M_B = len(im_B)
    assert N % M_B == 0

    # Check column support sizes and max entry
    max_entry = float(np.max(np.abs(U)))
    assert abs(max_entry - M_B ** (-0.5)) < 1e-9
    for ix in range(N):
        supp_idx = [iy for iy in range(N) if abs(U[iy, ix]) > 1e-9]
        assert len(supp_idx) == M_B

    # Group columns by identical support set (the N / M_B blocks)
    blocks = {}
    for ix in range(N):
        supp = tuple(iy for iy in range(N) if abs(U[iy, ix]) > 1e-9)
        blocks.setdefault(supp, []).append(ix)
    assert len(blocks) == N // M_B

    # For each block, verify it is monomially equivalent to F_{im(B)}!
    # Pick a preimage v(g) for each g in im(B) and verify via our exact formula:
    # Normalize row 0 and col 0 of each block to 1 (dephasing by D_L, D_R);
    # the resulting M_B x M_B matrix must match F_{im(B)} up to column permutation!
    # Even simpler: check directly using the exact pairing <g, h> = pairing(v_g, h_u)
    # where y = y0 - g (g in im(B)) and x = x0 + h (h in im(B^vee)).
    pre_B = {}
    for b in elems:
        g = apply_B(b)
        if g not in pre_B:
            pre_B[g] = b

    # Compute B^vee on generators by conjugating U^\dagger Z(e_j) U
    Bv_gens = []
    for j in range(n):
        ej = tuple(1 if i == j else 0 for i in range(n))
        a_out, _ = identify(U.conj().T @ weyl_Z(ej, moduli) @ U)
        # M(U^{-1}) has Z->X block -B^vee, so negate a_out
        neg_a = tuple((-c) % d for c, d in zip(a_out, moduli))
        Bv_gens.append(neg_a)

    def apply_Bv(u):
        res = tuple(0 for _ in range(n))
        for uj, g in zip(u, Bv_gens):
            for _ in range(uj):
                res = add_mod(res, g, moduli)
        return res

    im_Bv = sorted({apply_Bv(u) for u in elems})
    assert len(im_Bv) == M_B
    pre_Bv = {}
    for u in elems:
        h = apply_Bv(u)
        if h not in pre_Bv:
            pre_Bv[h] = u

    # Reference Fourier matrix F_{im(B)} indexed by im_B x im_Bv
    F_ref = np.zeros((M_B, M_B), dtype=complex)
    for ig, g in enumerate(im_B):
        vg = pre_B[g]
        for ih, h in enumerate(im_Bv):
            F_ref[ig, ih] = pairing(vg, h, moduli) / np.sqrt(M_B)
    assert np.max(np.abs(F_ref.conj().T @ F_ref - np.eye(M_B))) < 1e-10

    max_err = 0.0
    for supp, cols in blocks.items():
        assert len(cols) == M_B
        x0 = elems[cols[0]]
        y0 = elems[supp[0]]
        # Order rows by y0 - g (g in im_B) and cols by x0 + h (h in im_Bv)
        row_order = [elem_to_idx(sub_mod(y0, g, moduli), moduli) for g in im_B]
        col_order = [elem_to_idx(add_mod(x0, h, moduli), moduli) for h in im_Bv]
        assert set(row_order) == set(supp)
        assert set(col_order) == set(cols)
        sub = U[np.ix_(row_order, col_order)]
        # Dephase using row 0 and col 0: since F_ref[0, :] = F_ref[:, 0] = 1/sqrt(M_B),
        # D_L[i] = sub[i, 0] / sub[0, 0], D_R[j] = sub[0, j] * sqrt(M_B)
        dL = sub[:, 0] / sub[0, 0]
        dR = sub[0, :] * np.sqrt(M_B)
        recon = np.diag(dL) @ F_ref @ np.diag(dR)
        err = float(np.max(np.abs(sub - recon)))
        max_err = max(max_err, err)

    return M_B, max_err


def run_check1_abelian(rng):
    cases = [
        ((4,), 15),
        ((6,), 15),
        ((9,), 15),
        ((2, 4), 15),
        ((4, 4), 15),
    ]
    summary = []
    for moduli, trials in cases:
        orders_seen = set()
        max_err = 0.0
        unitaries = []
        # Include deterministic intermediate-divisor Cliffords F^\dagger Delta_k F for 1D composite moduli
        if len(moduli) == 1:
            d = moduli[0]
            Fd = dft_1d(d)
            for k in range(1, d):
                if math.gcd(k, d) > 1:
                    unitaries.append(Fd.conj().T @ phase_gate_1d(d, k) @ Fd)
        unitaries.extend(random_abelian_clifford(moduli, rng, steps=10) for _ in range(trials))
        for U in unitaries:
            M_B, err = verify_abelian_bruhat(U, moduli)
            orders_seen.add(M_B)
            max_err = max(max_err, err)
        assert max_err < 1e-11
        summary.append({
            "moduli": list(moduli),
            "N": math.prod(moduli),
            "tested": len(unitaries),
            "im_B_orders_seen": sorted(orders_seen),
            "max_recon_err": max_err,
        })
    return summary


# ---------------------------------------------------------------------------
# Part 2: AME(6, 2) LC-Orbit Fourier-Rank Spectrum (all 3^6 = 729 frames)
# ---------------------------------------------------------------------------

def mat_rank_f2(M):
    A = (M.copy() % 2).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i, c] == 1), None)
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        r += 1
    return r


def find_ame62_graph():
    """Find a 6-vertex graph whose adjacency matrix Gamma over F_2 has all 20
    3x3 balanced off-diagonal blocks invertible (standard AME(6, 2) graph state)."""
    # Known AME(6, 2) graph: 5-wheel (center 5 connected to 0..4) + 5-cycle 0-1-2-3-4-0?
    # Let's check 5-wheel first, or search deterministically among 6-vertex graphs.
    edges_w5 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 5), (2, 5), (3, 5), (4, 5)]
    G = np.zeros((6, 6), dtype=int)
    for i, j in edges_w5:
        G[i, j] = G[j, i] = 1
    cuts = list(itertools.combinations(range(6), 3))
    if all(mat_rank_f2(G[np.ix_([i for i in range(6) if i not in A], A)]) == 3 for A in cuts):
        return G
    # Fallback: deterministic search over 15 edges
    edge_list = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    for mask in range(1 << 15):
        G = np.zeros((6, 6), dtype=int)
        for bit, (i, j) in enumerate(edge_list):
            if (mask >> bit) & 1:
                G[i, j] = G[j, i] = 1
        if all(mat_rank_f2(G[np.ix_([i for i in range(6) if i not in A], A)]) == 3 for A in cuts):
            return G
    raise RuntimeError("No AME(6, 2) graph found")


def run_check2_ame62_lc_orbit():
    Gamma = find_ame62_graph()
    # Build 6-qubit graph state |Gamma> = 2^{-3} sum_x (-1)^{x^T Gamma_upper x} |x>
    psi = np.zeros(64, dtype=complex)
    for x in range(64):
        bits = [(x >> (5 - j)) & 1 for j in range(6)]
        quad = 0
        for i in range(6):
            for j in range(i + 1, 6):
                if Gamma[i, j]:
                    quad ^= (bits[i] & bits[j])
        psi[x] = ((-1.0) ** quad) / 8.0

    # Three single-qubit Clifford coset representatives modulo monomial Cliffords: I, H, H*S
    I2 = np.eye(2, dtype=complex)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / np.sqrt(2.0)
    S2 = np.array([[1.0, 0.0], [0.0, 1j]], dtype=complex)
    reps = [I2, H2, H2 @ S2]

    cuts = list(itertools.combinations(range(6), 3))
    rank_counts = {}
    all_cut_independent = True

    for choices in itertools.product(range(3), repeat=6):
        # Apply tensor product of single-qubit reps to psi
        state = psi.reshape((2, 2, 2, 2, 2, 2))
        for q in range(6):
            state = np.tensordot(reps[choices[q]], state, axes=([1], [q]))
            state = np.moveaxis(state, 0, q)
        vec = state.reshape(64)
        supp_size = int(np.sum(np.abs(vec) > 1e-10))
        k = int(round(math.log2(supp_size)))
        assert 2 ** k == supp_size
        r_pred = k - 3

        # Verify across ALL 20 balanced cuts that every column of T_{A->B} has
        # support size 2^{r_pred} (hence Fourier rank = r_pred, cut-independent!)
        for A in cuts:
            B = tuple(i for i in range(6) if i not in A)
            T = np.transpose(state, B + A).reshape((8, 8))
            col_supps = {int(np.sum(np.abs(T[:, c]) > 1e-10)) for c in range(8)}
            if col_supps != {2 ** r_pred}:
                all_cut_independent = False
                raise AssertionError(f"Cut dependence detected: {col_supps} vs {2**r_pred}")

        rank_counts[r_pred] = rank_counts.get(r_pred, 0) + 1

    assert all_cut_independent
    assert 0 not in rank_counts
    return {
        "ame62_Gamma": Gamma.tolist(),
        "total_lc_cosets_checked": 729,
        "all_20_cuts_independent_in_every_coset": all_cut_independent,
        "lc_orbit_rank_spectrum": sorted(rank_counts.keys()),
        "lc_orbit_rank_histogram": {str(k): v for k, v in sorted(rank_counts.items())},
        "min_fourier_rank_over_all_lc": min(rank_counts.keys()),
        "max_fourier_rank_over_all_lc": max(rank_counts.keys()),
    }


def check_certificate(path):
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    assert cert["status"] == "PASS"
    for row in cert["check1_abelian"]:
        assert row["max_recon_err"] < 1e-11
        assert len(row["im_B_orders_seen"]) >= 2
    c2 = cert["check2_ame62_lc_orbit"]
    assert c2["total_lc_cosets_checked"] == 729
    assert c2["all_20_cuts_independent_in_every_coset"] is True
    assert c2["min_fourier_rank_over_all_lc"] >= 1
    assert c2["max_fourier_rank_over_all_lc"] == 3
    print("CHECK OK: all abelian Clifford and AME(6,2) certificates verified.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=20261230)
    parser.add_argument("--check", type=str, default=None)
    args = parser.parse_args()

    if args.check:
        check_certificate(args.check)
        return

    rng = np.random.default_rng(args.seed)
    cert = {
        "seed": args.seed,
        "status": "PASS",
        "check1_abelian": run_check1_abelian(rng),
        "check2_ame62_lc_orbit": run_check2_ame62_lc_orbit(),
    }
    print(json.dumps(cert, indent=2))


if __name__ == "__main__":
    main()
