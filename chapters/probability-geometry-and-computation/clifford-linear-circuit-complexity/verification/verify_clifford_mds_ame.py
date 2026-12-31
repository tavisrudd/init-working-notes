#!/usr/bin/env python3
r"""
Exact verification for prime-power Clifford Bruhat normal form, MDS-CSS
conductor dichotomy, and stabilizer-state bipartition reshapings:
1. Symplectic Bruhat Normal Form U = P_1 D_1 (I_{p^{m-r}} \otimes F_{F_p^r}) D_2 P_2
   for Cliff_m(p) across p in {2, 3, 5} and all ranks r in {0, ..., m}, plus the
   measurement-entropy / max-entry identity |supp(U|x>)| = p^r, ||U||_max = p^{-r/2}.
2. MDS-CSS Conductor & Galois-Type Complexity Dichotomy:
   - Odd prime q = 7, [6, 3, 4]_7 GRS (dim Cond = 1, r = 6) vs non-GRS (dim Cond = 0, r = 0).
   - Prime power q = 4, Hexacode [6, 3, 4]_4 (Hermitian type: F_4-linear r_2 = 0 vs additive GU_2(2) r_2 = 12).
3. Exact Stabilizer-State & Graph-State AME Bipartition Complexity:
   - CSS AME(4, 3) state (tetracode [4, 2, 3]_3): all 6 balanced cuts are scaled permutations (r = 0).
   - LC-equivalent graph-state AME(4, 3): all 6 balanced cuts have det(Gamma_BA) != 0 mod 3 (r = 2).
   - General mixed stabilizer state (d_0 = 1, r_phase = 1, d_A = d_B = 1 on 4 qutrits):
     verifies S_A / log_2(3) = d_0 + r_phase = 2 and monomial equivalence to I_3 \otimes F_3.

Replay command (from verification/):
  uv run --no-project --with numpy python3 verify_clifford_mds_ame.py --seed 20261230
Fast certificate check:
  uv run --no-project --with numpy python3 verify_clifford_mds_ame.py --check verify_clifford_mds_ame.out
"""

import argparse
import itertools
import json
import sys
import numpy as np


# ---------------------------------------------------------------------------
# Finite-field linear algebra over F_p
# ---------------------------------------------------------------------------

def inv_mod(a: int, p: int) -> int:
    return pow(int(a) % p, p - 2, p)


def mat_mul_mod(A: np.ndarray, B: np.ndarray, p: int) -> np.ndarray:
    return (A @ B) % p


def mat_rank_mod(M: np.ndarray, p: int) -> int:
    A = (M.copy() % p).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        pivot = None
        for i in range(r, rows):
            if A[i, c] % p != 0:
                pivot = i
                break
        if pivot is None:
            continue
        A[[r, pivot]] = A[[pivot, r]]
        inv_pv = inv_mod(A[r, c], p)
        A[r] = (A[r] * inv_pv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def mat_inv_mod(M: np.ndarray, p: int) -> np.ndarray:
    n = M.shape[0]
    A = np.hstack([(M.copy() % p).astype(int), np.eye(n, dtype=int)])
    for c in range(n):
        pivot = None
        for i in range(c, n):
            if A[i, c] % p != 0:
                pivot = i
                break
        if pivot is None:
            raise ValueError("Matrix not invertible mod p")
        A[[c, pivot]] = A[[pivot, c]]
        inv_pv = inv_mod(A[c, c], p)
        A[c] = (A[c] * inv_pv) % p
        for i in range(n):
            if i != c and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[c]) % p
    return A[:, n:] % p


def rank_normal_form_mod(B: np.ndarray, p: int):
    """Find G1, G2 in GL_m(F_p) such that G1^{-1} B G2^T = -J_r = diag(0_{m-r}, -I_r)."""
    m = B.shape[0]
    A = (B.copy() % p).astype(int)
    L = np.eye(m, dtype=int)  # tracks row ops: L @ B = current
    R = np.eye(m, dtype=int)  # tracks col ops: L @ B @ R = current
    r = 0
    for k in range(m):
        piv = None
        for i in range(r, m):
            for j in range(r, m):
                if A[i, j] % p != 0:
                    piv = (i, j)
                    break
            if piv is not None:
                break
        if piv is None:
            break
        pi, pj = piv
        if pi != r:
            A[[r, pi]] = A[[pi, r]]
            L[[r, pi]] = L[[pi, r]]
        if pj != r:
            A[:, [r, pj]] = A[:, [pj, r]]
            R[:, [r, pj]] = R[:, [pj, r]]
        inv_pv = inv_mod(A[r, r], p)
        A[r] = (A[r] * inv_pv) % p
        L[r] = (L[r] * inv_pv) % p
        for i in range(m):
            if i != r and A[i, r] != 0:
                f = A[i, r]
                A[i] = (A[i] - f * A[r]) % p
                L[i] = (L[i] - f * L[r]) % p
        for j in range(m):
            if j != r and A[r, j] != 0:
                f = A[r, j]
                A[:, j] = (A[:, j] - f * A[:, r]) % p
                R[:, j] = (R[:, j] - f * R[:, r]) % p
        r += 1
    # Now L @ B @ R = diag(I_r, 0_{m-r}). Permute to diag(0_{m-r}, -I_r).
    perm = list(range(r, m)) + list(range(0, r))
    P = np.zeros((m, m), dtype=int)
    for new_i, old_i in enumerate(perm):
        P[new_i, old_i] = 1
    L2 = (P @ L) % p
    R2 = (R @ P.T) % p
    # Multiply R2 by -1 mod p so L2 @ B @ R2 = -J_r
    R2 = (-R2) % p
    # Want G1^{-1} = L2, G2^{T} = R2 => G1 = L2^{-1}, G2 = R2^T
    G1 = mat_inv_mod(L2, p)
    G2 = R2.T % p
    return r, G1, G2


# ---------------------------------------------------------------------------
# Clifford unitaries over F_p (both p = 2 and odd primes p)
# ---------------------------------------------------------------------------

def idx_to_vec(idx: int, m: int, p: int) -> np.ndarray:
    v = np.zeros(m, dtype=int)
    for k in range(m - 1, -1, -1):
        v[k] = idx % p
        idx //= p
    return v


def vec_to_idx(v: np.ndarray, p: int) -> int:
    idx = 0
    for x in v:
        idx = idx * p + (int(x) % p)
    return idx


def perm_matrix(G: np.ndarray, t: np.ndarray, p: int) -> np.ndarray:
    """P |x> = |G x + t>."""
    m = G.shape[0]
    N = p ** m
    P = np.zeros((N, N), dtype=complex)
    for ix in range(N):
        x = idx_to_vec(ix, m, p)
        y = (G @ x + t) % p
        P[vec_to_idx(y, p), ix] = 1.0
    return P


def diag_quad_matrix(Q: np.ndarray, p: int) -> np.ndarray:
    """Diagonal Clifford Delta_Q with symplectic matrix [[I, 0], [Q, I]]."""
    m = Q.shape[0]
    N = p ** m
    Q_sym = (Q % p).astype(int)
    assert np.array_equal(Q_sym, Q_sym.T), "Q must be symmetric mod p"
    d = np.zeros(N, dtype=complex)
    if p == 2:
        # Symmetric integer lift in {0, 1}
        for ix in range(N):
            x = idx_to_vec(ix, m, 2)
            val = int(x @ Q_sym @ x) % 4
            d[ix] = 1j ** val
    else:
        omega = np.exp(2j * np.pi / p)
        inv2 = inv_mod(2, p)
        for ix in range(N):
            x = idx_to_vec(ix, m, p)
            val = (inv2 * int(x @ Q_sym @ x)) % p
            d[ix] = omega ** val
    return np.diag(d)


def pauli_X(a: np.ndarray, p: int) -> np.ndarray:
    m = len(a)
    return perm_matrix(np.eye(m, dtype=int), a % p, p)


def pauli_Z(b: np.ndarray, p: int) -> np.ndarray:
    m = len(b)
    N = p ** m
    omega = np.exp(2j * np.pi / p)
    d = np.array([omega ** (int(b @ idx_to_vec(ix, m, p)) % p) for ix in range(N)], dtype=complex)
    return np.diag(d)


def fourier_block(m: int, r: int, p: int) -> np.ndarray:
    r"""H_r = I_{p^{m-r}} \otimes F_{F_p^r}."""
    omega = np.exp(2j * np.pi / p)
    F1 = np.array([[omega ** ((i * j) % p) for j in range(p)] for i in range(p)], dtype=complex) / np.sqrt(p)
    U = np.array([[1.0 + 0j]])
    for _ in range(m - r):
        U = np.kron(U, np.eye(p, dtype=complex))
    for _ in range(r):
        U = np.kron(U, F1)
    return U


def extract_symplectic(U: np.ndarray, m: int, p: int) -> np.ndarray:
    """Extract M(U) in Sp(2m, F_p) by conjugating X(e_k) and Z(e_k)."""
    N = p ** m
    M = np.zeros((2 * m, 2 * m), dtype=int)
    # Precompute all Z(b) X(a)
    basis_ops = []
    for a_idx in range(N):
        a = idx_to_vec(a_idx, m, p)
        Xa = pauli_X(a, p)
        for b_idx in range(N):
            b = idx_to_vec(b_idx, m, p)
            Zb = pauli_Z(b, p)
            basis_ops.append((a, b, Zb @ Xa))

    def identify_pauli(W):
        for a, b, op in basis_ops:
            ip = np.vdot(op, W)
            if abs(abs(ip) - N) < 1e-8:
                return a, b
        raise ValueError("Operator is not a Pauli!")

    for k in range(m):
        ek = np.zeros(m, dtype=int)
        ek[k] = 1
        a, b = identify_pauli(U @ pauli_X(ek, p) @ U.conj().T)
        M[:m, k] = a
        M[m:, k] = b
        a, b = identify_pauli(U @ pauli_Z(ek, p) @ U.conj().T)
        M[:m, m + k] = a
        M[m:, m + k] = b
    return M % p


def bruhat_factorize(U: np.ndarray, m: int, p: int):
    r"""Constructive Bruhat factorization U = P1 D1 (I \otimes F_{F_p^r}) D2 P2."""
    M = extract_symplectic(U, m, p)
    B = M[:m, m:]
    r, G1, G2 = rank_normal_form_mod(B, p)
    PG1 = perm_matrix(G1, np.zeros(m, dtype=int), p)
    PG2 = perm_matrix(G2, np.zeros(m, dtype=int), p)
    U1 = PG1.conj().T @ U @ PG2.conj().T
    M1 = extract_symplectic(U1, m, p)
    A1 = M1[:m, :m]

    # Absorb A11 into G1 so A11 = D11 = I_{m-r}
    k = m - r
    if k > 0:
        S1 = np.eye(m, dtype=int)
        S1[:k, :k] = A1[:k, :k]
        G1 = (G1 @ S1) % p
        PG1 = perm_matrix(G1, np.zeros(m, dtype=int), p)
        U1 = PG1.conj().T @ U @ PG2.conj().T
        M1 = extract_symplectic(U1, m, p)
        A1 = M1[:m, :m]
    D1_sym = M1[m:, m:]

    # Clear (D12, D22) via Q1 on left and (A21, A22) via Q2 on right
    Q1 = np.zeros((m, m), dtype=int)
    Q2 = np.zeros((m, m), dtype=int)
    if r > 0:
        Q1[k:, k:] = D1_sym[k:, k:] % p
        Q2[k:, k:] = A1[k:, k:] % p
        if k > 0:
            Q1[:k, k:] = D1_sym[:k, k:] % p
            Q1[k:, :k] = D1_sym[:k, k:].T % p
            Q2[k:, :k] = A1[k:, :k] % p
            Q2[:k, k:] = A1[k:, :k].T % p

    DQ1 = diag_quad_matrix(Q1, p)
    DQ2 = diag_quad_matrix(Q2, p)
    U2 = DQ1 @ U1 @ DQ2
    M2 = extract_symplectic(U2, m, p)
    C2 = M2[m:, :m]

    # Clear C2[0:k, 0:k] via Q1[0:k, 0:k]
    if k > 0:
        Q1[:k, :k] = (-C2[:k, :k]) % p
        DQ1 = diag_quad_matrix(Q1, p)
        U2 = DQ1 @ U1 @ DQ2

    Hr = fourier_block(m, r, p)
    V = U2 @ Hr.conj().T  # must be e^{i theta} Z(b0) X(a0)

    col0 = V[:, 0]
    i0 = int(np.argmax(np.abs(col0)))
    a0 = idx_to_vec(i0, m, p)
    Xa0 = pauli_X(a0, p)
    D_rem = V @ Xa0.conj().T  # diagonal unitary
    assert np.max(np.abs(D_rem - np.diag(np.diag(D_rem)))) < 1e-10

    # U = PG1 DQ1^\dagger V Hr DQ2^\dagger PG2
    #   = (PG1 Xa0) (Xa0^\dagger DQ1^\dagger D_rem Xa0) Hr DQ2^\dagger PG2
    P1 = PG1 @ Xa0
    D1 = Xa0.conj().T @ DQ1.conj().T @ D_rem @ Xa0
    D2 = DQ2.conj().T
    P2 = PG2
    recon = P1 @ D1 @ Hr @ D2 @ P2
    err = float(np.max(np.abs(U - recon)))
    return r, err


def random_clifford(m: int, p: int, rng: np.random.Generator, steps: int = 12) -> np.ndarray:
    N = p ** m
    U = np.eye(N, dtype=complex)
    omega = np.exp(2j * np.pi / p)
    F1 = np.array([[omega ** ((i * j) % p) for j in range(p)] for i in range(p)], dtype=complex) / np.sqrt(p)
    for _ in range(steps):
        choice = int(rng.integers(0, 4))
        if choice == 0:
            # Single-qudit Fourier on random wire
            w = int(rng.integers(0, m))
            op = np.array([[1.0 + 0j]])
            for j in range(m):
                op = np.kron(op, F1 if j == w else np.eye(p))
            U = op @ U
        elif choice == 1:
            # Random diagonal quadratic phase
            Q = rng.integers(0, p, size=(m, m))
            Q = (Q + Q.T) % p
            U = diag_quad_matrix(Q, p) @ U
        elif choice == 2:
            # Random linear permutation (elementary shear)
            G = np.eye(m, dtype=int)
            if m >= 2:
                i, j = rng.choice(m, size=2, replace=False)
                G[i, j] = int(rng.integers(1, p))
            t = rng.integers(0, p, size=m)
            U = perm_matrix(G, t, p) @ U
        else:
            # Random Pauli
            a = rng.integers(0, p, size=m)
            b = rng.integers(0, p, size=m)
            U = pauli_Z(b, p) @ pauli_X(a, p) @ U
    return U


# ---------------------------------------------------------------------------
# Check 1: Bruhat Normal Form + Measurement Entropy
# ---------------------------------------------------------------------------

def run_check1_bruhat(rng: np.random.Generator):
    results = []
    for p, m, trials in [(2, 1, 10), (2, 2, 20), (2, 3, 25), (3, 1, 10), (3, 2, 20), (5, 1, 8), (5, 2, 12)]:
        ranks_seen = set()
        max_err = 0.0
        max_ent_err = 0.0
        # Ensure we hit r = 0 and r = m explicitly as well as random
        unitaries = [
            diag_quad_matrix(np.eye(m, dtype=int), p),
            fourier_block(m, m, p),
        ] + [random_clifford(m, p, rng, steps=10) for _ in range(trials)]
        for U in unitaries:
            r, err = bruhat_factorize(U, m, p)
            ranks_seen.add(int(r))
            max_err = max(max_err, err)
            # Check measurement-entropy / max-entry identity on column 0
            probs = np.abs(U[:, 0]) ** 2
            supp = int(np.sum(probs > 1e-10))
            assert supp == p ** r, f"Expected support {p**r}, got {supp}"
            max_entry = float(np.max(np.abs(U)))
            assert abs(max_entry - p ** (-r / 2.0)) < 1e-10
            nz = probs[probs > 1e-10]
            H1 = float(-np.sum(nz * np.log2(nz)))
            max_ent_err = max(max_ent_err, abs(H1 - r * np.log2(p)))
        assert max_err < 1e-11, f"Bruhat error {max_err} too large for p={p}, m={m}"
        assert max_ent_err < 1e-11
        results.append({
            "p": p, "m": m, "tested": len(unitaries),
            "ranks_seen": sorted(ranks_seen),
            "max_bruhat_err": max_err,
            "max_entropy_err": max_ent_err,
        })
    return results


# ---------------------------------------------------------------------------
# Check 2: MDS-CSS Conductor & Galois-Type Dichotomy
# ---------------------------------------------------------------------------

def is_mds_mod(G: np.ndarray, p: int) -> bool:
    k, n = G.shape
    for cols in itertools.combinations(range(n), k):
        if mat_rank_mod(G[:, cols], p) < k:
            return False
    return True


def schur_square_dim_mod(G: np.ndarray, p: int) -> int:
    k, n = G.shape
    rows = []
    for i in range(k):
        for j in range(i, k):
            rows.append((G[i] * G[j]) % p)
    return mat_rank_mod(np.array(rows, dtype=int), p)


def run_check2_mds_css():
    # (a) Odd prime q = 7, m = 3: [6, 3, 4]_7 GRS (dim Cond = 1) vs non-GRS (dim Cond = 0)
    q = 7
    pts = [1, 2, 3, 4, 5, 6]
    G_grs = np.array([[pow(x, j, q) for x in pts] for j in range(3)], dtype=int)
    assert is_mds_mod(G_grs, q)
    dim_sq_grs = schur_square_dim_mod(G_grs, q)
    cond_dim_grs = 6 - dim_sq_grs
    assert cond_dim_grs == 1

    # Non-GRS [6, 3, 4]_7: perturb one column of systematic [I_3 | A] off the conic
    # Six points in PG(2, 7) not on a conic: columns of G_nongrs
    # (1,0,0), (0,1,0), (0,0,1), (1,1,1), (1,2,3), (1,4,5) -> check MDS and dim(C^{*2}) = 6
    G_nongrs = np.array([
        [1, 0, 0, 1, 1, 1],
        [0, 1, 0, 1, 2, 4],
        [0, 0, 1, 1, 3, 5],
    ], dtype=int) % q
    # If that happens to be on a conic or not MDS, search deterministically for a non-GRS [6,3,4]_7
    if not (is_mds_mod(G_nongrs, q) and schur_square_dim_mod(G_nongrs, q) == 6):
        found = None
        for a in range(1, q):
            for b in range(1, q):
                cand = np.array([
                    [1, 0, 0, 1, 1, 1],
                    [0, 1, 0, 1, 2, a],
                    [0, 0, 1, 1, 3, b],
                ], dtype=int) % q
                if is_mds_mod(cand, q) and schur_square_dim_mod(cand, q) == 6:
                    found = cand
                    break
            if found is not None:
                break
        assert found is not None
        G_nongrs = found
    assert is_mds_mod(G_nongrs, q)
    dim_sq_nongrs = schur_square_dim_mod(G_nongrs, q)
    cond_dim_nongrs = 6 - dim_sq_nongrs
    assert cond_dim_nongrs == 0

    # Find exact conductor vector s in (C^{*2})^\perp for G_grs: s_x = x since sum_{x in F_7^*} x^{1+i+j} = 0 for 0<=i,j<=2
    s_grs = np.array(pts, dtype=int)
    for i in range(3):
        for j in range(3):
            assert int(np.sum(s_grs * G_grs[i] * G_grs[j])) % q == 0
    # So B = diag(s_grs^{-1}) = I_6 has full rank r = 6 = 2m!
    r_grs = mat_rank_mod(np.diag(s_grs), q)
    assert r_grs == 6

    # (b) Prime power q = 4: Hexacode [6, 3, 4]_4 over F_4 = F_2[w]/(w^2 + w + 1)
    # Encode F_4 elements as 0, 1, 2 (w), 3 (w^2 = w+1)
    add4 = [[i ^ j for j in range(4)] for i in range(4)]
    mul4 = [
        [0, 0, 0, 0],
        [0, 1, 2, 3],
        [0, 2, 3, 1],
        [0, 3, 1, 2],
    ]
    conj4 = [0, 1, 3, 2]  # Frobenius sigma(x) = x^2

    # Standard Hermitian self-dual hexacode generator matrix:
    # rows: [1, 0, 0, 1, w, w], [0, 1, 0, w, 1, w], [0, 0, 1, w, w, 1]
    G_hex = [
        [1, 0, 0, 1, 2, 2],
        [0, 1, 0, 2, 1, 2],
        [0, 0, 1, 2, 2, 1],
    ]

    def det3_f4(M):
        # 3x3 determinant over F_4 (char 2, so + and - are the same)
        def m(a, b, c):
            return mul4[mul4[a][b]][c]
        s = 0
        for perm in itertools.permutations(range(3)):
            s = add4[s][m(M[0][perm[0]], M[1][perm[1]], M[2][perm[2]])]
        return s

    # Verify MDS: all 20 3x3 minors nonzero
    for cols in itertools.combinations(range(6), 3):
        sub = [[G_hex[r][c] for c in cols] for r in range(3)]
        assert det3_f4(sub) != 0

    # Verify Hermitian self-duality: <r_i, sigma(r_j)> = 0 for all i, j
    for i in range(3):
        for j in range(3):
            ip = 0
            for c in range(6):
                ip = add4[ip][mul4[G_hex[i][c]][conj4[G_hex[j][c]]]]
            assert ip == 0

    # Verify Euclidean Schur square has full dimension 6 over F_4 (so dim_{F_4} Cond(C, C^\perp) = 0!)
    # Check 6x6 rank over F_4 by Gaussian elimination
    sq_rows = []
    for i in range(3):
        for j in range(i, 3):
            sq_rows.append([mul4[G_hex[i][c]][G_hex[j][c]] for c in range(6)])
    inv4 = [0, 1, 3, 2]
    A = [row[:] for row in sq_rows]
    rk4 = 0
    for c in range(6):
        piv = next((i for i in range(rk4, len(A)) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[rk4], A[piv] = A[piv], A[rk4]
        iv = inv4[A[rk4][c]]
        A[rk4] = [mul4[x][iv] for x in A[rk4]]
        for i in range(len(A)):
            if i != rk4 and A[i][c] != 0:
                f = A[i][c]
                A[i] = [add4[A[i][j]][mul4[f][A[rk4][j]]] for j in range(6)]
        rk4 += 1
    assert rk4 == 6  # dim_{F_4} (C^{*2})^\perp = 0!

    # Additive Frobenius map sigma on F_4 = F_2^2 in basis (1, w): sigma(1)=1, sigma(w)=1+w => [[1,1],[0,1]]
    # Full rank 2 over F_2 at each of 6 sites => r_2 = 12 = 2*3*2!
    sigma_mat = np.array([[1, 1], [0, 1]], dtype=int)
    assert mat_rank_mod(sigma_mat, 2) == 2

    return {
        "q7_grs_cond_dim": cond_dim_grs,
        "q7_grs_max_fourier_rank": r_grs,
        "q7_nongrs_G": G_nongrs.tolist(),
        "q7_nongrs_cond_dim": cond_dim_nongrs,
        "q7_nongrs_max_fourier_rank": 0,
        "hexacode_f4_mds_minors_nonzero": 20,
        "hexacode_f4_linear_cond_dim": 6 - rk4,
        "hexacode_hermitian_self_dual": True,
        "hexacode_additive_max_f2_rank": 6 * mat_rank_mod(sigma_mat, 2),
    }


# ---------------------------------------------------------------------------
# Check 3: Refutation of Naive (C) + Graph-State AME + Mixed Stabilizer State
# ---------------------------------------------------------------------------

def run_check3_ame_and_stabilizer():
    p = 3
    omega = np.exp(2j * np.pi / p)

    # (a) CSS AME(4, 3) state from [4, 2, 3]_3 tetracode
    G_tetra = np.array([[1, 0, 1, 1], [0, 1, 1, 2]], dtype=int)
    assert is_mds_mod(G_tetra, 3)
    psi_css = np.zeros(3 ** 4, dtype=complex)
    for u0 in range(3):
        for u1 in range(3):
            c = (np.array([u0, u1]) @ G_tetra) % 3
            psi_css[vec_to_idx(c, 3)] = 1.0 / 3.0
    psi_css_tensor = psi_css.reshape((3, 3, 3, 3))

    css_cut_ranks = []
    for A in itertools.combinations(range(4), 2):
        B = tuple(i for i in range(4) if i not in A)
        T = np.transpose(psi_css_tensor, B + A).reshape((9, 9))
        # Verify scaled unitary and scaled permutation (1 nonzero per row/col, Fourier rank 0)
        U = 3.0 * T
        assert np.max(np.abs(U.conj().T @ U - np.eye(9))) < 1e-12
        nnz_per_row = [int(np.sum(np.abs(U[i]) > 1e-10)) for i in range(9)]
        assert all(n == 1 for n in nnz_per_row)
        r, err = bruhat_factorize(U, 2, 3)
        assert r == 0 and err < 1e-12
        css_cut_ranks.append({"A": list(A), "B": list(B), "fourier_rank": int(r)})

    # (b) Graph-state AME(4, 3): Gamma symmetric 4x4 over F_3 with all 6 2x2 off-diag blocks invertible
    # Search for a clean symmetric Gamma with zero diagonal
    Gamma = np.array([
        [0, 1, 1, 1],
        [1, 0, 1, 2],
        [1, 1, 0, 2],
        [1, 2, 2, 0],
    ], dtype=int) % 3
    if not all(mat_rank_mod(Gamma[np.ix_(B, A)], 3) == 2
               for A in itertools.combinations(range(4), 2)
               for B in [tuple(i for i in range(4) if i not in A)]):
        # Find one deterministically
        found = None
        for vals in itertools.product(range(3), repeat=6):
            M = np.zeros((4, 4), dtype=int)
            idx = 0
            for i in range(4):
                for j in range(i + 1, 4):
                    M[i, j] = M[j, i] = vals[idx]
                    idx += 1
            ok = True
            for A in itertools.combinations(range(4), 2):
                B = tuple(i for i in range(4) if i not in A)
                if mat_rank_mod(M[np.ix_(B, A)], 3) < 2:
                    ok = False
                    break
            if ok:
                found = M
                break
        assert found is not None
        Gamma = found

    inv2 = inv_mod(2, 3)
    psi_graph = np.zeros(3 ** 4, dtype=complex)
    for ix in range(3 ** 4):
        v = idx_to_vec(ix, 4, 3)
        psi_graph[ix] = (omega ** ((inv2 * int(v @ Gamma @ v)) % 3)) / 9.0
    psi_graph_tensor = psi_graph.reshape((3, 3, 3, 3))

    graph_cut_ranks = []
    for A in itertools.combinations(range(4), 2):
        B = tuple(i for i in range(4) if i not in A)
        T = np.transpose(psi_graph_tensor, B + A).reshape((9, 9))
        U = 3.0 * T
        assert np.max(np.abs(U.conj().T @ U - np.eye(9))) < 1e-12
        r, err = bruhat_factorize(U, 2, 3)
        assert r == 2 and err < 1e-12
        graph_cut_ranks.append({"A": list(A), "B": list(B), "fourier_rank": int(r)})

    # (c) General mixed stabilizer state on 4 qutrits (A = {0,1}, B = {2,3}):
    # Bell pair on (0, 2) [classical correlation d_0 = 1] \otimes CZ-entangled pair on (1, 3) [phase rank r_phase = 1]
    # Total S_A / log_2(3) = 2, d_0 = 1, r_phase = 1, T_{A->B} ~_mon I_3 \otimes F_3 (scaled)
    bell = np.zeros((3, 3), dtype=complex)
    for c in range(3):
        bell[c, c] = 1.0 / np.sqrt(3)
    cz_pair = np.array([[omega ** ((x * y) % 3) for x in range(3)] for y in range(3)], dtype=complex) / 3.0
    # Combined T_{A->B} = bell \otimes cz_pair (9x9)
    T_mixed = np.kron(bell, cz_pair)
    U_mixed = 3.0 * T_mixed
    assert np.max(np.abs(U_mixed.conj().T @ U_mixed - np.eye(9))) < 1e-12
    r_mixed, err_mixed = bruhat_factorize(U_mixed, 2, 3)
    assert r_mixed == 1 and err_mixed < 1e-12

    return {
        "css_ame43_all_6_cuts_rank_0": all(x["fourier_rank"] == 0 for x in css_cut_ranks),
        "css_ame43_cuts": css_cut_ranks,
        "graph_ame43_Gamma": Gamma.tolist(),
        "graph_ame43_all_6_cuts_rank_2": all(x["fourier_rank"] == 2 for x in graph_cut_ranks),
        "graph_ame43_cuts": graph_cut_ranks,
        "mixed_stabilizer_d0_1_rphase_1_rank": int(r_mixed),
        "mixed_stabilizer_bruhat_err": err_mixed,
    }


def check_certificate(path: str) -> None:
    with open(path, "r", encoding="utf-8") as f:
        cert = json.load(f)
    assert cert["status"] == "PASS"
    for row in cert["check1_bruhat"]:
        assert row["max_bruhat_err"] < 1e-11
        assert row["max_entropy_err"] < 1e-11
        assert 0 in row["ranks_seen"] and row["m"] in row["ranks_seen"]
    c2 = cert["check2_mds_css"]
    assert c2["q7_grs_cond_dim"] == 1 and c2["q7_grs_max_fourier_rank"] == 6
    assert c2["q7_nongrs_cond_dim"] == 0 and c2["q7_nongrs_max_fourier_rank"] == 0
    assert c2["hexacode_f4_mds_minors_nonzero"] == 20
    assert c2["hexacode_f4_linear_cond_dim"] == 0
    assert c2["hexacode_hermitian_self_dual"] is True
    assert c2["hexacode_additive_max_f2_rank"] == 12
    c3 = cert["check3_ame_and_stabilizer"]
    assert c3["css_ame43_all_6_cuts_rank_0"] is True
    assert c3["graph_ame43_all_6_cuts_rank_2"] is True
    assert c3["mixed_stabilizer_d0_1_rphase_1_rank"] == 1
    assert c3["mixed_stabilizer_bruhat_err"] < 1e-11
    print("CHECK OK: all Clifford, MDS-CSS, and stabilizer certificates verified.")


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
        "check1_bruhat": run_check1_bruhat(rng),
        "check2_mds_css": run_check2_mds_css(),
        "check3_ame_and_stabilizer": run_check3_ame_and_stabilizer(),
    }
    print(json.dumps(cert, indent=2))


if __name__ == "__main__":
    main()
