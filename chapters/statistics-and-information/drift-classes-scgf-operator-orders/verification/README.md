# Verification bundle for structured linear-diffusion operator orders

`verify_drift_orders.py` uses only the Python 3 standard library, runs
deterministically on a single thread (about 29 s, 23 MB peak RSS on Linux), and
reproduces `verify_drift_orders.txt` byte-for-byte.

## What each section checks

1. **Galois-module and sum-vs-individual checks (§1):** Exact `Q(w)` and
   two-prime `F_p(c)` checks (`p = 1000000007, 1000000009`) for generic `n = 2`,
   real-plus-normal `n = 3` (asserting `ord(s_0) = 1`, `ord_cent = ord_hom = 2`,
   `ord_odd = 3`), normal distinct-ratio and equal-ratio `n = 4`, and the
   complexified `M_2(C)` pair with zero (certified `S_4`) and nonzero
   `tr(A_2 - A_1)`.
2. **Low-rank skew drifts (§2):** Monicity- and sign-enforced `W(D_n)` prime
   certificates for rank-2 skew witnesses at `n = 3, 4, 5`; positive definiteness
   of `S` (`n = 3..6`), regular-singularity assertions, two-prime `F_p(w)`
   degree scaling, and exact indicial roots `{0, ..., q-1}` at `w = \infty` for
   all eight pairs `(n, m)` with `3 \le n \le 6`; arithmetic check of Bostan et
   al. (2007) Theorem 1 (`(11n^2 - 11n + 6)/2` for `D_Y = 2n`,
   `(7n^2 - 9n + 6)/2` for `D_Y = n`); 80-digit polar-decomposition realization
   at `n = 4, \varepsilon = 0.01`; and factored equalities for the
   indecomposable `n = 3` and `n = 4` collapses.
3. **Circulant and block-circulant drifts (§3):** Closed-form root checks for
   circulants `n = 2..8`, the directed `5`-cycle at `\mu = \phi^2`, and the
   skew `6`-cycle `2I + (C - C^T)`; block-DFT decoupling and nonzero
   `tr(B_1^* - B_1)` for `b = 3, d = 2`; and two-prime `F_p(c)` verification
   that two generic `M_2(C)` blocks with nonzero trace difference share the line
   `\mathbb{C} \cdot c`, reducing `ord_odd` from `8` to `7`.
4. **Block-triangular, Jordan, and skew-Hamiltonian drifts (§4):** Exact
   Chebyshev identity `Q_{2m} = Q_m^2 - (\tau r T_{m-1})^2` in `\mathbb{Z}[\xi, x]`
   for `m = 1..4`; monicity-enforced `S_{2m}` certificates for `J_2(2), J_4(1),
   J_4(2), J_4(3), J_6(2)` and `B = \mathrm{diag}(2,3), v = (1,1)`; exceptional
   fiber root `r = -3` of `J_4(3)` at `\tau = 1/3` and `S_3` certificate for the
   nilpotent `J_4(0)` cubic; two-prime `F_p(\tau)` orders for `J_{2m}(2)`
   (`m = 1,2,3`); `W(D_3), W(D_5)` certificates for `J_3(2), J_5(2)`; rank-1
   (`m=3`), symmetric (`m=2` `S_4` certs for both `tr(E) \ne 0` and `tr(E) = 0`,
   `m=3` identity, and biquadratic sign `-(det E)\tau^2` giving `f(1,1) = 90`),
   scalar-coupled (`m=2` `S_4` cert, squarefree `Q(Y, 0)`, and two-prime
   `ord_odd = 3`; `m=3` `W(D_6)` cert), and skew-Hamiltonian checks (`M_1(H)`
   and `M_2(H)` common skew `S_0` dimension `0`, `diag(B, B^T)` identity
   `Q_A = Q_B^2` at `m=3` on 7 points, `m=2` `W(D_2)` polynomial on 5 points,
   and `m=3` Routh-Hurwitz stability, `Q=g^2` on 7 points, and `W(D_3)` cert).
5. **Graph-supported, codimension-1 cycle, and Kronecker drifts (§5):**
   `W(D_4)` certificates for `P_4`, `C_4`, `K_{1,3}`, and a directed
   upper-triangular path; 5 seeded Youla-basis coefficient checks for
   `K^2 = -I_4`, stability, squarefree `Q(Y, 0)`, `|S| = 2`, exact `S_4`
   certificate, and two-prime `ord_odd = 3` on the cycle-supported witness
   `A_{\mathrm{sp}}`; and `P_A = P_B^2` on 5 points for `B \otimes I_2`
   (`n = 6`).
6. **Independent 80-digit power-series residual check (§6):** Direct matrix
   equality `Q_4(\mathrm{direct}) == Q_4(\mathrm{Chebyshev})` for `J_4(2)`, and
   evaluation of `J_4(2)`'s exact `\mathbb{Q}(\tau)` order-3 operator on an
   80-digit Newton series for `s_4(\tau)` at `\tau = 4/5` (`w = 9/25`), yielding
   residual `2.25e-76` and Wronskian `-0.848102`.

## Replay and checksums

Run from this directory:

    python3 -B verify_drift_orders.py > verify_drift_orders.txt
    python3 -B verify_drift_orders.py --check

Expected final line of `--check`:

    CHECK OK: regenerated output matches verify_drift_orders.txt byte-for-byte.

SHA-256 checksums:

- `verify_drift_orders.py`: `e859058aa70d7ad21c676ef498c44b29ed7546fc615fd3adb2bbd3740aa388f1`
- `verify_drift_orders.txt`: `86f7aea1598d9c5950a21457c8a62135b68d2d7716619ba970935cd9ff272378`

## Trust boundary

Prime certificates establish Galois-group equalities over `\mathbb{C}(w)` or
`\mathbb{C}(\tau)` for the stated integer witnesses (and generically where
combined with the persistence lemma in the chapter text). Finite-range degree
tables in §2b and the certified small Jordan blocks do not settle infinite-`m`
sharpness for `J_{2m}(\lambda)` (`m \ge 4`) or `J_{2m+1}(\lambda)` (`m \ge 3`),
nor general-`n` non-cancellation at `w = \infty`.
