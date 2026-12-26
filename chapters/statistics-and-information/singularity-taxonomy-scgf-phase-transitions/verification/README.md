# Verification of exact identities, degrees, and witnesses

`verify_scgf_singularities.py` uses only the Python 3 standard library (`cmath`, `decimal` at precision 60, `fractions`, `io`, `math`, `os`, `sys`), runs single-threaded with zero randomness, and reproduces `verify_scgf_singularities.txt` byte-for-byte in roughly 16 seconds and under 30 MB of memory.

## What each part certifies

- **Section 1 (three-way taxonomy examples):** Exact rational polynomials and minimal operators over `Q(w)` for `A_3`, `A_tac`, and `A_2`; cubic discriminant and simple roots of `A_3(w)` (two strictly in `(0, w_*)`); simple-pole residues, indicial roots `(0, 1, 3)`, and zero logarithmic obstruction of the Taylor recurrence at each apparent pole of `A_3`; symmetric finite-difference smoothness of `s(w)` across the benign positive collision `w_1` alongside `Res(b_2) = -3/2` and exponents `(0, 1/2, 1)`; exact square-root constants `C_w, C_k` at `w_*`; ordinary point check at `w = 0` for the pullback `k = 1/2`; exact Class 2b tacnode identity at `w_t = -9/56` for `A_tac`; and the `n = 2` plane contrast and Legendre tail constant for `A_2`.
- **Section 2 (uncentered Wronskian sign, Fuchs count, Vandermonde matrix, and non-forcing):** Exact check of `\mathrm{W}(r_1', ..., r_n') / (b_0 \mathrm{W}(r_1, ..., r_n)) = (-1)^{n-1}` for `n = 2..5`; verification of the closed-form common-denominator degree formula against the piecewise Fuchs count for `n = 2..9`; exact rational nonvanishing of the `2m x 2m` Vandermonde coefficient matrix at `w = \infty` for `m = 1..4` (`n = 2..9`); modular Hensel evaluation of `b_{n-1}(w)` modulo `(w - w_0)^E` in `\mathbb{F}_p(w)` reconstructing `(\deg\Delta_Y, \deg\mathrm{den}(b_{n-1}), \deg\mathcal{A}_n)` over two primes (`10^9 + 7` and `10^9 + 9`) for tridiagonal drifts `n = 2..7` and over one prime (`10^9 + 7`) for dense drifts `n = 3, 4`; exact certification for `A_noapp` (Proposition "Non-forcing of real apparent poles in `[0, w_*]`"): common-denominator divisibility of `b_0, b_1, b_2`, specialization primes `p = 11, 19, 31` at `w = 1/4`, squarefree degree-4 discriminant with nonsquare ratio `disc(1/4)/disc(1/9)` proving Galois group `W(D_3)` and order 3 for `L_{\mathrm{cent}}`, and negative cubic discriminant proving exactly one real apparent root `w_a < 0`; and the matching `W(D_3)` Galois certification for `A_3` (`p = 7, 13, 61` at `w = 1/4`, squarefree degree-4 discriminant with nonsquare ratio).
- **Section 3 (quartic-edge witnesses, Hermitian pencil, and boundary-basin preemption):**
  - `A_tri` (Proposition "Pure entropy production with `\beta = 1/4` at `n = 4`"): exact identities for `Q_+(Y, 16/9 - \delta)`, `Q_+(Y, 0)`, and `Q_+(Y, 1)`; exact discriminant factorization and common denominator of `L_{\mathrm{tri}}`; double roots at `w = -8/27` (`Y = 4`, remaining quadratic `Y^2 - (56/3)Y + 16` having two distinct positive roots) and `w = 256/81` (`Y = -4`); exact indicial roots at `w = 0, 16/9, 256/81`; rank `3` of the critical Hermitian matrix and Rellich-formula match for `C_w` (`4.44e-16`); 60-digit `Decimal` residual `|L_{\mathrm{tri}}(s)(1)| = 5.157e-27`; scaling checks for `C_w` and Legendre tail checks for `I(-\sigma)`.
  - `A_BT` (Proposition "Non-current Bogdanov--Takens `\beta = 1/4` witness at `n = 2`"): exact indicial roots of `L_{\mathrm{odd}}` at `\kappa = 1` and `\kappa = -3`, and exact arithmetic over `Q(\sqrt{3})` verifying `\det(r I_4 - T_\kappa)` on a `5 x 5` grid of `(r, \kappa)` values as well as `T_1^3 \ne 0` and `T_1^4 = 0`.
  - Hermitian pencil integral cross-check: 800-point midpoint quadrature on `\omega = \tan u` matches the algebraic root sum to `1.11e-15` (`A_BT`) and `7.77e-15` (mixed `V, G`).
  - `A_ind` (Proposition "Boundary-basin preemption for `\mathsf{G} = 0` and indefinite `V`"): Riccati solution residual `< 1e-12`, bisection of `\kappa_{\mathrm{basin}} = 0.335800` and `\kappa_{\mathrm{osc}} = 0.350766`, Lyapunov covariance identity `M_k C_k + C_k M_k^T = 2I` (`5.33e-15`), fourth-order Runge--Kutta integration of `Z(t) = (X(t) - X_-)^{-1}` with step `\Delta t = 0.0002` giving interpolated `t_* \approx 5.016763` (discrete step `5.0168`), and direct Riccati flow convergence below versus blow-up above `\kappa_{\mathrm{basin}}`, plus the `n = 1` current check.

## Scope limits

Exact arithmetic certifies the algebraic statements for `A_noapp`, `A_3`, `A_tri`, `A_BT`, and `m = 1..4` of the Vandermonde construction; the general Vandermonde nonvanishing proof for all `n \ge 2` is analytical in the text. The finite-time escape time `t_* \approx 5.0168` and thresholds for `A_ind`, the 60-digit residuals, and the midpoint quadratures are numerical cross-checks. No formal kernel-checked proof is included.

## Replay commands

Run from this directory (`verification/`):

    python3 -B verify_scgf_singularities.py > verify_scgf_singularities.txt
    python3 -B verify_scgf_singularities.py --check

The `--check` command must exit `0` and print `CHECK OK: regenerated output matches verify_scgf_singularities.txt byte-for-byte.`

## SHA-256 checksums

- `verify_scgf_singularities.py`: `1e26365dfe18d815816a62d6ebcb6d57db592fc5e1c5b284e81004fe62164d08`
- `verify_scgf_singularities.txt`: `591822b4f1dd4e0676004866e93a58800aa7a0bac7b0b826c633758f06324f88`
