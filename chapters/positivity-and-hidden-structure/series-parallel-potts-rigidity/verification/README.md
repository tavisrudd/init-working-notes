# Verification for the series-parallel-potts-rigidity chapter

`verify_potts_rigidity.py` runs deterministic, single-threaded checks using only the Python 3 standard library (`fractions.Fraction`, `math`, `itertools`, `random`, `hashlib`, zero external dependencies). It separates exact rational checks, exact modular-rank checks, and floating-point numerical checks as follows:

1. **Verification group 1 (two-terminal series-parallel algebra, obstruction, and jet rigidity):**
   - *Exact `Fraction`:* commutativity and associativity in `(a, b)` and agreement with `(v, b)` for `q = 0, 1, 2, 3, 5`. The `(s, d)` basis check covers `q = 1, 2, 3, 5` because `F_0` is singular. The script also verifies `F_q^2 = q I_2`, `F_0^2 = 0`, and lower-triangularity of `F_1`; the electrical 2D bilinear algebra `(B_P^{elec}, B_S^{elec})` and swap involution `J`; the `q = 1` 1D affine polynomial realization `u = y^{-1} = 1 - p`; the exact polynomial identity `(2y+q-2)y^2 - (2y-1)(y^2+q-1) = (q-1)(y-1)^2`; Kramers-Wannier duality `D_q` (`q = 1, 2, 3, 5`); the `P^1` cross-ratio `CR(infty, 0; 1, 1-q) = 1 - q` and the collision limit `CR(infty, -1/eps; 0, -eps) = 1 - eps^2` at `eps = 10^{-5}`; the `y = 1` local 3-jet coefficients for `(q,q′) = (2,3), (2,2), (1,4), (3,5)` (with explicit rational evaluation at `(u_1, u_2) = (1/100, 1/70)`); the `y = infty` 2-jet difference; and constant finite morphisms (`q' = 0, 1, 2, 3`).
   - *Floating point:* the electrical scaling limit `q = eps^2, v = eps G` at `eps = 10^{-5}` (tolerance `10^{-4}`); the exponential decay of `h_q(10)` for `q = 0, 1, 2, 3` (relative ratio tolerance `10^{-3}`); and the finite zero `h_3(log 4) = 0` (tolerance `10^{-15}`).

2. **Verification group 2 (minimal linear covariance projection):**
   - *Exact `Fraction`:* Moore-Penrose pseudoinverse `frac_pinv` via full-rank factorization `A = L R` (checking all four Moore-Penrose axioms exactly over `Q`). Verifies `W^T = A^+ U_0` with zero residual on (a) a full-row-rank `3 x 4` instance (`rk(A) = 3, rk(M) = 2`, `A A^T != I`, where naive `W_0 = U_0^T A` fails), (b) a rank-deficient `4 x 5` instance with `rk(A) = rk(M) = 2`, (c) a rank-deficient `4 x 5` instance with `rk(A) = 3, rk(M) = 2`, and (d) an `s = 3` Ising graph with `|U| = 3` (including an isolated spin so `rk(Cov(U, F)) = 2 < 3`) and `|V| = 2`, using the rational formula `W_F`.

3. **Verification group 3 (general pairwise ferromagnetic Ising odd-sector rank):**
   - *Exact `Fraction` / integer:* the telescoping identity `sum_{k=0}^m (-1)^k C(2m+1, k) = (-1)^m C(2m, m)` for `m = 0, ..., 8`; the small-`J_0` leading Taylor coefficients `[1, -2, 16, -272]` of `alpha_{2m+1}(J_0)` for `m = 0, ..., 3`; and lower-triangularity plus nonzero diagonal entries of the uniform-coupling (`t_0 = 1/2`) odd-subset matrix `B_A` for `s = 1, ..., 5` (exact `Fraction` rank for `s <= 4`).
   - *Exact mod `p` (`1000000007` and `998244353`):* full rank `2^{s-1}` of `B_A` for `s = 1, ..., 5`.
   - *Floating point:* sign check `(-1)^m alpha_{2m+1}(J_0) > 0` for `m = 0, ..., 8` and `J_0 in {0.05, 0.2, 0.5, 1, 2, 5}`, and convergence to `2^{-2m} C(2m, m)` at `J_0 = 5` (tolerance `10^{-3}`).

4. **Verification group 4 (even-sector gluing, star/wheel rank, Potts/FK ranks, and electrical dimensions):**
   - *Exact `Fraction`:* generalized even-sector gluing formula at `s = 3` and `s = 4` (zero residual).
   - *Exact mod `p` (`1000000007` and `998244353`):* even-sector `Z_1` rank `2^{s-1}` for both the rimless planar star `K_{1,s}` and the rimmed planar wheel `W_s` (`s = 3, 4, 5`); the explicit single-block non-crossing `q = 2` basis of rank `2^{s-1}` (`s = 2, ..., 6`); `H_ap` and `H_nc` ranks (`s <= 4`) and `M_nc` ranks (`s = 2, ..., 6` for `q = 2, 3, 4`, and `s = 7, q = 3`, where full column rank `365` over `F_p` certifies exact `Q`-rank `365`).
   - *Exact integer:* binomial identities `C(s, 2)` and `C(s+1, 2)` for `s = 2, ..., 5`.

## Replay

Run from this directory (Python 3.13, about 1.6 seconds):

    python3 -B verify_potts_rigidity.py --check

The output without `--check` matches `verify_potts_rigidity.txt` byte for byte.

## SHA-256 hashes

- `verify_potts_rigidity.py`: `987c8f50af5393e8af9ef754b883bd363447ec1c65fa5ddbb7b1007f947ce590`
- `verify_potts_rigidity.txt`: `23abac5ecd6756e2aaf70dad3a3d3e147eba2cc0a30606cd7748df411bd8462d`

## Trust boundary

All general theorems except the finite `q = 3` planar rank checks (`2 <= s <= 7`) and cited classical results are proved analytically in the chapter text. The script certifies finite exact rational identities, exact `F_p` lower bounds on `Q`-rank (hence exact `Q`-rank whenever the lower bound matches the column count), and floating-point sanity checks listed above; it does not prove `rk(H_nc(3, s)) = (3^{s-1}+1)/2` for `s >= 8` or `(-1)^m alpha_{2m+1}(J_0) > 0` for all `m` and all `J_0 > 0`. The trusted boundary is Python 3 standard-library integer, `Fraction`, and IEEE-754 floating-point arithmetic.
