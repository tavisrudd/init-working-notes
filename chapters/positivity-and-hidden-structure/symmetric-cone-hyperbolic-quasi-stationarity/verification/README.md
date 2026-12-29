# Verification for the symmetric-cone-hyperbolic-quasi-stationarity chapter

`verify_cone_hyperbolic_qsd.py` runs deterministic, single-threaded checks using only the Python 3 standard library (`cmath`, `fractions.Fraction`, `itertools`, `math`, `pathlib`, `random`, `sys`; zero external dependencies). The script separates exact arithmetic checks, floating-point quadrature checks, and one bounded observation-only probe as follows:

1. **Section 1 (Euclidean Jordan algebras, Albert algebra `Herm_3(O)`, and Lorentz cones `L_n`):**
   - *Exact `Fraction`:* dimension identity `n = r + (d/2)r(r-1)` and critical exponent `q_crit = n/r = 1 + (d/2)(r-1)` across 16 simple Euclidean Jordan algebras (`Sym_r(R)`, `Herm_r(C)`, `Herm_r(H)` for `r = 2, 3, 4`; `L_3` through `L_7` and `L_10`; and `Herm_3(O)`).
   - *Exact Cayley-Dickson octonionic `Fraction`:* positivity of the three leading principal minors of two Albert elements `X` (`(12, 171, 2777)`) and `Y` (`(20, 271, 4012)`) certifying `X, Y` in the symmetric cone `Omega`, non-associativity `(ab)c != a(bc)`, `X o X^# = det(X) e`, `tr(X o Y) = <X, Y>`, the Freudenthal determinant identity, `tr(X^#) = u_2(X)`, vanishing second and third forward differences in `s` of `det(X + s c_1)` and `det(Y + s P_X(c_1))`, `det(P_X Y) = det(X)^2 det(Y)`, `(P_X Y)^{-1} = P_{X^{-1}} Y^{-1}`, and `det(t e - P_X Y^2) = det(t e - P_Y X^2)`.
   - *Exact `Fraction`:* algebraic verification of the Lorentz orbital-convolution formulas (`boxplus_L = boxplus_2` and `boxtimes_L = boxtimes_2`), and point check of the rank-`3` traceless contraction scaling `gamma^5` with total survival exponent `5 + 3(d-1) = n - 1` for `d = 1, 2, 4, 8`.
   - *Floating point (Gauss-Legendre quadrature):* `L_3` through `L_6` partition function and boosted `eta = (2, 1, 0, ...)` invariance (max relative error `1.65e-15`, tolerance `1e-11`); `Z_d = Gamma(d+1)/(2 lam^{d+2})` (tolerance `1e-12`); `S_{1/2}` survival `2^{-(d+1)}` (tolerance `1e-14`); `beta = d` weighted pullback `e^{-lam s_1}` versus unweighted discrepancy for `d = 2, 3, 4` (tolerance `1e-11`); and Laguerre heat-flow discriminant ratio `1 + (t u_1 + t^2)/rho^2 = 2.4` (tolerance `1e-15`).

2. **Section 2 (multiaffine real-stable polynomials `RS_1^+`):**
   - *Exact `Fraction`:* `{+-1}^n` sign-average realization of `boxplus_1` and exact additivity of `Psi_1` for `n = 2, 3, 4`.
   - *Exact Gaussian-rational `Q[i]`:* `(Z/4Z)^2` torus average on `Herm_3(C)` matching `boxplus_1` on all 8 principal minors; `Herm_3(C)` cumulant `psi_{123} = -2 r_{12} r_{13} r_{23} cos(phi)` at `phi = 0, pi/2`; and cycle-matrix cumulants `psi_{[k]} = -2 r^k cos(theta)`, `psi_{i} = -2`, and vanishing of all proper subsets `|T| >= 3` for `k = 3, 4` at `theta = 0, pi, pi/2`.
   - *Floating point:* 3-parameter `W_{lam_1, lam_2, sigma}` partition function (tolerance `1e-12`), `sigma = 1e-6` limit approaching `(lam_1 lam_2)^{-2}` (tolerance `1e-5`), survival probability (tolerance `1e-12`), conditional mean `E[u_1] = E[v_1 | surv]` (tolerance `1e-12`), Hadamard survival `s_{12}^{a+1}` (tolerance `1e-13`), `d = 1, 2, 4` matrix normalization constants (including `Z_mat = pi (lam_1 lam_2)^{-2}` at `d = 2`, tolerance `1e-12`), and floating-point `Herm_3(C)` phase Jacobian check (tolerance `1e-12`).

3. **Section 3 (homogeneous directional-hyperbolic and `RS_{m,d}^+` polynomials):**
   - *Exact `Fraction`:* additivity of `Psi_{e_0}` under `boxplus_{e_0}` for `(m, d) = (3, 2)` and `(3, 3)`; raw-to-cumulant identity `Q = (1/2) b b^T - 2 C` and `C_{u boxplus s} = C_u + C_s + (1/4)(b_u b_s^T + b_s b_u^T)` at `d = 2`; `r_c` evaluation giving `(b_{r_c}, Q_{r_c}) = (c, (1/2) c c^T)`; universal finite-`q'` failure witness giving `psi_2^{(d, inf)} = +1/2 > 0` across 20 pairs (`d = 2, 3, 4, 5` and `q' in {d-1, d, d+1/2, d+3, 100}`, plus `disc = -1` at `d = 2`); copositive non-PSD (`tr = -1`) and PSD non-`CP_2` (`tr = -8`) separation witnesses under the unified `Q` convention; `d = 3` shifted-square witness `Q_p = (3/2) v v^T`; and `psi_2^{(3, 2)}` values `0, +-3/20` for the `L_3^{(-1)}` boundary perturbation.
   - *Floating point:* 5-parameter `RS_{3,2}^+` survival in the unified `(b, Q)` coordinates (`0 < Q_{ii} < (1/2) b_i^2`): diagonal `Sigma` (tolerance `1e-12`) and non-diagonal PSD `Sigma` with exact `q_{12}` interval integration (observed error `5.60e-10`, tolerance `1e-6`, no artificial `y` cap, `abs(x) < 1e-10` and `sig12 == 0` guards); and sign-change verification of 3 simple positive roots at the 101 grid points `(i/100,1-i/100)` on `Delta_1` for the `(m, d, q') = (3, 3, 2)` boundary perturbation.
   - *Finite random-pencil cross-check (`seed = 20261226`):* `0/10000` direction-discriminant failures for `boxplus_{e_0}` on 500 pairs of random `3 x 3` PSD pencils along 20 positive-quadrant directions each (a finite sanity check of the full `boxplus_{e_0}` closure proved analytically in Theorem 5(2)).

## Replay

Run from this directory (Python 3.13, about 1.9 seconds):

    python3 -B verify_cone_hyperbolic_qsd.py --check

The output without `--check` matches `verify_cone_hyperbolic_qsd.txt` byte for byte.

## SHA-256 hashes

- `verify_cone_hyperbolic_qsd.py`: `b918abbef3dcda6fd4e00e3a1476e27e8f8e376c64a20079277e80381d85d34e`
- `verify_cone_hyperbolic_qsd.txt`: `6c32b05d30333163859ed95a8ecbdb9a0a1f4b6640429eba267214797ec63f5e`

## Trust boundary

All theorems in the chapter are proved analytically. This script certifies finite exact algebraic identities, exact discrete averages, floating-point quadrature cross-checks to the stated tolerances, and the finite random-pencil sanity cross-check in Section 3e; it does not prove universal quantifiers over `n, m, d, q'` or the Cauchy-Haar measure-theoretic reduction. The trusted boundary is Python 3 standard-library integer, `Fraction`, and IEEE-754 floating-point arithmetic.
