# Verification bundle

`verify_six_spin_partial_corr.py` is a self-contained, deterministic, single-threaded, pure Python standard-library script with no timestamps, no network access, and no external dependencies. Every assertion uses exact `int`, `fractions.Fraction`, or `Dual(Fraction)` arithmetic, with zero floating-point numbers in any assertion or comparison. No analytical proof in the chapter depends on the script; it independently cross-checks the witnesses, identities, permutation rules, derivative identities, and finite test families stated in the text.

## Sections checked

1. **Refutation family and witnesses (`n >= 6`, `7` edges):** Full `6 x 6` Bareiss determinant, adjugate cofactor inversion (`MK = I_6`), Sylvester positive-definiteness check, and `2 x 2` Schur-complement check for the primary (`t_f = 1/2, t_23 = -1/2`, with `Z = 32` fixing `sigma_0 = +1` and `Z = 64` over all states), secondary (`t_f = 1/3, t_23 = -1/3`), and general positive even measure (`w_R = (50,1,2,10,1,2,10,1)`, verifying all `12` distinct local `MTP_2` inequalities with `6/12` failures and `Q_24 = -1676/36729`) witnesses; exact checks that `J^ind_23 = 0` and `K^eff_2345 = 0` identically; six `(t_f, t_23)` parameter pairs, an asymmetric `7`-edge case, its `n = 7` pendant-edge extension matching the `n = 6` entry identically, and the high-temperature ratio `t^{-7}(M^{-1})_01` at `t = 1/100`.
2. **Quartic structure (`Q^{-1} = H/64`, six pair formulas, `Q^{-1}` signs):** Independent `8 x 8` covariance block inversion `Q = ( (Gamma^{-1})_{chi chi} )^{-1}` compared against `H/64` and all six permuted closed-form pair formulas on `40` random positive even distributions on four spins, plus the asymmetric ferromagnetic `K_4` witness (`Q > 0` entrywise while `(Q^{-1})_01 < 0 < (Q^{-1})_02`).
3. **Pairwise sign law and normalization constants:** `80` mixed-sign four-spin pairwise Ising models (`480` pair entries) verifying `sgn(Q_ij) = sgn(J_ij)` and the exact identity `s_0 s_1 - r_0 r_1 = (Z_16^2 / 2) exp(-2 J_34) sinh(2 J_12) = 2 Z_8^2 exp(-2 J_34) sinh(2 J_12)`.
4. **`MTP_2`, effective couplings, and four-replica strictness:** `K_4` with no hidden spins (`K^eff_1234 = 0`, all `Q_kl >= 5/56 > 0`), the exact factor `16 J^eff_12` over all four `(sigma_3, sigma_4)` configurations, and `60` `K_5` plus `60` `K_6` ferromagnetic models checking `P_0 P_12 P_13 P_14 <= P_1 P_2 P_3 P_4`, strict inequality iff some component of `G[V \ R]` touches all four vertices of `R`, `Q >= 0`, and `Q > 0` whenever strictness holds.
5. **Non-`MTP_2` regime (`J_ij >= 0, K_1234 <= 0`), equality iff, and `K > 0` witness:** `80` exact models verifying the prefactor `512 Z_16^3 / det H = 4096 Z_8^3 / det H`, `Q_12 >= 0`, and the exact zero characterization for `L = -K > 0`; the asymmetric equality witness (`E = log 2, F = log 3, L = log(5/2)`); and the `K > 0` counterexample `Q_34 = -99/2660` (1-based `R = {1,2,3,4}`).
6. **Cubic obstructions, derivative identity, Gram--Schmidt, separation, and `O(v^2)` expansion:** Exact values of `kappa_a`, `kappa_b`, and `kappa_a . kappa_b`; dual-number verification of `kappa_{a,0} = dK^eff_1234 / dJ_{a,0}` with a hidden spin; the Gram--Schmidt identity on `25` `K_6` models; the `{2,5}` `2`-cutset cancellation witness (`Sigma_01 = 0, T_1 = -225/1600768, F_{3,a} = F_{3,b} = -15/1924`) and the degenerate `{2,5}` witness (`Sigma_01 = T_1 = F_{3,b} = 0`); the missing-separation counterexample with edge `(0,1)` present and `N(1) cap R = {2,3,4}` where all four entries of `kappa_1` are strictly negative; and the exact `O(v^2)` Walsh-sum expansion coefficients.
7. **Pointwise cubic-ratio theorem (no extra hidden spins) and non-planar `n = 6` corollary:** All four closed-form endpoint identities on five rational triples `(x_1, x_2, x_3)` (including boundary cases `x_i = 1`), dual-number verification of `Psi'` and `Psi''` for all four sign patterns, `120 x 4` exact rational evaluations of `F_k(t)` (checking `<= 0`, strict `< 0` when all `v_i > 0`, and `= 0` when at most one `v_i > 0`), and two exact non-planar `13`-edge `K_6 \ {(0,1),(1,5)}` models with mixed-sign couplings inside `S = {2,3,4}` (plus a flipped-`(2,5)` contrast check).

## Replay command

Run from this directory (Python 3.13.18; runtime ~3.2 s, peak RSS ~15.5 MB):

```sh
python3 -B verify_six_spin_partial_corr.py --check
```

Expected stdout: `CHECK OK: 2070 bytes exact match` with exit status `0`.

## Checksums (SHA-256)

- `verify_six_spin_partial_corr.py`: `d713aa48ee8f27ac1131e268ae37a4548d7b3b48b8b4a49216f72e2a087d2431`
- `verify_six_spin_partial_corr.txt`: `f6bfce6d6dc128550b9b6c05dcd36ce4222c87f8827e1bf5595e1054c7ff7654`

## Trust boundary

Finite exact checks do not replace the all-parameter analytical proofs in the chapter, and no theorem rests on them. The CPython interpreter and standard library (`fractions`, `itertools`, `random`, `pathlib`) lie inside the trusted boundary. The script uses the fixed pseudo-random seed `31415926` to draw test instances only; no claim depends on randomness.
