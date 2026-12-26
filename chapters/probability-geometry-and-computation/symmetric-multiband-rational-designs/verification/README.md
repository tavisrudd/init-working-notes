# Verification of exact identities, elliptic descents, and design-cube witnesses

`verify_symmetric_multiband.py` uses only the Python 3 standard library (`fractions`, `math`, `os`, `sys`), runs single-threaded with zero randomness, uses exact integer and `Fraction` arithmetic throughout (no floating point or `Decimal`), and reproduces `verify_symmetric_multiband.txt` byte-for-byte in roughly 0.3 seconds and under 20 MB of memory.

## What each section certifies

- **Section 1 (universal symbolic identities over `Q`):** Exact multivariate polynomial checks in `Q[vars][t]` for the `m = 4` Segre quadric and Pell--Abel identity; both `m = 6` Pell--Abel identities (`L_1 < L_2` and `L_1 > L_2`, including `2(b - s) = L_1 + L_2`); the `m = 6` rational one-parameter family `[1 - 6t - 3t^2 : 1 + 6t - 3t^2 : 2(1 - 3t^2) : 2(1 + 3t^2)]`; and, in both orderings of `(p_0, q_0)`, the `m = 8` universal Pell--Abel identities, the base family `e_1 e_4 = e_2 e_3`, the point `P_0` on `v^2 = w(w + p_0^4)(w + q_0^4)`, the exact doubling formula `2 P_0 = (p_0^2 q_0^2, +p_0^2 q_0^2 r_0^2)`, and `4 P_0 = (0, 0)`.
- **Section 2 (explicit realizations, elliptic descents, and degree partitions):** Exact Sturm level-set verification (`E_{2k} = E`) and degree-partition checks (`(4, 4)` for `m = 4, 8` and `(2, 6)` for `m = 6`) for `(1, 4, 7, 8)`; rational-family `m = 6` points at `t = 1/9, 1/7, 1/15`; the non-family `L_1 > L_2` point `(25, 43, 53, 55)` (`p = 6`); the `L_1 < L_2` point `(9, 12, 16, 23)` and multiples `k P_6` (`k = 2, ..., 6`) on `E_{63,175,448}`, checking `u_1(k P_6) \ne 0` for `|k| \le 6`, constant ratio `u : v = 3 : 5`, `p(k P_6) \ne 7` via `not is_qsq(z)` (resp. `not is_qsq(zp)`), exact Pell--Abel Sturm checks on all `k = 2, ..., 6`, and `2 P_6` yielding `e = (8488, 11623, 12687, 13248)` with `p(2 P_6) = 1616615 = 7 * 230945`; `m = 8` base points for `(3, 4, 5)`, `(5, 12, 13)`, `(8, 15, 17)`, and `(7, 24, 25)`; the complete `2`-isogeny descent congruences and point count `#E_{3,4,5}(F_{11}) = 16` showing `rank = 0` and unique shape `(1, 2, 3, 6)` among all `16` rational points; `G = (800, 448800)` on `E_{8,15,17}` with `den(w(2G)) = 1089 = 3^2 * 11^2`, coset realizations `P_0 + 2G`, `P_0 - 2G`, and `P_0 - 4G`, and two quadratic pythapotent partners of `(8, 15)`; and the auxiliary `E_{\mathrm{six}}` transformation, point count `#E_{\mathrm{six}}(F_5) = 8`, and absence of rational roots of `x^4 - 4 x^3 + 2 x^2 - 4 x + 1`.
- **Section 3 (symmetric four-interval non-uniqueness):** Exact rational Sturm level-set checks for all fourteen witnesses (covering every full-gap, `(0, 1)`, `(2, 1)`, and strict-gap `r = 1` regime) together with exact Elfving--Cauchy--Schwarz moment certificates for all rational-extremum witnesses (plus exact algebraic moments over `Q(\sqrt{65/2})` for `(0, 1)` at `N = 4`; the four irrational-extremum witnesses at `(1, 1)` `N = 8`, `(1, 0)` `N = 9`, and `(1, 2)` `N = 7` are certified by exact Sturm counts), including exact `(t_u, t_v, M) = (155/3, 236/3, 20064)` for `(1, 3, 9, 10)` at `N = 6`, the open-set perturbation `(101/100, 301/100, 899/100, 1001/100)`, and all six strict-gap `r = 1` witnesses (`(1, 1)` at `N = 4, 6, 8` with `\dim = 1`; `(1, 0)` at `N = 3, 9` with `\dim = 0`; and `(1, 2)` at `N = 7` with `\dim = 0`, `M = 2125/192`, `T_7(1) = -746/3 < -M`, and `T_7(3) = -18 < -M`).
- **Section 4 (symmetric five-interval pullbacks):** Exact Sturm verification of the `m = 5` pullback `[-9, -8] \cup [-7, -5] \cup [-1, 1] \cup [5, 7] \cup [8, 9]`, the universal cubic identity `(t - p)(t - q)(t - r) = t(t - s)(t - t') - pqr`, and exact Sturm verification of the `m = 6` pullbacks for all three triples `P_1`, `P_2`, and `P_3` from the `[2, 2, 2, 12]` family.
- **Section 5 (census and bounded negative search):** Exhaustive primitive integer census over all `0 < e_1 < e_2 < e_3 < e_4 \le 60` (`375` tuples with `m = 4`, checking the Segre bijection on each; `4` tuples with `m = 6, L_1 < L_2`; `4` tuples with `m = 6, L_1 > L_2`, of which `3` satisfy `e_1 + e_2 = e_3`; `7` tuples with `m = 8, L_1 < L_2`, all satisfying `e_1 e_4 = e_2 e_3`; `0` tuples with `m = 8, L_1 > L_2`), and the bounded shift/scale search `c + \lambda x` on `{0, 1, 25, 49, 64, 81}` for `1 \le \lambda \le 19` and `1 \le c \le 1999` (no six-square hit).

## Scope limits

The script verifies finite symbolic identities, congruence tables, exact Sturm counts, exact moment conditions, the `e_4 \le 60` census, and the bounded shift/scale search. Conceptual arguments—parity dichotomy, Jacobian injectivity, Mazur's torsion theorem, the `2`-isogeny exact sequence, odd-prime formal-group integrality, real-component density, gap-count elimination, and openness via continuity—are proved in the chapter text. No formal kernel-checked proof is included.

## Replay commands

Run from this directory (`verification/`):

    python3 -B verify_symmetric_multiband.py > verify_symmetric_multiband.txt
    python3 -B verify_symmetric_multiband.py --check

The `--check` command must exit `0` and print `CHECK OK: regenerated output matches verify_symmetric_multiband.txt byte-for-byte.`

## SHA-256 checksums

- `verify_symmetric_multiband.py`: `dc75b1961ebe57e61eec311eccfa8a4d2147c431ab25a0ccbe1e5840ee4845f0`
- `verify_symmetric_multiband.txt`: `c55d2aa364b3723167b687d70b2d374f41b2b4a01a4782608a30f7a97d2a0313`
