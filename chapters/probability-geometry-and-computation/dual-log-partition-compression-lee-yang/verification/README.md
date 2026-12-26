# Verification bundle

`verify_dual_log_partition.py` is a self-contained, deterministic, single-threaded, pure Python standard-library script with no randomness, timestamps, or external dependencies. No theorem in the chapter relies on an unproved computation; the script cross-checks exact algebraic identities, 60-digit `Decimal` constants, constructive examples, and numerical diagnostics.

## Sections checked

1. **Exact equivalence, shift sign, normalization, and primal strip capacity:** 60-digit `Decimal` identity check in dimensions `d = 1, 2, 3, 5` (max discrepancy `2.00e-59`), shift absorption sign (`e^{+c}` residual `2.00e-60` versus `e^{-c}` residual `2.468`), normalization witness (`Z(0) = Z_tilde(0) = 1`, Gaussian mass ratio `e`), and primal strip capacity `C(2A)` for `A = 10, 40, 160, 640`.
2. **Explicit one-dimensional constants and comparisons:** 60-digit values of `c_lower = sqrt(2)/pi`, `alpha_*`, `beta_*`, `C_* = 2.807549`, optimized tangent point `alpha_opt = 2.720` (`a_opt = 2.258432`, `b_opt = 0.579382`, `C_upper = 2.778041`, `2*C_upper = 5.556081`), slack thresholds `C_0` for `eps/2`, `eps/4`, and `eps/8`, two-family tail sum at `eta = 1/14` (`0.231361 < 0.25`), equal-width nonlinear `2/3/4`-family comparison, and Taylor-at-`(-1)` crossover at `B_0 = 20, 100, 1000`.
3. **Poisson-comb lower bound, Rolle polynomial, and cosine witness:** Peak and valley margins at `delta = 1e-2, 1e-4, 1e-6`, full half-integer count at `X = 1.49`, fixed-`delta` `eta` threshold at `delta = 0.01`, monic degree-`m` recurrence for `P_m`, and `1 + cos(omega*mu)` quadrature witness at `delta = 1e-4`.
4. **Two-family winner-chain tilted Gauss algorithm:** Constructive runs using `alpha_opt = 2.720`, `C_0 = 11`, and `eta = delta'/14` at `(A, delta) = (40, 1e-4), (160, 1e-4), (640, 1e-10)` across uniform, tilted, flat-Gaussian, empty-winner-stack, and directly stored sparse-comb measures (no sentinel-weight truncation). All 16 runs satisfy uniform grid error `<= delta` and atom counts strictly below the non-asymptotic bound.
5. **Uniform measure and small-`A` regime:** Gauss--Legendre counts at `delta = 1e-12` (`A = 80, 160, 320, 640`), 60-digit `Decimal` evaluation of the float64 Gauss--Legendre nodes (`Decimal(str(u))`, bounding node accuracy to `~1e-15`, adequate for the `8.62e-13` error reported) at `A = 640, m = 99` compared against `2*I_{2m}(A)/(sinh(A)/A)` (ratio `0.344948`), symmetric dyadic Gauss with constant `q = 5` across `A = 10^2` to `10^8` tested at `s = 0`, `s < 0`, and log-spaced `s in [10^-4, A]`, small-`A = 1` counts, and the `A = 1000, delta = 1e-4` boundary illustrating why the small-`A` bound applies only for `A <= log(1/delta)`.
6. **Multidimensional constants and bounds:** Wave-packet lower constants versus Ma--Wu--Yang Proposition 6 for `d = 1, 2, 3, 4, 8`, product-measure factor `d^{-d/4}`, explicit radius `L` verified for `d = 1, 10, 55, 100, 1000`, polynomial inequality `(1+eps)^2(1-2eps)^2 <= 1 - eps - 2eps^2` on `(0, 1/8]`, and explicit moment degree `p = ceil(e^2*A + log(8/delta))` for `A = 1, 10, 50`.
7. **One-dimensional Ising, Zolotarev, Cauchy cut, DP collapse, and Curie--Weiss:** Independent `2x2` transfer-matrix zero check (`N = 7, 16`), correlation-length ratio `r_LY/(1/(2*xi))`, Stieltjes--Lee--Yang identity (`4.441e-16`), slit-strip imaginary-part and cut-modulus checks, `Im(cosh^2 z)` identity, `beta = 0.01` boundary check, general ferromagnetic Ising boundary integral scaling `I/B_eff^2`, exact Zolotarev type-`(n-1, n)` rational approximant `q_n(v)` (evaluated directly on `v in [0, sinh^2 H]` with shifted factors `v + a + c_l`) for `(v + a)^{-1/2}` (`H = 1, beta = 2.5, n = 2..16`), uniform-in-`beta` gap, Cauchy-cut decomposition check, dyadic Gauss--Legendre quadrature of `g_cut(h)` (`8 x 10` nodes, max error `1.07e-9`), exact dynamic-programming magnetization counts for `N = 20, H = 1, delta = 1e-4` (`beta = 0.0, 0.5, 1.0, 1.5, 2.5, 4.0`), 60-digit Curie--Weiss two-term edge expansion, and finite-`N` first imaginary-axis zeros at `beta = 0.5` (`N = 20, 40, 80`).

## Replay command

Run from this directory (runtime ~1.9 s, peak RSS ~16.5 MB):

```sh
python3 -B verify_dual_log_partition.py --check
```

Expected stdout: `CHECK OK: 8359 bytes exact match` with exit status `0`.

## Checksums (SHA-256)

- `verify_dual_log_partition.py`: `7f5878d9a1e6253f03ffc7dc0682f0582fa473e47a5cdf224e94620b08618560`
- `verify_dual_log_partition.txt`: `23090d5b18ee1ef2e38b9cde9ce9c3388e8fe09b56de0655c4a5d72e2719674f`

## Trust boundary

Numerical checks (floating-point two-family runs, Stieltjes quadrature, dyadic Gauss tests, Zolotarev equioscillation sampling, boundary integral midpoints, and Cauchy-cut quadrature) illustrate and cross-check the analytic proofs; they do not replace the proofs in the text. At extreme dynamic range (`tilt(-A)` with `A = 640`), float64 conditioning limits the Stieltjes--Gauss routine, so that case is omitted from the numerical suite. Python's standard library and the CPython interpreter lie inside the trusted boundary.
