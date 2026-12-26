# Verification for the symmetric Grothendieck constant chapter

`verify_constants.py` performs every certified interval-arithmetic and exact-enumeration check cited in the chapter, using `mpmath` outward-rounded interval arithmetic (`mpmath.iv`) together with Python integer and rational arithmetic.

It verifies:

1. Positivity of the Taylor coefficients $q_n$ of $q(t) = \sin(\frac{\pi}{\pi-2}(\arcsin t - t))$ for all odd $3 \le n \le 151$ by two independent interval-arithmetic recursions at 120 decimal digits (maximum enclosure width below $10^{-70}$).
2. The contour-integral tail inequalities for all odd $n \ge 27$ (bound on $|q(z)|$ on $|z| = 2$, main-term coefficient $L > 0.584$, ratio at $n = 27$ exceeding $3.17$, and monotonicity factor exceeding $1.82$), plus a floating-point keyhole quadrature cross-check at $n = 27, 29, 31$.
3. Pointwise checks of $C = \frac{\pi}{2}A - (\frac{\pi}{2}-1)B$ and positive definiteness of $q(C)$ and $B$ on three sample matrices.
4. Numerical values of $d k_d^2 = 2/(\pi \gamma(d))$ and the complex analogue, plus a certified 40-term alternating-series enclosure for the stationary point of the truncated-linear bound on $K_\Gamma^{\mathbb{R}}$ giving $(1-\beta)/\beta \in [1.963839, 1.963840] > \pi / (2\ln(1+\sqrt{2}))$.
5. Exact range of the Paley conference matrix of order $6$ and exact parameter $s(C)$ values for $C = 2I_n - J_n$.
6. The Möbius Euler-product weights and sign checks at $k = 3, 5, 7, 9, 15$.
7. Exact class masses for $n = 3$ and exact ranges/lower bounds for $n = 4, 5, 6$ over all sign vectors up to global flip.
8. Exact enumeration over all sign vectors for the seven-line counterexample to $K_{\gamma,1,2}^{\mathbb{R}} \le \sqrt{2}$ (and values for $n = 5, 6, 9, 11, 13$), plus the planar limit $\pi^2/4 - 1$.
9. Certified interval-arithmetic evaluation (30 decimal digits, cutoff $R = 10000$, $S = 100$) of the one-wave ($Q \le 0.245036$) and two-wave ($Q \le 0.241830 < 0.2422 < 1/4$) upper bounds on $\nu_2$, plus a 4000-point grid cross-check of $R_{f_1}(\alpha)$.

## Replay

Run from this directory (single-threaded, about 7 seconds, Python 3.13 with `mpmath` 1.4.1):

    uv run -q --with mpmath python verify_constants.py --check

The output without `--check` must match `verify_constants.txt` byte for byte.

## Trust boundary

The certified assertions rely on `mpmath` 1.4.1 outward-rounded interval arithmetic (`mpmath.iv`), Python integer and rational arithmetic, and the analytic proofs in the chapter (contour integral, `arccosh` bound, alternating-series remainder for `erf`, Schur product theorem, Parseval and Möbius identities, and divisor-sum tail bound). The keyhole quadrature and 4000-point autocorrelation grid are floating-point cross-checks not used by any theorem.
