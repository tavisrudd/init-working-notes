# Verification of finite free quasi-stationarity checks

`verify_finite_free_qsd.py` uses only the Python 3 standard library, runs on a single thread with no random number generator, finishes in under 2 seconds, and uses well under 100 MB of memory. It reproduces `verify_finite_free_qsd.txt` byte-for-byte.

## What is checked

1. **Exact cumulant linearization** (`fractions.Fraction`): additivity $\Psi^{(p,q')}(u \boxplus_{p,q'} r) = \Psi^{(p,q')}(u) + \Psi^{(p,q')}(r)$, exponential inverse, direct lower-unitriangular deconvolution, weighted homogeneity at $t = 3/2$, $\psi_1 = -u_1$, vanishing boundary coefficients at $q' = p - 1$, and agreement with Cuenca's $(q'-p, p)$-rectangular cumulants for $p \in \{2, 3, 4, 5\}$ and $q' \in \{p - 1, p - 1/2, p + 1, \infty\}$.
2. **Exact Sturm-certified perturbation witnesses**: both signs of $\psi_d$ for every excluded degree $d$ across $p \in \{2, 3, 4, 5\}$ and all three parameter regimes (Hermite perturbations shifted into $\mathcal{H}_p((0, \infty))$, generalized Laguerre perturbations for $q' \in \{p - 1/2, p + 1\}$, and $x L_{p-1}^{(1)}$ perturbations shifted by $\delta = 10^{-8}$ for $q' = p - 1$), sign reversal of $\psi_2^{(p,q')}$ between rank-one and isotropic polynomials, and a sample-point bound check on the boundary divergence box $B_t$ at $p = 3, q' = 2, t = 10$.
3. **High-precision Gauss--Legendre quadrature** (48-node composite panels):
   - $p = 2, q' = \infty$: closed-form $Z_{\lambda,\sigma}^{(2,\infty)}$ against coefficient-space quadrature at $(\lambda, \sigma) = (1/2, 1/2)$ and eigenvalue-space quadrature at $(1.2, 0.3)$, pullback survival and conditional means, two-step geometric survival for $r_a(x) = x(x - a)$, and $\lambda_1 \sim \mathrm{Exp}(2\lambda)$ gap independence.
   - $p = 3, q' = \infty$: $\mathrm{Wishart}_3(4, I_3)$ normalization $Z = 16$ against the exact Laguerre integral formula, and $Z_{1/2,1/2}^{(3,\infty)}$ via gap quadrature cross-checked against direct $(\lambda_2, \lambda_3)$-expression evaluation in the same gap coordinates.
   - $p = 2, q' = 1$: closed-form $Z_{\lambda,\tau}^{(2,1)}$ at $(1/2, 1/2)$ and $(0.8, 2.0)$, pullback survival and conditional means, and $\mathrm{Wishart}_2(4, I_2)$ survival under $r_a$ at $q' = 1$; plus $p = 3, q' = 2$ exact additivity of $e_1$ and $e_3$.
   - General $\beta = 2$ weighted expectation identity at $p = 2$ for $q' = 3$ and $q' = \infty$ (with $h \equiv 1$ and $h(v) = v_1$).
   - Centered $\mathrm{GOE}_p$ survival at $p = 2$ (quadrature) and centered $u_2$ additivity at $p = 3$ (exact).
4. **Structural contrasts and boundary checks**: failure of positivity at $q' = 1/2$ and of real-rootedness at $q' = -1$ for $p = 2$; failure of $x^{p-1}(x - \xi)$ under $r_a$ at $q' = p - 1$ for $p \in \{3, 4, 5\}$ alongside survival and exact factorization of $x Q(x)$; failure of $u_{p-1} > 0$ mechanism on $x^{p-1}(x - \xi)$ for $p \in \{3, 4, 5\}$ and $q' = p + 1$ (with $(-1)^{p-1} T_{r_a}(u)_p > 0$ and $T_{r_a}(u)_2 < 0$); matrix-space $\mathrm{tr}((M + B)_0^2)$ cross term versus $\boxplus_2$ additivity; diagonal-multiplier invariance of $F_0, F_1$ and derivative factorization on $F_m$ ($m \ge 2$) for $p \in \{2, 3, 4\}$; the $\beta = 2, p = 2, q = 3$ density ratio evaluated directly from the Sturm-certified polynomial $r(x) = x^2 - 2x + 1/2$; reversed rectangular heat flow for $p \in \{2, 3, 4\}$; iterated $n$-fold rank-one powers $r_a^{\boxplus_p n}$ against scaled monic Laguerre polynomials for $p \in \{2, 3, 4, 5\}$ and $n \in \{p, p + 1, p + 2\}$; rank-one $p$-fold and centered $(p - 1)$-fold iterations; and shift-semigroup scaling $\psi_1((x - ct)^3) = -3ct$.

## Replay commands

From this directory:

```sh
python3 -B verify_finite_free_qsd.py --check
```

To regenerate the recorded output:

```sh
python3 -B verify_finite_free_qsd.py > verify_finite_free_qsd.txt
```

## Trust boundary

All theorems in the chapter are proved analytically for all $p \ge 2$ and all $q' \in [p - 1, \infty]$; no proof relies on the script. The script provides finite-degree exact rational and quadrature checks of the formulas, witnesses, and structural contrasts.
