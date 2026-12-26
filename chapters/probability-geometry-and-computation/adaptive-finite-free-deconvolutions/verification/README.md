# Verification script

No proof in the chapter relies on a computation. The single script `verify_adaptive_deconv.py` provides independent exact symbolic checks, high-precision Gauss--Legendre quadratures, and fixed-seed Monte Carlo cross-checks for the chapter's identities, constructions, and counterexamples.

## Environment and replay

- Python 3.10 or later, pure standard library (`fractions`, `decimal`, `math`, `random`), single-threaded, deterministic.
- Fixed PRNG seed: `20261226`.
- Runtime: approximately 8 seconds on a standard desktop CPU, well under 600 MB RAM.

Run from this directory:

    python3 -B verify_adaptive_deconv.py > verify_adaptive_deconv.txt
    python3 -B verify_adaptive_deconv.py --check

The `--check` flag replays the full computation in memory, compares stdout byte-for-byte with `verify_adaptive_deconv.txt`, and prints `CHECK OK`.

## What is checked

| Section | Coverage | Method |
|---|---|---|
| 1a | Triangular adaptive Jacobian $\det D_v \Phi \equiv 1$ and $\Phi_1 - v_1 = 2$ for $p = 2, 3, 4$ at $q' = p + 1/2$ and $q' = \infty$ | Exact sparse multivariate polynomials over $\mathbb{Q}$ |
| 1b | Exact $p = 2$ coupled Jacobian identity in symbolic $(v_1, v_2, c)$ | Exact multivariate polynomials over $\mathbb{Q}$ |
| 1c | Determinant-only $r(u_p)$ Jacobian formula for $p = 2, 3, 4$ at $q' = p + 1/2$ and $q' = \infty$ | Exact multivariate polynomials over $\mathbb{Q}$ |
| 1d | Adaptive diagonal multiplier Jacobian $\det D_v \Phi = \prod_{k=2}^p c_k$ for $p = 3, 4$ | Exact multivariate polynomials over $\mathbb{Q}$ |
| 1e | Trace-preserving rescaled fiber heat flow $\widehat A_t$ at $p = 3$ (Lemma 1(b)) | Exact rational arithmetic |
| 2a | Discontinuous triangular policy $s_1 = 2$, $s_2 = \mathbf{1}_{\{u_1 < 5\}}$ at $p = 2, q = 3, q' \in \{5, \infty\}$ | Direct $(u_1, u_2)$ 48-point composite Gauss--Legendre quadrature |
| 2b | Triangular adaptive $s_1 = 3, s_2(u_1), s_3(u_1, u_2)$ at $p = 3, q = 4, q' = 5$ | Exact Bartlett Monte Carlo ($n = 60{,}000$) |
| 3a | Globally Lipschitz $C^0$ non-injective folding rule (Lipschitz bound $\max |T_1'| \le 3e^{1/2}$, continuity, $s_1 \ge 0$, moments) and piecewise-$C^\infty$ injective rule | Direct $(u_1, u_2)$ Gauss--Legendre quadrature |
| 3b | Construction 1 ($s_1(u_1), s_2(u_1, u_2)$ with fixed $\beta = 0.5$ and smooth $C^\infty$ ramp $\rho$, $p = 2, q' = 5, \varepsilon = 0.05$) | Direct $(u_1, u_2)$ Gauss--Legendre quadrature |
| 3c | Construction 2 ($s_1(u_2)$ only, smooth ramp $\rho$, exact breakpoints $2\sqrt{10}, 2\sqrt{10.5}, 2\sqrt{11}$, exact 1D marginal $\frac{1}{2}e^{-\sqrt{u_2}}$ at $p = 2$; general-$p$ admissibility, Jacobian ratio, and $n = 40{,}000$ Bartlett MC at $p = 3, \varepsilon = 0.1$) | Independent $(v_1, u_2)$ and $(u_1, u_2)$ quadratures, plus $p = 3$ MC |
| 3d | Construction 3 stream-function policy $F = F_0 + 0.002 g_1(u_1) g_2(v_2)$ (values labeled at $(u_1, v_2)$, Jacobian ratio check, moments) | Direct $(u_1, u_2)$ Gauss--Legendre quadrature |
| 3e | Construction 4 non-triangular fixed-$s_1$ slice rearrangement at $q' = 5$ and $q' = \infty$ | Exact slice measure/moment check plus $n = 40{,}000$ MC |
| 3f | Selection-bias counterexamples: (i) $s_1(u_1) = 2\mathbf{1}_{\{u_1 > 4\}}$ (exact $(6 - 22e^{-2})/(1 - \frac{5}{2}e^{-2}) \approx 4.56823079$ cross-checked by 2D quadrature to $8.88 \times 10^{-16}$); (ii) $s_1(u_2) = 2\mathbf{1}_{\{u_2 > 1\}}$ with exact outer kinks $2.961250, 3.25$ and $u_2 = t^2$ reference quadrature (agreeing to $8.88 \times 10^{-16}$) | Exact analytical + independent 64-point Gauss--Legendre quadratures |
| 4a--4b | Three-step predictable martingale $\mathbb{E}[M_t] = 1$ vs biased state-dependent stopping | Exact Bartlett Monte Carlo ($n = 60{,}000$) |
| 5a | Adaptive diagonal multiplier at $p = 3, q = 5, \kappa = 1/4$ | Exact `Decimal` cubic discriminants + Bartlett MC ($n = 80{,}000$) |
| 5b | $\mathrm{GOE}_3$ adaptive triangular $\boxplus_3^{-1}$ ($s_1 = 0, s_2 = -1, s_3 = \pm 0.25$) | Exact $\mathrm{GOE}_3$ Monte Carlo ($n = 60{,}000$) |
| 5c | Two-parameter quadratic-potential family $W_{\lambda, \sigma}$ ($p = 3, q' = \infty, \sigma = 1/4, \lambda = 1/2, s_1 = 2, s_2 = 1, s_3 \in \{0.05, 0.12\}$) | 500 random positive-rooted triples, exact ratio check |

Note that `verify_adaptive_deconv.py` certifies finite instances ($p = 2, 3, 4$), quadrature truncations ($u_1 \le 80$ or $u_1 \le 120$, $t \le 50$), and empirical Monte Carlo agreement within $4\sigma$; general-$p$ theorems rest on the analytic proofs in the chapter.

## SHA-256 hashes

- `verify_adaptive_deconv.py`: `aa6c565a3a944cd478b5015fb1a5d0c65d80e5d17eec9496946c9baf193e2f2e`
- `verify_adaptive_deconv.txt`: `da42f30949d2fd22b708cc633d6763b1e9b24c430534339fd66cecebb9c88270`
