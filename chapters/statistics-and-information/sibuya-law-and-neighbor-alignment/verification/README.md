# Verification for Sibuya--CKA Gallery-Size Law, Dimension Reversal, and Heavy-Tail Escape

This directory contains numerical cross-checks for the Gamma-moment prefactor $C_k(r)$,
the spiked counterexample to $r_2 \gg \log n$, the critical crossover factor at
$d = c(\log n)^2$, fixed-dimension $\chi^2$-divergence scaling (Euclidean, cosine, and
non-reversal of inner product), and heavy-tail escape floors and $L^2$-normalization
dichotomies (elliptical Student-$t_3$ and coordinate-wise Student-$t_3$). No proof in the
chapter depends on these computations.

## Files

- `verify_sibuya_mknn.py`: self-contained Python verification and certificate-checking script.
- `certificate.json`: recorded numerical certificate produced with `--seed 20261229`
  (mirrored in `../certs/certificate.json`).
- `verify_sibuya_mknn.txt`: expected output of the certificate check.

## Replay and certificate check

Fast certificate check (< 1 s):

```sh
uv run --no-project --with numpy --with scipy python3 -B verify_sibuya_mknn.py --check certificate.json
```

Full regeneration of `certificate.json`:

```sh
uv run --no-project --with numpy --with scipy python3 -B verify_sibuya_mknn.py --seed 20261229 --out certificate.json
```

## Summary of recorded checks (`certificate.json`, seed `20261229`)

1. **Gamma-moment prefactor** ($m = 10^{14}, r = 0.5$): ratio of leave-one-out Monte Carlo
   to `thm:bvn-mknn` is `1.0045` ($k=1$), `0.9874` ($k=2$), `0.9985` ($k=5$), versus
   `0.8186`, `0.8871`, `0.9556` for the naive $C_k \equiv 1$ baseline ($C_1 = 0.8149$).
2. **Spiked counterexample** ($p = 2000, n = 4000, k = 10, \rho = 0.7$): $r_2 = 57.75$,
   $r_4 = 1.045$, empirical IP overlap `0.1410` vs Sibuya--CKA prediction `0.0695`
   (ratio `2.03x`).
3. **Critical crossover** ($n = 10^{10}, \rho = 0.7$): relative error of empirical
   amplification vs $\exp(2r(1-r)^2/(c(1+r)^4))$ is `1.88%` ($c=0.5$), `0.82%` ($c=1.0$),
   `0.46%` ($c=2.0$), `0.05%` ($c=10.0$).
4. **Fixed-dimension reversal** ($d = 2, \rho = 0.6, k = 10, n \in \{2000, 8000, 32000\}$):
   log-log decay slopes are `0.994` (Euclidean), `1.000` (cosine), and `0.381` (inner
   product); Euclidean ratio to $(1-\rho^2)^{-2}k/n$ at $n = 32000$ is `0.874`.
5. **Heavy-tail dichotomy** ($\rho = 0.7, \nu = 3$):
   - Elliptical $t_3$ ($d = 64, k = 10, n = 16000$): IP overlap `0.3013` vs
     $\lambda_U^{\mathrm{t}} = 0.3069$; cosine decays with slope `0.398`.
   - Coordinate-wise $t_3$ IP ($d = 4, k = 1, n = 16000$): overlap `0.3200` vs exact
     $\mathbb{E}[\mu_1^{\mathrm{coord}}] = 0.3319$.
   - Coordinate-wise $t_3$ cosine in the smooth regime ($d = 2, \alpha = 3 > 2d - 2 = 2,
     k = 5, n \in \{1000, 4000, 16000\}$): decays with slope `0.896`.
