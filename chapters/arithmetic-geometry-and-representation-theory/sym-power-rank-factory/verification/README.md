# Certified symmetric-power analytic-rank and zero-height factory

This directory contains the reproducible 40-digit interval-arithmetic verification for Theorem `thm:rank-factory` of "Wild Local Conductor Laws, Multi-Term Convolution Kernels, and Symmetric-Power Analytic Ranks".

## Files

- `certify_rank_factory.py` — computes exact integer point counts $a_p(E) = p + 1 - \#E(\mathbb{F}_p)$ for all primes $p \le \lceil e^L \rceil + 10$, evaluates the multi-term convolution-kernel explicit-formula upper bound $B(E,k;f_L)$ in 40-digit interval arithmetic (`mpmath.iv`) across the kernels $M$, $K_2=(1,-1/3)$, $K_3=(1,-1/3,1/5)$, and $K_+=(1,+1/3)$, and certifies lowest non-central zero-height lower bounds $\gamma_1 > \gamma_0$ over 80 interval subsegments of $[0,\gamma_0]$ using outward-rounded `mpmath.iv` thresholds.
- `rank_factory_cert.json` — saved certificate recording minimal Weierstrass models (including $[0,23,0,49,0]$ for BST $t=1/8$), exact curve invariants, conductors, root numbers, support radii $L$, prime cutoffs, outward-rounded interval enclosures, certified exact ranks, and zero-height lower bounds for all 34 rows.
- `rank_factory.txt` — exact expected standard output of a full replay.
- `SHA256SUMS` — SHA-256 digests of the three files above.

## Replay

From this directory, run:

```sh
sha256sum -c SHA256SUMS
uv run --offline --with mpmath --with numpy python3 certify_rank_factory.py --check rank_factory_cert.json
uv run --offline --with mpmath --with numpy python3 certify_rank_factory.py | cmp - rank_factory.txt
```

The first command verifies file integrity. The second command re-verifies all 34 best-kernel bounds and all 24 zero-height enclosures in 40-digit interval arithmetic and prints `CHECK PASS: All 34 certified bounds and zero-height enclosures verified.`. The third command performs a full replay across all 34 rows and succeeds silently when the output matches `rank_factory.txt` byte for byte.

## Trust boundary

The script certifies the numerical upper bounds on the right-hand side of the explicit formula and the zero-height lower bounds given the minimal models, local reduction types, conductors, and semistable root numbers proved in the chapter. The analytic continuation, functional equation, order bound, and Generalized Riemann Hypothesis for $L(\mathrm{Sym}^{2k-1} E, s)$ are imported from the pinned external Lean 4 development `constantterm/gln` at commit `2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474`.
