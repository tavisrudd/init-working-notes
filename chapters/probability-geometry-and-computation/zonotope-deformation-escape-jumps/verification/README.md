# Verification bundle: `zonotope-deformation-escape-jumps`

Every theorem, proposition, lemma, and corollary in this chapter is proved analytically without reliance on numerical computation. This directory preserves the supporting finite verification script and its recorded output.

## Replay command

Run from this `verification/` directory:

```sh
uv run --no-project --with scipy --with numpy python verify_zonotope_jump.py
```

Expected output is recorded in `verify_zonotope_jump.txt`.

## What the script checks and arithmetic model

1. **Floating-point (float64) polytope vertex counts (`check_truncations_and_triangles`):** Uses `scipy.spatial.ConvexHull` and `scipy.optimize.linprog(..., method="highs")` in float64 arithmetic to count extreme points of $Z_d$, $Z_d + Q_d^{\mathrm{cube}}$, $Z_d + Q_d^{\mathrm{deep}}$, and $Z_d + \mathrm{conv}(0, e_1, e_1 + e_2)$ for $d \in \{3, 4, 5\}$, corroborating the analytical formulas $2^{d+1} - 2$, $2^{d+1} + d - 3$, and $5 \cdot 2^{d-1} - 4$.
2. **Floating-point (float64) rank check in $d = 4$ (`check_d4_no_new_rays_exhaustive`):** Uses `numpy.linalg.matrix_rank` in float64 arithmetic on the $d = 4$ four-term-difference constraint matrix to verify that omitting any $k \le 5$ non-simplicial chambers preserves full rank $11$, corroborating the lower bound of $6 = 2^{4-1} - 2$ split chambers.
3. **Floating-point (float64) non-2-cubical perturbation (`check_non_2cubical_zonotope`):** Uses `ConvexHull`, `HalfspaceIntersection`, and float64 HiGHS LP extreme-point filtering to check that $U = \{e_1, e_2, e_3, e_1 + e_2, e_1 + e_3\} \subset \mathbb{R}^3$ has $|\mathrm{vert}(Z(U))| = 18$ and admits a facet-inward perturbation with $|\mathrm{vert}(P)| = 19$ (jump $+1 < d - 1 = 2$) preserving all $12$ facet normals.
4. **Exact integer/mod-2 arithmetic (`check_f2_d3_sharpness`):** Exact integer/mod-2 expansion of $(1 + X_1 + X_1 X_2)(1 + X_1)(1 + X_2)(1 + X_3)(1 + X_1 X_2 X_3) \in \mathbb{F}_2[X_1, X_2, X_3]$, confirming support size $18 = 9 \cdot 2^{3-2}$ and vanishing X-rays along all four directions of $U_3$.

## Recorded SHA-256 hashes

- `verify_zonotope_jump.py`: `ebbe395a168bbc186d76886cca5a3e99912f824442b4f92e1d9b16f782a9de5b`
- `verify_zonotope_jump.txt`: `2067ce6cd2cc79795558f13fb2a2d1b32b5ec392f6f2bcc7f3cd322d009388e5`
- Runtime: ~1.5 s, exit status 0.
