# Verification scripts

All theorems in this chapter are proved analytically in the text. The two standalone Python scripts in this directory corroborate the symbolic identities and finite examples.

## Scripts

1. `verify_swap_rigidity.py` (expected output: `verify_swap_rigidity.txt`):
   - Checks exact two-phase weighted swaps for $F_{\mathbb{Z}/2\mathbb{Z}}, F_{\mathbb{Z}/3\mathbb{Z}}, F_{\mathbb{Z}/4\mathbb{Z}}, F_{(\mathbb{Z}/2\mathbb{Z})^2}$ and verifies the non-fourth-root cross-ratio of $F_4(0.7)$.
   - Verifies that $F_4(0.7)^{\mathsf{T}} F_4(0.7)$ has $6$ nonzero entries while $U_1^{\mathsf{T}} U_2$ is exact, and computes the curvature threshold $\alpha_* \approx 0.094882078598$, $\kappa_* \approx 0.452558960701$ by bisection.
   - Verifies symbolically the $N = 2$ border two-phase limit $\lim_{t \to 0} T(t) = W_{\mathrm{swap}}$ for all $\lambda = -1/s^2$ ($s^2 \ne -1$).
   - Verifies symbolically the two-copy $C_{H_2}$ synthesis trace and determinant identities for all $\lambda \ne 0, 1$.
   - Computes monomializer permutation counts and span dimensions for $I_4$, $H_2 \oplus H_2$, $F_{S_3}$ (adapted and generic bases), and $F_{D_n}$ ($3 \le n \le 7$).

2. `verify_n2_exact_phase_counts.py` (expected output: `verify_n2_exact_phase_counts.txt`):
   - Verifies symbolically the Bell-basis $\mathrm{SO}_4$ dictionary ($Q_B^{\mathsf{T}} \Omega Q_B = I_4$ and spectra of $C_{M,B}$, $(H_2)_{\mathrm{swap},B}$, $\mathrm{SWAP}_B$).
   - Verifies symbolically the three-copy $(H_2)_{\mathrm{swap}}$ and four-copy $\mathrm{SWAP}$ constructions and the three-copy unweighted obstruction $4\lambda^3(\lambda + 1) = 0$.
   - Reconstructs explicit $\mathrm{GL}_2(\mathbb{C})$ gate factorizations for $\lambda \in \{2, -3, i, 0.5 + 1.2i\}$ to norm error $< 10^{-13}$.

## Replay

```sh
uv run --no-project --with numpy --with sympy python3 verify_swap_rigidity.py
uv run --no-project --with numpy --with sympy python3 verify_n2_exact_phase_counts.py
```

Fast output checks:

```sh
python3 verify_swap_rigidity.py --check verify_swap_rigidity.txt
python3 verify_n2_exact_phase_counts.py --check verify_n2_exact_phase_counts.txt
```
