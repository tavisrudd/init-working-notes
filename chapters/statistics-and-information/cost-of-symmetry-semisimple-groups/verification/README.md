# Simulated gains and numerical eigenvalues

No proof uses these computations. All use floating-point arithmetic, a fixed seed and NumPy.

## Gains of two rules on SL₂(ℝ)

`sl2_gains.py` simulates the gain of the optimal rule and of the spectral rule for the noise density of the chapter's example, at three positions and for three pairs (α, u). The exact gains are cosh(u)² and 1. It uses floating-point arithmetic, a fixed seed and NumPy.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python sl2_gains.py`. The output must equal `sl2_gains.txt`. It takes a few seconds. The table in the chapter copies these numbers. No proof uses them.

The simulation checks that the rule has the stated gain. It does not check that no rule does better.

## Shapes and losses on SL₃(ℝ), and the spectral bound on SL₂(ℝ)

`shapes_and_metrics.py` has two parts.

1. The noise is a 3 × 3 normal matrix scaled to determinant one, with rows of covariance M. For three shapes and two losses the program compares the simulated risk of the zero rule and the simulated gain of the rule with the lower right minors, at two positions, with the exact values. The share of the risk is 44/135 in every row. The chapter's table of shapes copies these numbers.
2. For five metrics on SL₂(ℝ) it prints four times the lowest eigenvalue of the operator on the circle, and the price for noise that is invariant under rotations on the right.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python shapes_and_metrics.py`. The output must equal `shapes_and_metrics.txt`. It takes about ten seconds. The simulation does not check that no rule does better.
