# Gains of two rules on SL₂(ℝ)

`sl2_gains.py` simulates the gain of the optimal rule and of the spectral rule for the noise density of the chapter's example, at three positions and for three pairs (α, u). The exact gains are cosh(u)² and 1. It uses floating-point arithmetic, a fixed seed and NumPy.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python sl2_gains.py`. The output must equal `sl2_gains.txt`. It takes a few seconds. The table in the chapter copies these numbers. No proof uses them.

The simulation checks that the rule has the stated gain. It does not check that no rule does better.
