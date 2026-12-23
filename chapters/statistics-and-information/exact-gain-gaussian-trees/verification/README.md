# Checks for the exact gains

## Gains over maximum likelihood on six small trees

`tree_gains.py` simulates the risk of the maximum likelihood estimator of the precision matrix and the gain of the two rules of the chapter, for trees on 3 to 5 vertices, at several correlations and with samples from ν = 2 to 10, also below the number of vertices. It compares the gain with the exact value: 8(p−1)(p−2)/p for the rule on every tree, p(p−1) for the rule on stars. It uses floating-point arithmetic, a fixed seed and NumPy.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python tree_gains.py`. The output must equal `tree_gains.txt`. It takes about 30 seconds. The table in the chapter copies these numbers. No proof uses them.

Each row is for one covariance matrix with variances 1; the variances do not matter, because rules and loss are equivariant under rescaling. One seed, 20261223, is used for the whole run, and every row that was run is in the output. The bounds for the bottom of the spectrum are proved in the chapter and are not simulated.

## Trees with an exact value

`exact_trees.py` has four parts. In exact rational arithmetic it checks the last column of the table of bounds: for paths on 3 to 8 vertices it gives edge parameters at which a quarter of the functional of the convex bound is not above the entry. It checks, also in rational arithmetic, that the convex bound at the stated parameters equals p − 5/2 + k(σ−1)(σ−2)/8 for four trees. It simulates the gain of the rule with exact gain 8λ₀ on five trees, one of them with a sample size below the threshold, with a fixed seed and NumPy. It prints the least eigenvalue of the rule at a point where the sample size is below the threshold.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python exact_trees.py`. The output must equal `exact_trees.txt`. It takes about 10 seconds. Every simulated row is in the output, and the largest deviation is 1.6 standard errors. No theorem uses this program. The last column of the table of bounds uses its first part.
