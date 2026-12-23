# Gains over maximum likelihood on six small trees

`tree_gains.py` simulates the risk of the maximum likelihood estimator of the precision matrix and the gain of the two rules of the chapter, for trees on 3 to 5 vertices, at several correlations and with samples from ν = 2 to 10, also below the number of vertices. It compares the gain with the exact value: 8(p−1)(p−2)/p for the rule on every tree, p(p−1) for the rule on stars. It uses floating-point arithmetic, a fixed seed and NumPy.

Run `uv run --no-project --python 3.14 --with numpy==2.5.5 python tree_gains.py`. The output must equal `tree_gains.txt`. It takes about 30 seconds. The table in the chapter copies these numbers. No proof uses them.

Each row is for one covariance matrix with variances 1; the variances do not matter, because rules and loss are equivariant under rescaling. One seed, 20261223, is used for the whole run, and every row that was run is in the output. The bounds for the bottom of the spectrum are proved in the chapter and are not simulated.
