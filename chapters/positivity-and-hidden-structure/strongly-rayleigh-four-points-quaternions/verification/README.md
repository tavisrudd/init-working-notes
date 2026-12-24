# Small exact checks

`check_kernels.py` checks in exact arithmetic:

- the matrices in the example with coins on two, three and four points, against the law of the random set, and that no complex matrix of the required form exists on four points;
- the kernel on six points: the square of the matrix S and the principal minors of sizes one to four;
- the rank of the derivative of the map from Hermitian matrices to their principal minors, at one matrix modulo a prime. This shows that the upper bounds in the dimension count are attained for three, four and five points.

No proof in the chapter uses these computations.

Run `python3 check_kernels.py` (standard library, a few seconds). The output must equal `check_kernels.txt`. `runs/RUNS.json` holds the hashes.
