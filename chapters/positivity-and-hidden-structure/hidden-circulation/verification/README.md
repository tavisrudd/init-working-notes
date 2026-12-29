# Fifteen speed-up factors of the ten-oscillator network

`check_ten_rates.py` proves the two finite facts on which parts (i) and (ii) of the theorem "Fifteen speed-up factors" rest.

- Rank: at a stated rational antisymmetric matrix, a minor of order 15 of the derivative of the fifteen numbers 1/κ is nonzero modulo the prime 1000003, which divides none of the denominators.
- Equal point: from the rational matrix in `equal_point.json`, a contraction estimate shows that some antisymmetric Q has |Q t|² = 1 for all fifteen directions t, with a derivative of rank 15.

It also confirms facts that the chapter proves by hand: the inner products of the fifteen directions, the extremal weighting of the edges of the complete graph on six vertices, and the mean of the Hessians of the energy.

The checks use rational and modular arithmetic. Floating point is used to display approximations and to propose an integer upper bound on the inverse norm. The squared bound is checked against the exact rational sum of squares. The point in `equal_point.json` was proposed by a floating-point search, on which nothing rests.

Run from this directory. It takes less than a second and uses the Python standard library only. The output must equal the stored file and end with `all assertions passed`.

    python3 -B check_ten_rates.py     # check_ten_rates.txt

`runs/RUNS.json` records the run with the hashes of the program, the input and the output.
