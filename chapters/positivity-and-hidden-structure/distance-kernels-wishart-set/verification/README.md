# Small cases

`check_kernels.py` checks in exact arithmetic: the example with 2 × 2 matrices over the field with two elements; the allowed set and the two-term relation for several parameter sets, from the three-term recurrence of the graph; the existence of the laws on 2 × 3 and 3 × 3 matrices, by summing over all matrices; and the decomposition of the kernel on a strongly regular graph with parameters (100,22,0,6), which it builds from the Steiner system S(3,6,22).

No proof uses these numbers.

- `python3 check_kernels.py` (standard library, a few seconds); the output must equal `check_kernels.txt`

`runs/RUNS.json` holds the hashes.
