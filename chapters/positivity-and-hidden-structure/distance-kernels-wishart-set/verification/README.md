# Small cases

`check_kernels.py` checks in exact arithmetic: the example with 2 × 2 matrices over the field with two elements; the allowed set and the two-term relation for several parameter sets, from the three-term recurrence of the graph; the existence of the laws on 2 × 3 and 3 × 3 matrices, by summing over all matrices; and the decomposition of the kernel on a strongly regular graph with parameters (100,22,0,6), which it builds from the Steiner system S(3,6,22).

`check_triangle_free.py` checks, for the section on triangle-free strongly regular graphs: the matrix of the full stars and the decomposition of the kernel on five graphs, one of them with parameters (77,16,0,4); the condition on the parameters up to 200 neighbours; and the matrix of the pairs at distance two with their common neighbours, with the weights of the kernel.

No proof uses these numbers.

- `python3 check_kernels.py` (standard library, a few seconds); the output must equal `check_kernels.txt`
- `python3 -B check_triangle_free.py` (standard library, less than a second); the output must equal `check_triangle_free.txt`

`runs/RUNS.json` holds the hashes.
