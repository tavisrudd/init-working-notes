# Small cases

`check_counts.py` checks in integer arithmetic, with fixed seeds: the two identities of the counting theorem for random matrices with 3 and 4 rows; the example in the introduction; that random cyclic kernels on alternating points attain the bound for all sizes; that random circle games have the ends of the runs as the only core that passes all tests; and the bound for tournaments, over all tournaments with at most 5 vertices and for the rotational tournaments with 3 to 9 vertices.

No proof uses these numbers.

- `python3 check_counts.py` (standard library, a few seconds); the output must equal `check_counts.txt`

`runs/RUNS.json` holds the hashes.
