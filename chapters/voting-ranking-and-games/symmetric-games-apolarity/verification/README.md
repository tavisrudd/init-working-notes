# Small cases

`check_small_cases.py` checks in exact arithmetic:

- the example with four players, in rationals: the gain polynomial, its form as a sum of two cubes, and the seven equilibria in which everybody mixes, directly from the payoffs;
- for two, three and four players and random games with and without symmetry, modulo the prime 1000003: the dimensions of the spaces of functions of given degree on the three solution schemes, against the theorem on graded characters, and for symmetric games the trace of one permutation of each cycle type;
- for the same numbers of players and modulo the same prime: the dimensions of the rings at t = 0, computed from their generators and relations.

The random games come from a fixed seed. The program stops with an error if a check fails. No proof uses these results. Command, a few seconds, standard library only:

- `python3 check_small_cases.py`; the output must equal `check_small_cases.txt`

`runs/RUNS.json` holds the hashes.
