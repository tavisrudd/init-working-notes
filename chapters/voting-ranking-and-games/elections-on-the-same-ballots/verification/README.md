# Small cases

`check_small_cases.py` recomputes, in exact integers and rationals, the example with three candidates, the values quoted for the bound on all-different winners up to twenty candidates, and the probabilities for a non-uniform law of the ballots. It also tests the inequalities of the chapter, with their equality conditions for two rules and for two agents, on random weighted pluralities and additive valuations without ties, with a fixed seed. The header of the script lists the tests. The random tests cover weighted pluralities only, not all neutral monotone rules.

No proof uses these computations, and the Gaussian proposition is not tested.

- `python3 check_small_cases.py` (standard library, a few seconds); the output must equal `check_small_cases.txt`.

`runs/RUNS.json` holds the hashes.
