# Polynomial identities of the readings

`check_readings.py` builds the network, the six ground states and the six reading vectors from the grid, and checks in exact integer arithmetic:

- the table of synthemes, the pair sums at all six states and the action of the permutations (used in the lemma on six points);
- the quartic at all six states and the Jacobian identity at one state (used in the lemma on the Jacobian; the other states follow by symmetry);
- the list of pentagons for each state (used in the pentagon rule);
- the Jacobian identity for the products of pairs of four variables (used in the theorem on the largest number of null lines).

These identities are used in proofs. The program expands both sides, so it is its own certificate.

It also prints the example of the introduction, checks the alternation of the states for all cyclic orders, and prints the decimals of the text in floating point. Watson's integral is compared with a numerical quadrature. No proof uses these.

Command, a few seconds: `uv run --no-project --with sympy==1.14.0 --with mpmath==1.3.0 python check_readings.py`. The output must equal `check_readings.txt`. `runs/RUNS.json` holds the hashes.
