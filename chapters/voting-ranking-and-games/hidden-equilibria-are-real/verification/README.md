# Small cases

`check_small_cases.py` checks in exact arithmetic:

- the solutions of the 1 x 2 game and of matching pennies in the introduction;
- for matrices of size 2 and 3 without a negative principal minor, that all complex solutions are real, and that there are 2^n of them for P-matrices;
- for random matrices with a negative principal minor, two solutions in one orthant and a solution that is not real;
- for small matrix games with entries from -2 to 2, that the bound C(m+n,n)-1 holds and is reached exactly under the conditions (G1) and (G2);
- the number of solutions for generic games on some graphs, among them 41 for four players with two actions on the complete graph.

For nondegenerate games each sign vector gets a rational certificate that it occurs or that it does not. The program re-checks these and stops with an error if a check fails. No proof uses these results. Command, a few seconds, with SymPy:

- `uv run --no-project --with sympy python check_small_cases.py`; the output must equal `check_small_cases.txt`

`runs/RUNS.json` holds the hashes.
