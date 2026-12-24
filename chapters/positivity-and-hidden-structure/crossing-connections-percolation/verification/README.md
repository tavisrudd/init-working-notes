# Exact checks for crossing connections

`check_crossing.py` works with integers and fractions only and checks:

- the factorised difference between parallel and crossing on the square, for four arbitrary edge parameters, and the values 9/16 and 7/16 at 1/2;
- both bounds of the crossing criterion and the six inequalities of the conditional proposition on two graphs without disjoint crossing paths, one of which contains a complete graph on five vertices. Each difference, times the square of the normalising constant, is a polynomial in the odds of the edges and in q, and no coefficient is negative. This proves the inequalities for these two graphs, for all parameters and every q > 0. On the square with both diagonals, which has the disjoint paths, negative coefficients appear;
- the product formula for the hidden signs, and that all means are at most 1, for five terminals on a graph that is not planar, at one choice of rational parameters and q = 1, 3/2, 2, 3;
- the lowest terms used for K(2,3) and the identities for the four-cycle.

No proof uses these numbers.

Command, about two seconds:

- `uv run --no-project --with numpy==2.5.5 python check_crossing.py`; the output must equal `check_crossing.txt`

`runs/RUNS.json` holds the hashes.
