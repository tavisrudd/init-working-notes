# Exact checks

`check_core.py` works in integers and rationals and checks:

- on random integer cost matrices, that the subsidy process gives the highest prices and the outlays that are computed from least costs by enumeration;
- the numbers of the worked example;
- for several choices of unequal rates, exact relations between the laws of the two ends, between markets of different size, and for the sold goods, serial dictatorship and one more good, with all means computed by enumeration of the release process;
- for unit rates, the formulas for the mean least cost and the mean width, and the numbers in the table of the introduction.

The program stops with an error if a check fails. No proof uses these results. Command, about one second, standard library only:

- `python3 check_core.py`; the output must equal `check_core.txt`

`runs/RUNS.json` holds the hashes.
