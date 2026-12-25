# Small cases

No proof in the chapter uses a computation. `small_cases.py` tests statements of the chapter in exact fractions with fixed seeds:

- `waiting`: the theorem on the waiting time for three goods, with one copy of each and with two copies of one of them, for random laws of the lists and for the coupon collector. The mean number of lists needed, from a recursion over the counts of lists that meet each set of goods, equals the mean of the maximum in the theorem, from an integral over a triangle. For two goods it equals the formula of the example.
- `hall` and `box`: the probability that random lists serve the goods against the Dirichlet probability, for two goods.
- `flow`: the mean size of a largest matching for two goods and three lists.
- `quantile`: the law of the highest clearing prices of a sample, for populations with ties, atoms and lists and three goods, against the Dirichlet mass of the polygon of possible demands.
- `core`: the mean value of the critical goods, for populations with atoms and lists and three goods.

The laws are samples and not all cases. The theorem on the waiting time is tested through its mean only. The program stops with an error if a test fails.

Command, run in this directory (Python 3.9 or later, about two seconds, standard library only):

- `python3 -B small_cases.py`; the output must equal `small_cases.txt`

`runs/RUNS.json` holds the hashes.
