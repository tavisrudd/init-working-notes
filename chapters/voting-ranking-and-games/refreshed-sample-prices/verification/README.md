# Refreshed prices in small markets

`check_refreshed.py` checks in integers and rationals:

- the table of the introduction;
- for random sets of buyers with integer values, over all orders of arrival and all random subsets: the joint law of the named goods, the expected value and the expected revenue of refreshed prices, as identities if the copies are at most one more than the sample buyers, and as bounds otherwise. Prices are computed from the subset alone, and the favourite is found by comparing utilities;
- the bound 1 − 1/e for the share sold, for all 1 ≤ a ≤ m ≤ 60;
- enclosures of the numbers c_n for small n.

The program stops with an error if a check fails. The random sets are samples and not all cases. No proof uses these results. Command, about a second, standard library only:

- `python3 check_refreshed.py`; the output must equal `check_refreshed.txt`

`runs/RUNS.json` holds the hashes.
