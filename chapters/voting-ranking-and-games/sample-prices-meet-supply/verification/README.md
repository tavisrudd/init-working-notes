# Small markets

`check_prices.py` checks in integers and rationals:

- the table of three buyers in the introduction;
- for random markets with integer values and up to four goods, that the prices from the formula with optimal values are balanced, by the inequalities of the definition; that the numbers of tied buyers and the counts of demand are those of the text; and that a new buyer demands the good that she has in the best assignment;
- the bounds for the number of buyers at the smallest clearing prices in such markets;
- the probability 1/2, and the expected share of the copies sold, for all supplies q ≤ m ≤ 40.

The program stops with an error if a check fails. The random markets are samples and not all cases. No proof uses these results. Command, under a second, standard library only:

- `python3 check_prices.py`; the output must equal `check_prices.txt`

`runs/RUNS.json` holds the hashes.
