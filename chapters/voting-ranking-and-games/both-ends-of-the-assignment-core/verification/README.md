# Exact checks

`check_both_ends.py` works in integers and rationals and checks:

- the numbers of the worked market with two buyers and three goods;
- on random integer cost matrices, the first event at equal and unequal speeds, the highest prices after it, and the formula and inequality when a buyer joins, with all ends computed from least costs by enumeration;
- the closed forms of Q_2, Q_3 and Q_4 as identities of rational functions of n, by evaluation at more points than the degree bound, and that the probabilities of all forests add up to 1;
- the conditional means in the remark on the dependence of the surcharge.

The program stops with an error if a check fails. The values of Q_3 and Q_4 rest on it; no other proof uses it. Command, under one second, standard library only:

- `python3 check_both_ends.py`; the output must equal `check_both_ends.txt`

`runs/RUNS.json` holds the hashes.
