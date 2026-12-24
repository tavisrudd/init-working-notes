# Small cases

`check_small_cases.py` checks by exact enumeration, in integers and fractions:

- the table of the introductory example, with the number of trading cycles;
- the law of the batches, the law of the services, and the joint law of the largest self-clearing subsets with the final allocation, for top trading cycles, serial dictatorship and a rule given by random inheritance trees: all rankings with at most three agents, 60 random tables with four;
- for top trading cycles with two and three owners and all rankings: the mean and the second moment of the number of self-clearing sets, when the bounds are attained, and that two sets have a joint law free of the rankings only if one contains the other;
- the batches of newcomers when there is one tenant;
- that all batches are single if owners point only at houses of owners who are present;
- the joint law of the final matching and the runner-up map in deferred acceptance, for up to three women and three men and all lists of the men, with equal and with unequal weights.

Renaming houses or permuting agents changes none of the statements about batches. So for up to three agents the first ranking is taken to be 1, 2, ..., n and the others are listed without regard to their order. This meets every class of rankings. The same lists are used for the women. With unequal weights these are only some of the cases.

The rule given by inheritance trees and the random tables use a fixed seed. The program stops with an error if a check fails. No proof uses these results. Command, a few seconds, standard library only:

- `python3 check_small_cases.py`; the output must equal `check_small_cases.txt`

`runs/RUNS.json` holds the hashes.
