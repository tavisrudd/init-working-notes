# Small cases

`small_samples.py` checks, in integers:

- the count of samples for every rule that labels a point by the number of sample points below it, with at most three sample points, at most three labels and at most four further points;
- the three counts in the example of the middle gap;
- the bound of the finite test for two blocks, for at most three sample points. The header of the script says why the search is complete;
- the bound of the general finite test, for two and three blocks and at most three sample points, where its constants are log 2 and (log 2)/2 and the condition is one on integers.

The example on small samples prints the last two items. No theorem of the chapter uses these computations.

Command, run in this directory: `python3 small_samples.py` (standard library, about a second). The output must equal `small_samples.txt`.

`sharp_rules.py` checks, in integers and without a search:

- the rules stored in `sharp_rules_data.txt`, for p = (1,1), (2,1), (3,1) and (2,2), on 3, 5, 7 and 9 points: the counts of samples are those of the Dirichlet law on every proper subset with at least m points, and not on the whole set. The header of the script gives the format. The remark on two blocks and at most three sample points uses the rule for (2,2); the other three cases are proved in the text;
- the partition into intervals by odd gaps and the rule made from it, for at most four sample points, with the table and the counts of the two examples on five points;
- the probability 25/48 in the example with three cells.

Command, run in this directory: `python3 sharp_rules.py` (standard library, less than a second). The output must equal `sharp_rules.txt`. No theorem of the chapter uses this computation.

`runs/RUNS.json` holds the hashes.
