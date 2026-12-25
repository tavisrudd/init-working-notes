# Small cases

`small_samples.py` checks, in integers:

- the count of samples for every rule that labels a point by the number of sample points below it, with at most three sample points, at most three labels and at most four further points;
- the three counts in the example of the middle gap;
- the bound of the finite test for two blocks, for at most three sample points. The header of the script says why the search is complete;
- the bound of the general finite test, for two and three blocks and at most three sample points, where its constants are log 2 and (log 2)/2 and the condition is one on integers.

The example on small samples prints the last two items. No theorem of the chapter uses these computations.

Command, run in this directory: `python3 small_samples.py` (standard library, about a second). The output must equal `small_samples.txt`.

`runs/RUNS.json` holds the hashes.
