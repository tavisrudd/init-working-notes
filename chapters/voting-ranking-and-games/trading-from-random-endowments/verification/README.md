# Small markets

`check_small_markets.py` checks by exact enumeration over all endowments:

- both theorems, for every set of owners and every given owner, for all strict rankings with at most four owners, and for random rankings with five;
- for three owners and all rankings, that the sets found from the definition, by trying every order of execution, are those found by a greedy run;
- the table of the introductory example, and the counterexample with two owners for unions of trading cycles.

Renaming owners or houses changes neither theorem. So for up to four owners the first ranking is taken to be 1, 2, ..., n and the others are listed without regard to their order. This meets every class of rankings.

The program stops with an error if a check fails. No proof uses these results. Command, less than a minute, standard library only:

- `python3 check_small_markets.py`; the output must equal `check_small_markets.txt`

`runs/RUNS.json` holds the hashes.
