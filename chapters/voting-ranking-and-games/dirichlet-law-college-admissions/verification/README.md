# Small cases

`check_small_cases.py` checks in integers and rationals:

- the counting theorem, for all rankings with two colleges of one seat, two students and one or two further ones, and for random rankings with other quotas;
- the table of three students, and the probabilities 1/3 and 7/24 that a new student is refused everywhere at the two ends;
- for three proposers and all lists of three receivers, both groupings of the mixed discriminant and the count of forests, against enumeration of the proposers' lists;
- the integral of the determinant of the uniform demand map for at most four proposers;
- the law of the number of proposals for at most four proposers, against enumeration for at most three.

The program stops with an error if a check fails. No proof uses these results. Command, a few seconds, standard library only:

- `python3 check_small_cases.py`; the output must equal `check_small_cases.txt`

`runs/RUNS.json` holds the hashes.
