# Small cases

`check_students.py` checks in exact arithmetic, by enumeration:

- the two tables of the example with four students and two colleges;
- the theorem on a random part of the students, for every subset, in all markets with four students and two colleges with one seat (one drawn auxiliary ranking for each), and in drawn markets with five or six students and two or three colleges; many of them have an unfilled college;
- the corollary on arrivals, for drawn sets of five or six students in all orders;
- the theorem that rankings decide, for all path-independent choice functions that fill two seats on four and on five students;
- the example of the college that takes the two ends, for the picks of one and of two further students and four sizes of the group;
- the chance that all seats are filled in the example with two groups, for samples of two and three.

The program stops with an error if a check fails. The theorems on independent samples and the coupling have no test of their own. No proof uses these results.

Command, run in this directory (Python 3, standard library only, a few seconds): `python3 -B check_students.py`. The output must equal `check_students.txt`. With the name of one test, for example `python3 -B check_students.py table`, only that test runs.

`runs/RUNS.json` holds the hashes.
