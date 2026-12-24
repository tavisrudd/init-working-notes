# Enumerations and small cases

`two_cuts.cpp` enumerates all cut rules with two cuts on five points whose proper subsets with at least two elements are perfect. It counts those that fail on all five points. It then takes the others up to relabelling and enumerates their extensions to six points whose proper subsets are perfect, and finds that none fails on six points. The proposition on two cuts uses this. A complete enumeration has no shorter certificate.

`check_small_cases.py` checks, in integers:

- the translation-invariant forms in three variables with integer coefficients at least -1: a complete enumeration finds none except zero in the degrees 5 to 10. The same proposition uses this;
- the table of a rule on five points: its 25 proper subsets with at least two elements are perfect, and the whole set is not;
- the half circles for three equidistant points;
- the counting lemma for two cuts made in turn, on random point sets in the plane with a fixed seed.

`five_is_sharp.py` checks the rule on five intervals: all 70 patterns of four points are perfect, and one point in each interval is not. The example on five intervals uses this.

The last two items of the list are illustrations and support no proof. Commands, run in this directory:

- `sh two_cuts.sh` (a C++17 compiler, about four seconds); the output must equal `two_cuts.txt`
- `python3 check_small_cases.py` (standard library, less than a second); the output must equal `check_small_cases.txt`
- `python3 five_is_sharp.py` (standard library, less than a second); the output must equal `five_is_sharp.txt`

`runs/RUNS.json` holds the hashes.
