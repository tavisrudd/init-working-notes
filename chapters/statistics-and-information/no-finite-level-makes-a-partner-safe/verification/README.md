# Two partners of level 1 that do almost all the harm of a valid partner

`check_levels.py` proves the proposition "Exact certificates" of the chapter. For the walk on the pentagon and for the walk on the Schläfli graph it builds the symmetric tensor of order three that is given there, on the outcomes of a valid partner and one silent outcome. It checks in rational arithmetic that the tensor is symmetric and nonnegative and that all its slices are positive semidefinite, by exact elimination. By the lemma "Level 1 as exchangeable triples" the partner is then of level 1. It evaluates the quotient of one joint statistic beside this partner and compares it with 1.34 and 1.99. It also checks that the graph on the 27 lines has the regularity stated in the chapter.

Run `python3 -B check_levels.py` in this directory. It uses the Python standard library only and takes about a second. The output must equal `check_levels.txt`, whose last line is `all checks passed`.

No other statement of the chapter uses this program.
