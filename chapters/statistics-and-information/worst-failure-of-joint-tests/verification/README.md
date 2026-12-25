# Exact checks for combining two experiments

`check_composition.py` tests, on small examples and in exact arithmetic over ℚ(√5), the constructions in the sections "Adding a valid experiment to a flawed one" and "Experiments that never do harm". It checks the values for the pentagon, the valid experiment built from a doubly nonnegative matrix, the step used for graphs, and, for one valid experiment, the flawed experiment that shows why complete positivity is necessary. For that flawed experiment it computes the inflation S(P) exactly and compares it with the proved bound 1/u.

Run `uv run --no-project --python 3.14 python check_composition.py` in this directory. It uses the standard library only and takes about a second. The output must equal `check_composition.txt`, whose last line is `all checks passed`.

These are checks of examples. The general statements are proved in the chapter, and no proof uses this program. The theorem of Maxfield and Minc is quoted there and is not tested here.

`check_two_copies.py` computes, in rational arithmetic, the exact inflation of the kernel with four outcomes in the section "How many outcomes a failure needs", alone and beside its own copy. The remark "The exact value for two copies" rests on it. The program goes through every nonempty support, up to symmetry, and stops with an error if a principal submatrix is singular, so the search is complete. The theorem before the remark gives only the lower bound for two copies, which is proved by hand.

Run `uv run --no-project --python 3.14 python check_two_copies.py` in this directory. It uses the standard library only and takes a few seconds. The output must equal `check_two_copies.txt`, whose last line is `all checks passed`.
