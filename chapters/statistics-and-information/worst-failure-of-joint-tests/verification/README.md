# Exact checks for combining a valid and a flawed experiment

`check_composition.py` tests, on small examples and in exact arithmetic over ℚ(√5), the constructions in the sections "Adding a valid experiment to a flawed one" and "Experiments that never do harm". It checks the values for the pentagon, the valid experiment built from a doubly nonnegative matrix, the step used for graphs, and, for one valid experiment, the flawed experiment that shows why complete positivity is necessary. For that flawed experiment it computes the inflation S(P) exactly and compares it with the proved bound 1/u.

Run `uv run --no-project --python 3.14 python check_composition.py` in this directory. It uses the standard library only and takes about a second. The output must equal `check_composition.txt`, whose last line is `all checks passed`.

These are checks of examples. The general statements are proved in the chapter, and no proof uses this program. The theorem of Maxfield and Minc is quoted there and is not tested here.
