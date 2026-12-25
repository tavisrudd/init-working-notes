# Table of levels and small checks

No proof in the chapter uses a computation. The scripts reproduce the numbers in the text and test the statements in small cases.

`levels.py` computes the table of levels of the introduction and the example with ten scores. Each rule is a bound on an integral of a nonincreasing function, so left and right Riemann sums enclose the integral, and the grid is refined until the enclosure decides. The arithmetic is floating point. With `--check` it reads the table and tests only that each printed rank passes and the next one fails.

`small_cases.py` works in exact fractions with fixed seeds. It tests the comparison of joint laws and the bound for the mean on random systems of scores, computes the exact values for two and three scores and for one point on the circle, computes the examples with four and seven scores in which the circle is not optimal, and tests the comparison for finite populations over all subsets.

Commands, run in this directory (Python 3.9 or later, standard library only):

- `python3 -B levels.py` (about two seconds); the output must equal `levels.txt`
- `python3 -B levels.py --check levels.txt` (about a second); the last line must be `all rows ok`
- `python3 -B small_cases.py` (about two seconds); the output must equal `small_cases.txt`

`runs/RUNS.json` holds the hashes.
