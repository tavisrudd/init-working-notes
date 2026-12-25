# Small checks and the table of bounds

No proof in the chapter uses a computation. The scripts reproduce the numbers in the text and test the statements in small cases, in exact fractions.

`bounds.py` computes the comparison table of the introduction: the bound of the chapter, Theorem 4 of Barber, Candès, Ramdas and Tibshirani, the smaller one of Remark A.3 and (14) of Gasparin, Theorem 6 of Yi, and the level that guarantees a miss probability of at most α. It also gives the single numbers quoted in the text, and it checks the comparisons with the other bounds on a grid of folds and levels.

`small_cases.py` checks the example with five points; the least eigenvalue of the conflict matrix for a few small folds, by an exact elimination that shows that the shifted matrix is positive semidefinite and singular; the example of a score that depends on the number of the fold; the rules for two folds of two, three and four points, built as in the proof and counted; and the constants and the mixture for a fixed number of folds.

Commands, run in this directory (Python 3.9 or later, standard library only):

- `python3 -B bounds.py` (about a second); the output must equal `bounds.txt`
- `python3 -B small_cases.py` (about a second); the output must equal `small_cases.txt`

`runs/RUNS.json` holds the hashes.
