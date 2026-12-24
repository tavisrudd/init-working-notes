# Exact checks for the balance flow

`check_flow.py` works with fractions only. It has a fixed seed and takes about a second.

- Part 1 evaluates the derivative of the sum of squared cosines for the two networks in the remark on that sum, with 30 and with 19 points. Both values are positive rational numbers. Part (a) of the remark rests on this evaluation.
- Part 6 evaluates the circular minor of order three in the example on six points, and tests the equations for the sums and differences of opposite entries for four points.
- Parts 2 to 5 test identities and theorems on random rational matrices: the rate of a circular minor as a sum of relay gains, the present chords at positive times, the split weights of the resistances, and the formula for stars. The text proves these for all matrices, and no proof uses the tests.

Command:

- `python3 -B check_flow.py`; the output must equal `check_flow.txt`

`runs/RUNS.json` holds the hashes.
