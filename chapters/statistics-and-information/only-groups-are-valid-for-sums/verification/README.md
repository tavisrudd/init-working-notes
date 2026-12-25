# Simulated powers, small cases and quoted numbers

No proof in the chapter uses a computation.

`power.py` is the simulation behind the table of powers in the introduction. It has two samples of normal values, one-sided tests, 40,000 trials for each row and a fixed seed. Its stored output is `power.txt`. A simulation has no certificate.

`check_numbers.py` reads `power.txt` and does not repeat the simulation. It prints the rows of the table, checks that the simulated sizes do not exceed the level by more than chance allows, and compares the simulated powers of the t test with their exact values, found by numerical integration. It then checks, in exact arithmetic except where noted:

- the example with two samples of five and all 25 swaps, at every level up to 1/2;
- the probability of at most one inversion of ten points;
- all graphs with at most five points, without ties: the bounds of the theorem on swaps, the value at the level 1/2, and the case of equality at the strictest level;
- the constant 0.40492 (floating point);
- all lists on three points: each that is not a group fails for some scores;
- the three sign flips that are exact for identically distributed data and form no group, on sample data.

Commands, run in this directory:

- `python3 -B check_numbers.py` (standard library, a few seconds); the output must equal `check_numbers.txt`
- `uv run --with numpy --with scipy python power.py` (about 15 seconds) writes the simulation again

`runs/RUNS.json` holds the hashes.
