# The table for derangements

Corollary 2.8 of the chapter, the table of worst sizes and the statement on fresh random draws, is computer-assisted. It rests on the theorems of Section 2 and on `check_table.py`. The start of the induction in Lemma 2.4, for 14 and 15 points, is a computation too. No other proof uses a program.

`check_table.py` works in exact fractions and optimises nothing: the cut, the number of places of one unit and the slope of the line for fresh draws are stored in it for each entry. It checks the degrees of the characters of the symmetric groups on 14 and 15 points, both columns of the table, and that the line lies above the bound on the whole interval, cell by cell. Floating point only proposes cuts there; each is then used in exact arithmetic. It also checks upper bounds for balanced relabellings of two samples, which the chapter does not state.

`spectrum_and_table.rs` is an independent evaluation in exact integers and in intervals with outward rounding. It computes all eigenvalues of the derangements for 4 to 24 points, evaluates the table and the statement on fresh draws, and runs the statistic that reaches the lower column in full on the permutations of 7 and of 8 points. The bound for the degrees is reported as false for 8, 9, 10 and 12 points, which the lemma does not cover.

Commands, run in this directory (Python 3.9 or later with its standard library; a Rust compiler for the second):

- `python3 -B check_table.py` (about two seconds); the output must equal `check_table.txt`
- `sh spectrum_and_table.sh` (about 20 seconds); the output must equal `spectrum_and_table.txt`

`runs/RUNS.json` holds the hashes.
