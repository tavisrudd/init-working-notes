# Certificates for the lengths L(m), and controls for the small tables

All arithmetic is with exact integers. The checks use only the standard library of Python 3 and end in seconds, the third in about half a minute. Run them in this directory.

| Command | Output | What it shows |
|---|---|---|
| `python3 -B check_windows.py certificates/one-3-8.txt certificates/one-4-12.txt certificates/one-5-17.txt certificates/one-6-23.txt certificates/one-7-30.txt certificates/one-8-38.txt certificates/one-9-47.txt certificates/one-10-57.txt certificates/one-11-68.txt certificates/one-12-93.txt certificates/one-13-93.txt.xz` | `check_windows.txt` | The upper bounds for m = 3 to 12: no sequence other than 1,1,1,... passes on 2 + binom(m+1,2) points for m = 3 to 11, and none on 93 points for m = 12. For m = 13 exactly two pass on 93 points. |
| `python3 -B check_last.py check last-steps.txt certificates/one-12-93.txt certificates/one-13-93.txt.xz` | `check_last.txt` | The values L(12) = 92 and L(13) = 373: the two sequences for m = 13 have one continuation up to 105 and 373 points and none on one more point. It also gives the lower bounds for m = 3 to 13, from closed forms. |
| `python3 -B check_fourteen.py certificates/one-14-107.txt.xz` | `check_fourteen.txt` | For m = 14 exactly three sequences other than 1,1,1,... pass on 107 points, and two of them do not pass at every size. |
| `python3 -B check_small_tables.py` | `check_small_tables.txt` | Controls of statements that the chapter proves by hand: the tables of the introduction, the lists for two labels and m = 1 to 4, the thirty systems for three labels and m = 4, the recurrence, and the bound for the coefficients. |

## The certificates

A file `certificates/one-M-POINTS.txt`, compressed with `xz` if it is large, has one line for each node of the search tree in depth-first order. The line gives the integer roots of two products of linear factors, one that is not negative and one that is not positive on the grid 0, ..., POINTS - M. Each gives a bound for the next entry of the sequence. `check_windows.py` computes the signs on the whole grid and the bounds, follows every integer between the bounds, and stops with an error if the number of lines does not match the tree. So the list of sequences at the end is complete, whatever program made the roots. `check_last.py` walks the two trees for m = 12 and m = 13 again with its own arithmetic.

`last-steps.txt` has a line `m a_0 I j j'` for each step from I - 1 to I other points. The two table entries with j and j' marked points leave only one value for the last entry of the sequence, or none in the last step. It was made by `python3 -B check_last.py make last-steps.txt`.

## The search

`windows/` (Rust, with the crates num-bigint, num-integer and num-traits) finds the sequences and writes the certificates. `bash run_windows.sh` builds it and writes all files in `certificates/` again, in about three minutes on one core; its output is `windows.txt`. The search does not have to be trusted, because the certificates are checked.

## What is not checked here

That the sequence for m = 14 passes on every number of points, for all m >= 14, is quoted in the chapter from the chapter "Labelling Rules with Equal Counts on Sets of Equal Size", which has its own check. The lower bounds for m = 3 to 11 are quoted from there too; `check_last.py` confirms them.

`runs/RUNS.json` holds the hashes.
