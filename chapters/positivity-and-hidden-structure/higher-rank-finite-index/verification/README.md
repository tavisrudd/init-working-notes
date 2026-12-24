# Exact check for one apartment

No proof in the chapter rests on a computation. `check_apartment.py` gives the table in the example on small balls: the numbers of positive and negative squares of the form with matrix 2^d on the vertices at distance at most 0, 1, 2, 3 and 4 from a vertex of one apartment of the building of SL_3. It computes the inertia with fractions, by symmetric elimination.

| Command                      | Output                |
|------------------------------|-----------------------|
| `python3 check_apartment.py` | `check_apartment.txt` |

The last line of the output is `ALL OK`. The command takes less than a second. `runs/RUNS.json` holds the hashes.
