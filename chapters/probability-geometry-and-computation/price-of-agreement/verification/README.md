# Programs for the designs with 36 values

`four_sources.py` checks the table of the 6 x 6 square and enumerates all states of the four sources in exact fractions, with the Python standard library. The proof of the proposition on four sources is a check by hand and does not use it. Run `python3 -B four_sources.py`. The output must equal `four_sources.txt`.

The theorem on 36 values rests on the proposition "Computer search", for five and more sources only. What has to be trusted is this. Let S be a Latin square of order 6, given by its six symbols as permutations, or a set of three disjoint permutations and six more that cover the other 18 cells exactly twice. Let T be the set of all permutations that meet each member of S in one cell. Then no two subsets of T both cover all 36 cells and meet across in exactly one cell.

- `two_partitions.rs` is the exhaustive search, in integers, with the Rust standard library. Run `sh search.sh`. The output must equal `search.txt`. The line that counts is `no case survives: no five families`. The lines after it are a control for order 5, where a solution must be found.
- `formulas.sh` writes the 468 cases that are not settled by counting covered cells as SMT-LIB formulas and gives them to the solver of ergodis 0.3.0, which checks a certificate for each answer. The certificates are not stored. Ergodis is public at https://github.com/tavisrudd/ergodis. Only this step needs it. It is a second confirmation, and the proof does not use it. Run `ERGODIS=/path/to/ergodis sh formulas.sh`. The output must equal `formulas.txt`: 468 times `unsat`.
- `count_double_covers.py` confirms the number of sets S of the second type, 649920, by another method. Run `python3 -B count_double_covers.py`. The output must equal `count_double_covers.txt`.
- `permutations.py` is a separate search that does not use the list of the sets S. It looks for three families of permutations directly, with linear programmes in floating point. Each reason for excluding a case is tested in integers, and a failed test only keeps the case. It has two controls in which a solution must be found. Run `uv run --no-project --with numpy --with scipy python permutations.py`. The output must equal `permutations.txt`.

The searches are complete, so there is no separate short certificate. `runs/RUNS.json` holds the commands and the SHA-256 of programs and outputs.
