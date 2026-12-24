# The certificate, the table and small cases

`certify_order.py` proves in ball arithmetic that the derivative of order 7700 of the limit profile is negative at one point. This is the proposition on one derivative of the limit profile, the only statement that rests on a computation. The error of the trapezoid rule is bounded as in its proof. The run is itself the check.

`check_table.py` gives the table of the introduction, the values of the limit profile and its comparison with finite electorates. It enumerates the 216 profiles of three voters and three candidates. The columns for three voters and for infinitely many voters are numerical integrals; the simulated values for three voters are printed for comparison and one of them is low by more than two standard errors. The other entries are simulated with a fixed seed and have standard errors, but no certificate. No proof uses them.

`check_three.py` checks in rational arithmetic the identities for three candidates with up to 13 voters. It then tests the signs of all differences of the probabilities for three to seven candidates that the files in `data/` determine. These files hold integer enclosures written by `moments.rs`, whose header says how rounding is bounded. They support one sentence of the introduction and no theorem.

Commands, run in this directory:

- `uv run --no-project --with python-flint==0.9.0 python certify_order.py 7700` (about ten seconds); the output must equal `certify_order.txt`
- `uv run --no-project --with numpy==2.5.5 python check_table.py 1000 1` (less than a minute); the output must equal `check_table.txt`
- `python3 check_three.py` (standard library, one second); the output must equal `check_three.txt`
- `rustc -O -C target-cpu=native -o moments moments.rs`, then `./moments 2 121`, `./moments 4 81` and `./moments 6 33` write the files in `data/`; this is slower and need not be repeated

`runs/RUNS.json` holds the hashes.
