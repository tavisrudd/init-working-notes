# Simulated misses at a stopping time

No proof in the chapter uses a computation. The simulation shows how the first-order correction for a fixed level behaves at finite sizes.

`stopsim.rs` simulates the mean miss of a one-sided prediction for uniform data, with target 0.1 and smallest sample size 100 or 1000, at the nominal level and at the corrected level. It tries three families of stopping rules that know the population, each with seven thresholds. Every mean is therefore a lower bound for the largest mean miss over all stopping times, up to the simulation error. The file explains the rules. It is written in Rust, uses only the standard library, and works in floating point with fixed seeds and 12 threads.

`check_table.py` recomputes the constant 0.5607 and the corrected levels, tests the simulated miss at the smallest size against its exact value, and compares the table of the chapter with the recorded output. It does not simulate.

Commands, run in this directory:

- `python3 -B check_table.py runs/stopsim.txt` (well under a second, Python 3.8 or later, standard library only); the last line must be `all rows ok`
- `TMPDIR=/tmp bash run.sh` (about five minutes, needs `rustc`); the output must equal `runs/stopsim.txt`

`runs/RUNS.json` holds the command and the hashes of the programs and of the recorded output. No certificate exists for a Monte Carlo mean.
