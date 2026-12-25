# Census of machines with two inputs

`census.rs` treats every strongly connected machine with n = 2 to 6 states and two inputs and counts those for which some balanced law makes all states predict differently. The criterion is the proposition "Linear test for two inputs" of the chapter. The enumeration is complete: a machine is numbered by the order in which a search from one state first visits the others, and each numbering stands for (n-1)! labelled machines. Arithmetic is modulo the prime 2^61 - 1, and the header says why the ranks are right.

There is no certificate shorter than the enumeration. `check_census.py` recounts the rows n = 2, 3, 4 with another program and another linear system, over the rationals, and compares them with the record. The rows n = 5 and 6 rest on `census.rs`.

| Command                          | Output             | Time       |
|----------------------------------|--------------------|------------|
| `sh census.sh 6`                 | `runs/census.txt`  | 30 seconds |
| `python3 -B check_census.py`     | `check_census.txt` | 3 seconds  |

The first needs the Rust compiler `rustc` and no packages, the second Python with its standard library. `runs/RUNS.json` records the run with the hashes of the program and the output. No theorem of the chapter uses the census.
