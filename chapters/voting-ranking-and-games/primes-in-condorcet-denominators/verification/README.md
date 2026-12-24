# Enumerations and checks

Two kinds of files are here: the programs and recorded outputs of long enumerations, on which the computer-assisted statements rest, and fast checks.

## Long enumerations

They need not be repeated. The outputs are in `runs/`, with hashes in `runs/RUNS.json`. DIR is a directory for compiled programs. The times are for one ordinary machine.

| Output                       | Commands                                                                            | Time                              | Used for                                               |
|------------------------------|-------------------------------------------------------------------------------------|-----------------------------------|--------------------------------------------------------|
| `runs/spectrum.txt`          | `rustc -O spectrum.rs -o DIR/spectrum`, then `DIR/spectrum r` for r = 2, 3, 4, 5, 6 | at most ten minutes, mostly r = 6 | the determinants of order 6                            |
| `runs/clusters-4-3.txt`      | `rustc -O clusters.rs -o DIR/clusters; DIR/clusters 4 3`                            | about a second                    | the vertices bad at 3                                  |
| `runs/clusters-6-7.txt`      | `DIR/clusters 6 7`                                                                  | 46 seconds                        | the vertices bad at 7                                  |
| `runs/kernels-8-37.txt`      | `rustc -O kernels.rs -o DIR/kernels; DIR/kernels 8 37 46945 999999 1`               | 60 seconds                        | the kernels for 37, first program                      |
| `runs/kernel-check-8-37.txt` | `gcc -O3 -march=native -fopenmp kernel_check.c -o DIR/kc; DIR/kc 8 37 46945`        | 94 seconds, on 24 threads         | the kernels for 37, second program, a different method |

All of them are exhaustive over the domain stated in the header of the program, in exact arithmetic. The completeness of an enumeration has no certificate. For the prime 37 two different programs agree.

## Fast checks

- `check_small.py`: the probability of a Condorcet winner for three and four candidates from the coefficient formula, the factors of the published denominators for five and six candidates, the determinants of order at most 5, the displayed vertices for the primes 3 and 7, the small-steps condition and the exponents of 3 and 7, and the lines of the recorded outputs that the text uses.
- `check_minors.py`: the minors for four candidates. This is the enumeration on which that statement rests.
- `check_top37.py`: reads `runs/kernels-8-37.txt`. It excludes eight classes with integer vectors, solves for the vertex with denominator 74, and checks the small-steps condition and the exponents of 37.
- `check_kernels.py`: reads `runs/kernel-check-8-37.txt`. The 72 forms left are the two orbits named in the text.
- `corner_tie.py`: for eight candidates and the prime 3, the two leading terms vanish modulo 3.

Commands, at most a few seconds each; each output must equal the file with the same name and the ending `.txt`:

- `python3 check_small.py`
- `uv run --no-project --with numpy==2.5.5 python check_minors.py`
- `uv run --no-project --with numpy==2.5.5 python check_top37.py`
- `python3 check_kernels.py`
- `python3 corner_tie.py`
