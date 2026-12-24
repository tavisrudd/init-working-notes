# Checks for the integrals of the balance flow

Only the remark on Casimir functions for odd n rests on a computation, part 7 of `check_integrals.py`. No proof uses the programs.

`check_integrals.py` uses the standard library, exact arithmetic and a fixed seed, and takes about a second. It tests the bracket, the first integrals from principal minors, the two identities for the pentad, the ranks for n = 3 to 9, the relation between the fields for n = 6, the brackets for four people, and the eigenvalue and the exponents in the hypergeometric equation. Parts 2, 3 and 7 work modulo the prime 2^61 - 1. A rank found there is a lower bound over the rational numbers.

`check_blowup.py` uses floating-point numbers with numpy and scipy, and has no certificate. It tests the derivative of the blow-up time, the commuting dual conductances for n = 4, 5, 6, the formula for circulant matrices with n = 5, the elliptic integral for n = 4, and the path formula for complete graphs.

| Command                                                                             | Output                |
|-------------------------------------------------------------------------------------|-----------------------|
| `python3 -B check_integrals.py`                                                     | `check_integrals.txt` |
| `uv run -q --no-project --with numpy --with scipy python -B check_blowup.py`        | `check_blowup.txt`    |

The output of each command must equal the file. `runs/RUNS.json` holds the hashes.
