# Ball-arithmetic certificate for the explicit pairs of sensors

`parity_forever.py` proves the finite part of two statements, for a fair bit and the entropy in bits.

- Theorem "An explicit pair": a flip sensor with error 1/50 against a sensor that is blank with probability 11/245 and otherwise flips with error 1/65. The equality of the two Bhattacharyya coefficients is checked in rational arithmetic. For every n up to 400 the sign of the difference of the two uncertainties is checked. The four bounds of the lemma "Explicit tail bounds" are evaluated at n = 400. By that lemma they hold for every larger n of the right parity.
- Example "Nine changes": error 1/10000 against blank probability 1/71, signs for n up to 40.

All real numbers are balls with proved error bounds, at 128 bits, in Arb (FLINT) through the Python package python-flint 0.9.0. Infinite sums are cut off with an explicit bound for the tail. An assertion fails if a sign is not certain. Trusted: Python, python-flint and FLINT.

Run from this directory. It takes about a second. The output must equal `parity_forever.txt`.

    uv run --no-project --with python-flint==0.9.0 python -B parity_forever.py 400

`runs/RUNS.json` records the run with the hashes of the program and the output.
