# Certificates for the gap with at most eight sample points

The exact values of the gap for m = 3 to 8 sample points rest on a finite statement about polynomials with integer coefficients. The certificates here prove it. For m = 1 and 2 the chapter has a proof by hand. No other statement uses a computation, except where it quotes these values.

The statement, with M = m + 1: if d is a nonzero array of integers on the vectors a = (a_1, ..., a_j) with all a_i >= 1 and sum M, for 2 <= j <= M - 1, then the polynomial with the terms M!/(a_1! ... a_j!) d_a t^a has absolute value greater than M!/M^M somewhere on the simplex.

Commands, run in this directory with Python 3.9 or later and the standard library only:

| Command                                                                                                                                                              | Output                  | Shows                                      |
|----------------------------------------------------------------------------------------------------------------------------------------------------------------------|-------------------------|--------------------------------------------|
| `python3 -B small_samples.py check certificates/m-2.json certificates/m-3.json certificates/m-4.json certificates/m-5.json certificates/m-6.json certificates/m-7.json` | `small_samples.txt`     | the statement for m = 2 to 7               |
| `python3 -B second_check.py`                                                                                                                                         | `second_check.txt`      | the same files, with separate code         |
| `python3 -B sample_size_eight.py check`                                                                                                                              | `sample_size_eight.txt` | the statement for m = 8                    |
| `python3 -B table.py`                                                                                                                                                | `table.txt`             | the numbers in the table of the chapter    |

Each takes a few seconds at most.

## What is checked

A certificate is a tree of boxes that together contain all arrays d in question. At each leaf it has rational points of the simplex and integer weights. The program computes the weighted sum of the values of the polynomial at these points. This sum is linear in d, so its least value on the box is found entry by entry. If it is greater than M!/M^M times the sum of the absolute values of the weights, no array in the box satisfies the bound. All arithmetic is with integers or fractions. How the programs start the trees, and why finitely many boxes are enough, is in their headers and in the chapter.

The files in `certificates/` were found by the `build` commands of `small_samples.py` and `sample_size_eight.py`, with floating-point linear programs of scipy. This search does not have to be trusted or repeated.

`runs/RUNS.json` holds the hashes.
