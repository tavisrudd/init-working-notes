# Two triangles of bits, and a forgotten label

Two statements of the chapter rest on a computation. Both computations end in integer arithmetic.

## Two triangles of bits

The theorem says that all compatible laws of one pair of three bits with one pair of three other bits have a signed joint law of total variation at most 4. The text reduces it to a finite list of 8 by 8 sign matrices y with a fixed column and a fixed row. For each of them 4 - y must be a nonnegative combination of the 144 indicators of products of two edges of the 3-cube.

`two_triangles.rs` goes through the list, 32,373,430 matrices up to symmetry. A simplex method in floating point proposes the coefficients. The program then looks for a denominator D for which D times the coefficients are nonnegative integers, and compares both sides in all 64 cells in integers. So a wrong proposal could only show as a failure. There is none, and the largest denominator is 23. The combinations are not stored, since each matrix has its own.

`two_triangles.txt` is the recorded output of the full run, `bash two_triangles.sh 16`. **This is the longer run**: about 40 seconds on 16 threads and several minutes on one. It is not among the quick commands below. The numbers of matrices and the zeros after "priced above the bound" and "without exact solution" must be the same in every run. The other numbers depend on the order in which the threads work.

`count_matrices.py` finds the number of matrices in both cases without listing them, so none is missing from the run. `check_part.py` lists the matrices for the first 12 choices of the first three rows with a second program, compares their number with that of `two_triangles.rs`, and runs this part again. As a control it asks for the bound 2 in place of 4, which must fail for some matrices.

## A forgotten label

`forgotten_label.json` has two pairs of polynomials with decimal coefficients. One is an admissible function for the family P and gives an upper bound for its price W with t = 1/2. The other is an admissible functional for the pair laws of three bits of which any two differ, and gives a lower bound. `forgotten_label.py` bounds both on the whole unit circle in integer arithmetic, with the rounding and the points between the nodes counted.

## Quick commands

Run from this directory. The output must equal the stored file.

| Command                         | Output                | Time       |
|---------------------------------|-----------------------|------------|
| `python3 -B count_matrices.py`  | `count_matrices.txt`  | 1 second   |
| `python3 -B check_part.py`      | `check_part.txt`      | 10 seconds |
| `python3 -B forgotten_label.py` | `forgotten_label.txt` | 3 seconds  |

The Python programs use the standard library only. `check_part.py` and `two_triangles.sh` need the Rust compiler `rustc` and no packages.
