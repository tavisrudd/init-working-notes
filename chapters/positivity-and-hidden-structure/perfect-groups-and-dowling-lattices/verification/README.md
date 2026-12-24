# Wreath products and Dowling lattices in small cases

`check_wreath.py` compares the statements of the chapter with direct calculations. All arithmetic is exact, in rational numbers and in Q(√5). It uses the Python standard library only. No proof depends on it.

- Flats: the Dowling lattices of Z_2 (n = 2, 3), Z_3 (n = 3) and S_3 (n = 2) are enumerated. Their Möbius functions are compared with the product formula for the characteristic polynomials, and the matrix of the joins is tested by elimination at points inside and outside the stated set.
- Groups: for wreath products of Z_2, Z_3 and S_3, for G(4,2,2), G(4,2,3), G(3,3,3) and G(4,4,3), the whole group matrix is tested by elimination, at points on both sides of each threshold.
- A_5 and n = 2: the irreducible characters of A_5 are built from the permutations and checked for orthonormality. The 20 multiplicities are summed over all 7200 elements. The least one is negative at 20.9, zero at 21 and positive at 22.
- Shift sums: for several groups G(m,p,n) with p < m the signs of all sums are compared with the stated set. For G(m,m,3), m = 3 to 7, the three printed polynomials and the stated set are checked.

In the lines for groups, `t:1` says that the matrix is positive semidefinite at t, and `t:0` that it is not.

Run from this directory. It takes less than a minute, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_wreath.py     # check_wreath.txt

`runs/RUNS.json` holds the hashes.
