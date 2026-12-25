# Exact checks for hidden blankets

`check_claims.py` works with integers, fractions and arithmetic modulo 2, with the Python standard library only.

Statements of the text that rest on it:

- Check 1: the quadratic form in the example of a system whose upper bound is not attained, and the sign of its discriminant.
- Check 2: in three variables, the identity between the restriction determinant and the cubic form, as an identity of polynomials in nine variables; the entries of S and the axis of 2K; and the sign of the discriminant for three integer systems.
- Check 4: the finite list of integer inequalities for p + q + r ≤ 12. No shape below the harmonic mean passes for a sum of at most 11, and exactly (7, 2, 3) passes for 12.
- Check 5: the numbers N(1,1), N(2,2) and N(3,3), as coefficients of the polynomial in the theorem.
- Check 6: a monomial for each of the shapes (3,3,4), (3,4,4) and (4,4,5) in the expansion modulo 2.

Checks 3 and 7 test results that are proved in the text, and no proof uses them: the example of the introduction in its new coordinates, and the splitting (7, 2, 3) written out for one integer system in 12 variables (fixed seed).

Run from this directory. It takes about a second, and the output must equal the stored file and end with `all checks passed`.

    python3 -B check_claims.py     # check_claims.txt

`runs/RUNS.json` holds the hashes.
