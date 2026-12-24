# Exact checks of small cases

`check_thresholds.py` works in integers and rational numbers.

- Part A checks the equation at the vertex of degree 3 for the diagrams E6, E7 and E8, by division by a cyclotomic polynomial. The proof on Dynkin diagrams uses it. The division is its own certificate.
- Part B counts the matchings of the triangle, the hexagon, the path with three edges and K_4, and gives the value -2/27 of the introduction.
- Part C pushes the product of signed sources forward to the outcomes, on K_4 and on the 3-cube, which covers it, at density 1/8. The law is the forced one and is nonnegative. At density 1/8 + 1/50 a finite tree already has a negative probability.
- Part D lists all choices in the construction from sources on the triangle and on K_4.

No proof uses parts B, C and D.

Command, less than a second: `python3 check_thresholds.py` (standard library). The output must equal `check_thresholds.txt`. `runs/RUNS.json` holds the hashes.
