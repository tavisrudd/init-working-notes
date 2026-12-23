# Exact check of the roots and the examples

`roots_check.py` checks, with the standard library only and in rational arithmetic except for item 7:

1. each row of the table of roots: the number of roots, their sum (n+d)/2, the symmetry, and the bounds that give independent Beta factors; rows with parameters are tested for m up to 12;
2. the same after thirteen castling steps, and the roots 1, 1, 3/2, 3/2, 2, 2 of the example with three 2x2 matrices;
3. the moments of order 1, 2, 4, 6, 8, 10 and 12 of the three-tangle against the published values;
4. the volumes 2 pi^3, pi^5 and 3 pi^3 of the examples;
5. the squared second fundamental form computed from the roots: (n^2-1)/4 for the cubics in the table, 0 for quadrics, and the values 20, 24 and 16/3 of the examples;
6. the degrees of the subadjoint varieties: the Gamma product of the roots against the degree from Weyl's dimension formula, computed from the root system; for the product of a line and a quadric, against 2(l-1) for l below 60;
7. in floating point, the classical volumes of U(m), U(m)/O(m) and U(2m)/Sp(m), built from volumes of spheres, against the volume formula for m up to 8.

Run `python3 roots_check.py` in this directory. It takes less than a second, and the output must equal `runs/roots.txt`. `python3 roots_check.py --check` makes this comparison. `runs/RUNS.json` records the command and the SHA-256 of the program and the output.

The roots are typed from the table of Kimura (1982), Section 12, and for row 11 from Yano and Ozeki (1997). The program does not derive them. In row 7 it uses 8/3 where the table prints 8/5; with 8/5 the first test fails.

Not checked by a program: the volume and curvature formulas in general, the identification of the cones, the law of the real three-tangle, castling duality for general groups. They are proved in the chapter. No proof uses this program.
