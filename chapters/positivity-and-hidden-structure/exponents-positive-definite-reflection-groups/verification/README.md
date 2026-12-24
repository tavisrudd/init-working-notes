# Restricted reflection arrangements of the exceptional groups

These programs compute the table of roots in the chapter and check what is read from it. All arithmetic is exact. Python uses the standard library only.

- `flats_weyl.py` computes, for E6, E7, E8, F4 and G2, the characteristic polynomials of the restrictions of the reflection arrangement to all flats, up to the group. It counts solutions of a linear equation on the extended Dynkin diagram. Each row of `flats_weyl.txt` gives the type of the parabolic subgroup, the dimension of the flat, the number of hyperplanes, the index of the parabolic subgroup in its normaliser, and the roots. Two summation identities are checked. Rows with equal type and number of hyperplanes are merged.
- `flats_h.py` does the same for H3 and H4. It enumerates all flats over the integers with the golden ratio adjoined. The fourth column is the number of flats of the row.
- `check_counts.py` is a second route for E6, E7, E8 and F4. It restricts to the flat of every proper subset of the simple roots and counts points over finite fields with `count_points.c`. The set of root lists must be equal to that of `flats_weyl.txt`. It needs a C compiler named `cc`.
- `check_sets.py` reads the two tables. It checks that the values of t with all polynomials nonnegative, the rule by parabolic subgroups and the tests by two characters give the same set. It also gives the coefficients for E6 at t = 8 and checks the two small examples of the introduction.

The proof of the main theorem uses the root lists for E6, E7, E8, F4, H3 and H4. The statement on E6 at t = 8 also uses the indices.

Run from this directory, in this order. Each takes less than ten seconds, and the outputs must be equal to the stored files.

    python3 flats_weyl.py     # flats_weyl.txt
    python3 flats_h.py        # flats_h.txt
    python3 check_sets.py     # check_sets.txt
    python3 check_counts.py   # check_counts.txt

`runs/RUNS.json` holds the hashes.
