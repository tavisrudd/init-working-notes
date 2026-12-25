# The chain of three elements and finite test spaces

`check_finite.py` checks the finite form of the theorem on commuting functions, and the values of finite test spaces, in small cases. It is exact and uses the Python standard library only. No proof depends on it.

- All functions from the maps X → {0, 1, 2} to {0, 1, 2} that commute with the ten increasing maps are found by exhaustive search, for sets X with 0 to 4 points. A choice of one value fixes all values that follow from it.
- Every set of self-maps of {0, 1, 2} that is closed under composition and contains the ten increasing maps is listed. There is one with increasing maps only, two with monotone maps only, and six others. For each of them the functions that commute with it are compared with the families of subsets named in the proposition. The families are listed separately. The comparison is of the sets themselves, not only of their sizes.
- For test spaces with 1, 2, 3 and 4 points and all their self-maps the functions are counted on 0, 1, 2 and 3 points.

Run from this directory. It takes less than a second. The output must equal the stored file and end with `failures 0`.

    python3 -B check_finite.py     # check_finite.txt

`runs/RUNS.json` holds the hashes.
