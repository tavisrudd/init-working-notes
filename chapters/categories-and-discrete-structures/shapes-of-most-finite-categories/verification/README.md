# Small finite categories, counted exactly

`check_small_categories.py` tests the exact counts in the proofs of the chapter by complete enumeration. It uses the Python standard library only and has no input. No proof depends on it, and it says nothing about the limits: at these sizes most semigroups are not 3-nilpotent.

- All categories with d = 1, ..., 4 non-identity morphisms and k = 1, ..., 5 objects, up to isomorphism, split by the number s of non-identity morphisms outside the largest endomorphism monoid. For s = 0 there must be M(d+1), for s = 1 and d ≥ 3 there must be 0, 4 M(d) or 5 M(d) for k = 1, k = 2 or k ≥ 3. The connected ones with s = k-1 must number 2 r_k M(d-k+2), and those without isolated object the count in the chapter for the least s, whenever the largest monoid then has order at least 3 and, for the second count, d > 2j.
- The totals are compared with the tables A125697 and A125699 of the OEIS, and the numbers of Cauchy-complete categories with the table in the slides of Cruttwell and Leblanc.
- All semigroupoids with n = 1, ..., 4 arrows, no isolated vertex and s ≤ 1: S(n) for s = 0 and, for n ≥ 3, 4 S(n-1) for s = 1.
- The first lines print the shares and ratios that the chapter quotes for n ≤ 9. They come from the published tables, which are typed into the program, not from the enumeration.

Run from this directory. It takes about ten seconds, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_small_categories.py     # check_small_categories.txt

There is no separate certificate: the enumeration is itself the check, and the published tables are the independent comparison. `runs/RUNS.json` holds the hashes.
