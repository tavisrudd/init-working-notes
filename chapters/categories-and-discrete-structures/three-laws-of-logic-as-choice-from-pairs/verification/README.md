# Choice for families of n-element sets: finite groups and small monoids

No proof of the chapter depends on these programs. Both use exact arithmetic and the Python standard library only, and each takes about a second.

- `check_groups.py` lists all subgroups of 16 groups of order at most 75 with exactly two prime divisors. It computes the numbers n up to 120 for which some subgroup acts on n points without a common fixed point, and compares them with the three sets of the theorem on groups with two primes and with the formula for the largest missing number. The groups cover each of the three cases. It also compares the three sets with each other for the pairs of primes up to 13. The first set is compared with the other two up to 3000. The second and third sets are told apart by their largest missing numbers.
- `check_monoids.py` goes through all multiplication tables with identity 0 on at most four elements, not up to isomorphism, and n = 2 to 5. Where the theorem on finite monoids says that choice fails, it constructs a covering, verifies it from the definition and verifies by exhaustion that it has no section. Where the theorem says that choice holds, it tries small coverings only: at most three elements in the monoid, and bases with at most 3 points for n = 2 or 2 points for n = 3. This part is a test and not a proof.

Run from this directory. The output must equal the stored file and end with `failures 0`.

    python3 -B check_groups.py      # check_groups.txt
    python3 -B check_monoids.py     # check_monoids.txt
