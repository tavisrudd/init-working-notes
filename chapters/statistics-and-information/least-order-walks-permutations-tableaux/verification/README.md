# Orders and degrees of recurrences

`orders.py` searches for recurrences with polynomial coefficients by exact linear algebra modulo the prime 2013265921. The sequences are moments of random walks, counts of permutations and tableaux, trace moments of the compact classical groups, closed lattice walks, twisted sums of powers of binomial coefficients, and constant terms of powers of Laurent polynomials. It needs Python 3.14 and numpy.

Run

    uv run --no-project --python 3.14 --with numpy==2.5.5 python orders.py

It takes a few seconds. The output must equal `orders.txt`.

- The first part compares the generating functions for permutations, tableaux and traces with counts of paths in Young's lattice and in a Weyl chamber, for small n.
- That there is no recurrence below the stated order, with coefficients up to the stated degree and valid for all n from 15 on, is proved by this computation: such a recurrence would give a nonzero solution modulo the prime.
- The least degree at the stated order is evidence only: the script finds a solution modulo the prime on a range with 40 more equations than unknowns.

The script supports the table of computed recurrences. No proof in the chapter uses it.
