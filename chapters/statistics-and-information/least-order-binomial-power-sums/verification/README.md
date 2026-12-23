# Orders and degrees of recurrences

`orders.py` searches for recurrences with polynomial coefficients for the sums of powers of binomial coefficients, by exact linear algebra modulo the prime 2^61 - 1. The sequences are A_s for s from 1 to 8 and B_s for s from 2 to 7. It uses the Python standard library only.

Run `python3 orders.py`. The output must equal `orders.txt`.

- That there is no recurrence below the stated order, with coefficients of degree at most 30 and valid for all n from 12 on, is proved by this computation: a rational recurrence would give a nonzero solution modulo the prime.
- The least degree at the stated order is evidence only: the script finds a solution modulo the prime on a range with 40 more equations than unknowns.

The script supports the table of computed recurrences. No proof in the chapter uses it.
