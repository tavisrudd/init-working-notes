# Exact checks for the open asymmetric exclusion process

`check_claims.py` works in exact arithmetic with the Python standard library only. Stationary laws are computed from the balance equations of the Markov chain, not from the matrix formula.

One statement of the text rests on it:

- Check 4: the polynomial t^6 + 36t^5 + 225t^4 + 400t^3 in the example on the two-row law with ten sites, q = 0 and both boundary rates 1. The program counts the two-row configurations with the stated entries fixed. It also confirms the numbers of configurations for three and four sites, and that the first row has the stationary law.

The other checks test statements that are proved in the text, and no proof uses them:

- Check 1: the sign law for two, three and four sites at a list of rational rates, in all contexts in which each other site is a hole, a particle, or summed over with field 1, 1/7 or 9. Also the formula for the explicit pattern and the formula for the current.
- Check 2: negative association for three sites at five choices of the rates, for all pairs of nontrivial increasing events on complementary sets of sites, without fields and with one choice of fields.
- Check 3: the positive quotient for q = 0 and two to five sites, with a pattern or field 1 at each other site.
- Check 5: the example with four boundary rates.

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `all checks passed`.

    python3 -B check_claims.py     # check_claims.txt

`runs/RUNS.json` holds the hashes.
