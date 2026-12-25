# Exact checks for blankets of repulsive laws

`check_claims.py` works in exact rational arithmetic with the Python standard library only.

Two statements of the text rest on it:

- Check 1: the law on four bits in the example in Section 2 is negatively associated. The program lists all nontrivial increasing events, on all pairs of complementary sets of variables, and finds every covariance negative. Indicators of increasing events suffice, because every increasing function is a constant plus a combination of them with nonnegative coefficients. It also confirms the conditional independence, the nonzero covariance, and that the law is not repulsive.
- Check 2: the covariances of the first two variables for the 3 × 3 kernel in the remark on downward stability, without conditioning and for both values of the third variable, and the entry (1,2) of the inverse kernel.

The other checks test theorems that are proved in the text, and no proof uses them: the main theorem for all uniform laws on nonempty families of subsets of a 4-set, the spanning trees of K4, exclusion with reservoirs on three graphs with four sites, the covariances on a chain for N = 2, 3, 4, and the monotonicity for random determinantal laws on four points (fixed seed).

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `all checks passed`.

    python3 -B check_claims.py     # check_claims.txt

`runs/RUNS.json` holds the hashes.
