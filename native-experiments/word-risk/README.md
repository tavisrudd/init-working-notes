# Exact error probabilities for two hidden sources

An observation is a binary word. Two competing hidden Markov laws
are equally likely. Sum the smaller probability of each word and
divide by two for the optimal error. This is the finite-sample
quantity in [the hidden Markov testing chapter](../../chapters/statistics-and-information/hidden-markov-testing-exponents/chapter.tex).
The example computes finite risks directly. It does not estimate the
asymptotic exponent.

For source pair 2 the error first drops below 10% at **29 symbols**.
At lengths 28 and 29 the exact fractions in result.csv give 10.1824%
and 9.7745%. Longer words always allow the earlier decision by
ignoring the extra observations.

## Costs including construction

| Pair | 20 grouped / direct ms | 24 grouped / direct ms | 28 grouped / direct ms | 32 grouped ms |
|---|---:|---:|---:|---:|
| 0 | 0.244 / 0.252 | 1.44 / 16.00 | 8.36 / 255.01 | 50.17 |
| 1 | 0.332 / 0.249 | 2.20 / 15.97 | 14.70 / 255.72 | 107.93 |
| 2 | 0.419 / 0.249 | 3.33 / 15.97 | 25.60 / 254.52 | 209.40 |

The direct control enumerates the Cartesian product of prepared halves,
including their construction. It uses 64-bit arithmetic through 20 and
128-bit above that. Full binary recursion is a second small-size check.
At 20 the direct approach wins on two pairs. At 28 the grouped
algorithm wins by 9.9 to 30.5 times. At 32 it evaluates individual
pairs for 0.60%, 1.54% and 3.28% of the words. Log-linear fits from
20 through 32 give time factors per extra symbol of 1.56, 1.62 and
1.68. These are descriptive fits over four observations each.

## How groups preserve the exact sum

Each law has two states, uniform initial mass and two letter matrices
with denominator eight. A prefix supplies one row per law. A suffix
supplies one column per law. Their products give word probabilities
with the common factor 1/(2 times 8^n). All four coordinates are
nonnegative. Divide each four-vector by its coordinate sum for
comparison only. This scales both products by the same positive
factor. The three model pairs have positive masses on all words.

Store outward integer bounds on normalized coordinates in units of
2^-28. When the upper product of one law is below or equal to the
lower product of the other throughout a pair of groups, the same law
attains every minimum. Bilinearity lets the implementation multiply
the sums of the original vectors once. Otherwise it splits a group
or checks the remaining pairs individually. All decisions and
probability totals use integers. Only the comparison boxes are rounded.

The trees and scratch are built once per measured solve. The traversal
allocates nothing on the heap. The two halves require order 2^(n/2)
storage, up to rounding for odd lengths. The worst case still visits
order 2^n pairs. The implementation limits each half to 19 letters so
all component sums and products fit. The measured cases end at 34.

Run the parent replay and then `python3 -B word-risk/summary.py`.
Tests cover every split through 14, identical and swapped models,
and agreement with exhaustive enumeration through 28 in the benchmark.
At 24 and above the recorded run also checks an unequal split. The
larger cases reuse the grouping implementation in that check.
