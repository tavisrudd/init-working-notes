# False positives from balanced treatment redraws

With eight units, five responders and a uniformly random treatment arm
of size four, ten of the seventy possible assignments beat every
balanced redraw. The nominal 5% test rejects in 1/7 of assignments
under the null. Restricting the redraws changes the null distribution.

## Exact false-positive rates

Every row reports the largest rejection probability across all possible
numbers of binary responders. Ties count as at least as extreme. The
three rules use the absolute difference of response rates. The
corrected cutoff uses the better of the two general size bounds in
[the balanced redraw section](../../chapters/statistics-and-information/exact-randomisation-tests-and-designs/balanced-redraws.tex).

| Units | All assignments | Balanced | Corrected | Balanced cutoff for 5% |
|---:|---:|---:|---:|---:|
| 8 | 2.857% | 14.286% | 0% | No rejection |
| 24 | 3.913% | 6.865% | 1.373% | 0.003409 |
| 48 | 4.965% | 5.988% | 2.261% | 0.014673 |
| 80 | 4.817% | 5.676% | 2.299% | 0.018910 |
| 120 | 4.731% | 5.347% | 2.569% | 0.022918 |

Use the full randomization law when the data are available. The
correction is useful when only a balanced p-value survives. Its
universal guarantee can be conservative here. Cutoffs round down to
millionths. A negative sentinel means the inequalities do not certify
even rejection at zero. The implementation then never rejects.

## Counting and comparison

Hold responder identities fixed. With m responders and k treated
units the number of assignments treating x responders is
C(m,x) C(2k−m,k−x). For a balanced redraw retain k/2 of the treated
and take k/2 controls. The new responder count is the sum of two
independent hypergeometric counts conditional on the original split.
The fast method sums one arm against a cumulative table of the other.
The direct method multiplies all pairs of possible counts. Both return
exact integer numerators, with no random simulation. They use linear
and quadratic work per tail respectively after quadratic setup.

The timing comparison computes balanced tails for every pair of arm
counts, including common table construction. Each batch contains 128
grids through 24 units and eight thereafter. It compares two ways of
computing the same balanced p-value. It cannot justify using that
uncorrected p-value. The source stores fixed arrays on the stack and
uses 128-bit counts, with the domain restricted to multiples of four
from 4 to 120.

Use the parent replay and run `python3 -B randomization/summary.py`.
The Rust tests enumerate actual assignments through 16 units. The
Python check recomputes every reported row with arbitrary-size integers
and verifies the threshold inequalities using rational arithmetic.
