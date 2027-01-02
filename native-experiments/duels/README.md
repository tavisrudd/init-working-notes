# Sampling from noisy comparisons

One of 64 candidates has strength 1, 8 or 64. Each other candidate
has strength one. A fresh uniform pair wins according to relative
strength. The goal is a *sample* proportional to all 64 strengths.
Selecting the most likely winner would answer a different question.

## Results on the 64 to 1 instance

| Rule | Paid calls per draw | Top share | ms per 256 draws |
|---|---:|---:|---:|
| All label updates | 3971.1 | 50.04% | 10.30 |
| Skip same-label pairs | 2020.7 | 50.74% | 7.59 |
| Race a tree against consensus | 7346.4 | 50.55% | 35.12 |
| Regularized fit, then sample | 2016 | 24.89% | 33.82 |

The target is 64/127 or 50.39%. Each law estimate uses 65536 independent
seeded runs. Timings use the first 256 seeds for each method, including
pair generation, local oracle simulation and setup. All result arrays
and queues use fixed storage. The cost of an actual paid call is external.
The tree method makes more calls at these sizes. Its asymptotic motivation
does not predict a win here.

## Controls and interpretation

The full chain follows Algorithm 1 of [Fotakis, Kalavasis and
Tzamos](https://arxiv.org/abs/2211.12868). Each loser takes the winner's
label until all agree. The skip rule in Chapter A37 draws the same kind
of pair but asks for a winner only when labels differ. Ideal mean calls
are 3969 and 2016. Neither rule requests the strengths.

The [uniform pair chapter](../../chapters/statistics-and-information/uniform-pair-sampling/chapter.tex)
gives the independent tree race. Draw event types with weights 756, 756
and 1. Ground arrows cost no query. Use FIFO queues, pop the cycle with
least member and keep all unused arrows between attempts. The sampler
returns the current label of the successful root or an earlier consensus.
A queue overflow aborts the entire experiment. The largest depth observed
was 462 of 1024. The ideal algorithm allows unlimited queue growth.

The approximate control spends 2016 random comparisons on a fresh
Bradley–Terry fit per draw. It adds one win and one loss against a unit
anchor per candidate, performs 32 simultaneous minorization steps and
samples from the fitted weights. The observed bias concerns this rule.
It does not establish a lower bound on fitted models. FKT Algorithm 3
requires separate training and is outside this comparison.

Run `python3 -B duels/summary.py` from the parent for all ratios, mean
call counts and standard errors, mean pairs, top share and target, Pearson
statistic for the full output histogram, the statistic divided by the
sample count, and peak queue depth. The empirical discrepancy includes
sampling noise. The theory, rather than a histogram, supplies exactness.
See the parent README for replay. Raw bins and sums are in result.csv.
