# Overlap testing at unknown load

Two streams share either 1/16 or 1/8 of their expected size. The load
per stream ranges from 2 to 1048576. The question is how well a small
array of paired registers distinguishes the cases without knowing the
load. The model and split construction come from [Rare Overlap
Sketches](https://github.com/tavisrudd/rare-overlap-sketches).

## Error at equal register budgets

Each cell is the largest observed percentage of mistakes across both
classes and six loads, with 4096 trials per condition. No errors observed
does not imply a zero error probability.

| Bits | Buckets | Binary profile | Geometric profile | Split profile | Split plug-in | Weighted ties |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1024 | 7.18 | 2.56 | 2.98 | 2.98 | 30.54 |
| 7 | 4096 | 0.20 | 0.02 | 0.02 | 0.02 | 17.21 |
| 8 | 1024 | 7.18 | 1.83 | 2.03 | 2.03 | 28.30 |
| 8 | 4096 | 0.20 | 0 | 0 | 0 | 14.84 |
| 8 | 16384 | 0 | 0 | 0 | 0 | 1.71 |

Geometric registers did well. The split layout's simple weighted rule
lost substantial accuracy at these sizes. The theorem bounds risk up to
unspecified constants. It gives no finite-sample ranking.
Run `python3 -B overlap/summary.py` from the parent for the full table.
The storage condition of the theorem requires at least 80 nonempty
states here. Six bits is exploratory. Four and five bits cannot fit
the 40 levels. State counts include empty. The experiment bounds the
alphabet by the bit budget and uses one byte per register in memory.

## Native costs

At eight bits and 16384 buckets, ingesting 4194304 prehashed index and
rank pairs took 2.77 ms for binary ranks, 6.18 ms for the split
arithmetic update and 42.17 ms for the same split ranks by table
lookup. The geometric lookup took 42.22 ms. This compares these
implementations only. Hashing is excluded. Clearing and a final sum
are included. Lookup and arithmetic must agree register by register.
Copying and merging 16 MiB of registers with byte maxima took 1.53 ms.

On 128 independent prepared split arrays of 1024 pairs, weighted ties
took 0.304 ms, profile likelihood 19.585 ms and plug-in likelihood
0.865 ms. Each includes its own load inference. At 65536 pairs these
times were 4.45, 48.28 and 14.39 ms. Each classifier has fixed
workspace and linear cost in the number of pairs at fixed alphabet.

## Reproduction and boundaries

Independent Poisson shared and private maxima use the same exponential
variates for all layouts. The loads are powers of two with exponents
1, 4, 8, 12, 16 and 20. Each mark has an upper tail. Binary halves
it at every level. Geometric uses equally spaced log tails down to
2^-24 before clipping. Split uses 40 levels and divides each level
evenly into as many ordered subranks as fit. The weighted test splits
buckets into thirds for the median, load and score.

For unequal maxima the higher mark is private and the lower is from
the whole other stream. Equal marks use the exact joint tie probability.
The profiler searches the common load separately for each overlap
hypothesis by a log grid and 22 refinement steps. The cheaper rule
uses up to four Newton steps on the two marginal histograms together and
compares joint scores at that single estimate. Ties go to low overlap.
The oracle column uses the true load. A finite search is not an exact
optimization certificate. The tests compare probabilities to joint CDF
differences and sampled profiles to a dense grid.

All controls are direct implementations of the specified mark laws.
No upstream HLL or SetSketch package was timed. This Poisson experiment
is separate from the fixed-size simulator in the initial portfolio.
