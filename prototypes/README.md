# Algorithms from the Working Notes

## Native measurements and live experiments, 2027-01-01

The [experiment directory](index.html) includes a [scaling explorer](scaling.html) and a [Bayesian A/B calculator](split-test.html) alongside thirteen recorded studies
and four live experiments. Eleven recorded studies have their own
[native replay instructions](../native-experiments/README.md). The rest
of this guide covers the four live examples, the fixed-load sketch and
the backup-channel comparison.

In the shared harness the same standalone Rust functions compile as
native code and as WebAssembly.
The experiments illustrate the indicated results. Native clocks include
synthetic input generation. The two calibration controls compute identical
decisions by sorting. They do not change the statistical guarantee.
The matching comparison changes the rule, and the duel comparison changes
the number of queries. Compare their values or calls as well as time.

### Reproduce

Run in this directory on Linux with Python 3.11 or newer and Rust 1.100.0
through rustup, including its wasm32-unknown-unknown standard library.

```sh
python3 -B replay.py
taskset -c 2 python3 -B replay.py --record /tmp/working-notes-run
```

The first command checks hashes and lengths, recompiles the WebAssembly
module byte for byte, runs unit tests and recomputes the native answers.
The second collects new timings on logical CPU 2 in a separate directory.
Choose an available logical CPU on your machine. The Rust flags are in
replay.py. No packages beyond the standard libraries are needed.
Run `python3 -m http.server 8000` in the parent directory and open
`http://localhost:8000/prototypes/` to run the browser examples.

### Read the data

[Native measurements](native.json) record the host and toolchain. Each
input tuple is a task number, two task parameters and a percentage
where applicable. Each entry in elapsed_ns is the time in nanoseconds
for a batch of calls to each of two implementations, in display order.
There is one warm-up per implementation. The order alternates over
eight rounds. Divide by calls before comparing medians. All rounds reuse
the same seed. Their spread is timing noise, not sampling uncertainty.
The output is four little-endian unsigned 64-bit words built in memory.
Compilation, process launch, parsing, text formatting and verification
are outside the clock. These are implementations of the specified
baselines on one processor, with no comparison to an entire software
package. The two order-statistic methods use Rust's standard library.

- **0. Score selection, A57.** Parameters are the number of scores k,
  calibration size m and allowed miss percentage. Each score is the
  top 16 bits of a SplitMix64 draw, with the seed in calibration.rs.
  The descending rank is the larger of the harmonic and race-bound
  ranks. The latter uses log(k) at most 0.693148 times log2(k) for
  powers of two. Squaring the nonnegative difference gives an integer
  test. The output is descending rank, cutoff, one-based winning column
  and harmonic rank. Zero rank means no finite threshold. The clock
  compares selection with sorting, including drawing each column once.
- **1. CV+, A56.** Parameters are fold count, sample size and miss
  percentage. Synthetic outcomes are the top 14 bits of SplitMix64.
  Folds are assigned cyclically. Each training fit is the mean outside
  the fold. With training size d, the returned fields are rank,
  (lower + 65536)d, (upper + 65536)d and d. A zero rank returns
  four zeros for the whole line. The two endpoint selections are
  checked against sorting.
- **2. Random matching, B14.** Graph index 0 to 3, number of draws,
  zero. Output is total matched weight, padded with zeros. The methods
  share exponential draws. The tests check empirical means against
  exact edge probabilities on four degree-at-most-two graphs.
  Higher degrees require the full tournament rule. Floating-point
  logarithms can differ across platforms. The earlier edge wins a tie.
- **3. Duels, A37.** Candidates, trials, zero. Candidate zero has
  weight four and the others weight one. Output is total pairs drawn,
  duels queried, wins of label zero and a reserved zero. The same pairs
  and same per-draw coins drive both arms. Skipping equal labels must
  preserve the output. The checks compare both the coupled results and
  the independent formulas for ideal randomness.

Pseudorandom inputs are illustrative. These checks establish agreement
on the recorded fixtures and do not prove coverage, efficiency or
sampling guarantees in other settings. See [the sources and their byte
counts](hashes.json). The source, tests, inputs, toolchain and clock
are the trusted boundary. Wall times vary on replay.

### Native studies

- **4. Known-load overlap.** In the [fixed-size example](https://github.com/tavisrudd/rare-overlap-sketches)
  each set holds 4096 times the bucket count. Inputs give buckets,
  reciprocal intersection fraction and bit cutoff. Both simulators
  count buckets with no union hit above the cutoff. Direct coin flips
  and geometric waiting times have the same ideal distribution.
  The latter shortcut requires simulated data. It cannot accelerate
  ingestion of arbitrary keys. Only the threshold indicator is kept.
  Run `taskset -c 2 python3 -B replay.py --sweep` for the full error
  sweep. Each overlap.jsonl row gives buckets, reciprocal fraction,
  trials, classification errors, summed empty counts and the sum of
  their squares. At 131072 buckets neither group made an error in 8192
  trials. This observation gives no guarantee of zero error.
- **5. Backup channels.** The [three-channel example](https://github.com/tavisrudd/tropical-missing-information)
  asks which channels to buy for a target information gap. Inputs
  specify the initial reciprocal scale, target divisor and batch size.
  The direct rule solves two survival inequalities. The reference
  checks the original gap on a small grid of corner candidates. For
  65536 mixed decisions the medians were 0.265 and 10.185 ms. This
  comparison covers the example with its fixed prices and failure
  model. It is not a benchmark against general optimization packages.

### Rebuild the presentation

Run `python3 -B pages.py` and then `python3 -B native_pages.py` with
markdown-it-py 4.3.0 installed. Append `--check` to either command to
verify the corresponding pages without writing. Native measurement
replay does not require the presentation dependency.

## Scaling explorer

The [data](measurements/scaling.json) consist of a family index followed
by 87 recorded grids. Each point gives the input size, central value and
range where available. The explorer computes the best eligible comparison
at each size. Adaptive panels compare dispatch with the better fixed
choice. The supplied observations let readers check the ratios and fits.
They are a snapshot. The package does not rerun the 27 workloads.

## Sequential comparison

Section 05 of the calculator compares binding two-look rules for two
independent Bernoulli arms. The fixed rule uses uniform priors and a 95%
posterior threshold for exceeding a one-point absolute difference after
5,000 observations per arm. At interim, stop without launching below
the lower cutoff and launch at or above the upper cutoff. Continue
otherwise, then launch at or above the final cutoff. For the score and
signed likelihood root, transform the listed thresholds by the standard
normal quantile. The constrained MLE fits rates p and p + 0.01.
See [group sequential risk differences](https://merck.github.io/gsDesign2/articles/story_risk_difference.html)
for the score method. All three implementations are local.

The first seven baselines are 2%, 5%, 10%, 15%, 20%, 35% and 50%.
Selection minimizes mean visitors per arm across these rates and two
lifts (zero and three points). The initial search checks 2,112 schedules,
the expanded search 45,696 per family including that first grid, with
interim sizes 2,000, 2,500 and 3,000. The pooled screen also requires
passing 19 further baselines. Each pooled winner missed a constraint on
one of 25 new midpoints. The refit requires all 51 rates. Its reported
51-rate mean weights them equally. No design has a uniform guarantee.
The [full results](measurements/control-check.csv) include smaller lifts
outside the power requirements and a separate stress grid.

Rebuild using Rust 1.100.0 with the wasm32-unknown-unknown target and
uv with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 available offline.

```sh
cd measurements
rustc +1.100.0 --edition 2021 --crate-type cdylib -O -Dwarnings --target wasm32-unknown-unknown -Cpanic=abort -Cstrip=symbols lib.rs -o calculator.wasm
./control-run
cmp control-fit.csv ~/.cache/working-notes/sequential/control-fit.csv
cmp control-check.csv ~/.cache/working-notes/sequential/control-check.csv
cd ..
python3 -B pages.py --check
```

The search uses Fourier convolution. A direct binomial replay checks
the winning schedules. Floating point results may differ in the final
digits across systems. Sections 03 and 04 use separate recorded simulation
and design tables. Only the calculator recomputes posterior probabilities
from the counts entered by the reader.

### Refined schedules and decision timings

The 51-rate screen also admits a finer search over 28,413 schedules per
method at 3,000 per arm. The two finalists were checked on 48 further
baselines. Means use equal weights at no lift and a three-point lift.
The [results](measurements/fine.csv) include both early stop probabilities.
The coarse schedules in the selector remain available for comparison.

After running control-run above, reproduce the finer search and independent
no-launch tail check in measurements with the same Python environment.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for script in fine.py tail-check.py; do
  uv run --offline --no-project --python 3.12 --with numpy==2.2.6 --with scipy==1.15.3 python -B "$script"
done
cmp fine.csv ~/.cache/working-notes/sequential/fine.csv
./timing-run
```

The timing runner writes a new timing.csv in the same cache on CPU 4.
The site uses the recorded [eight rounds](measurements/timing.csv).
Both rules classify the same 1,024 pairs per size. Lookup uses 512
batches. Table construction writes to caller-provided storage.
