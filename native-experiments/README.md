# Native algorithm experiments

Each directory has a standalone Rust experiment. Run from this directory
on Linux with Rust 1.100.0 installed via rustup and Python 3.11 or newer.
For example, use the following commands with an available CPU number.

```sh
taskset -c 6 python3 -B replay.py overlap
python3 -B replay.py overlap --verify
taskset -c 8 python3 -B replay.py duels --quick
```

The default verifies hashes, compiles and tests the experiment, reruns any
statistical sweep and compares the results byte for byte. It also reruns
the clocks, checking workload sizes, repeat counts and deterministic answers.
Use `--verify` for an inventory and timing summary without compiling,
`--quick` to omit the long sweep and `--record` in a separate copy to
replace the measurements. Temporary binaries stay outside the source tree.

Each manifest pins the compiler, flags, machine model, CPU affinity,
inputs, sources, byte counts and SHA-256 digests. Exact floating-point
replay may depend on the toolchain, instruction set and math library.
Times are raw wall-clock nanoseconds from Rust's monotonic clock. Each
method warms up once and runs at least eight times, rotating the first
method across rounds. The printed columns are case, method, work units,
minimum, median and maximum milliseconds per batch and a check value.
Use the per-study descriptions for setup, model assumptions and limits.
These are local measurements, with no claim about other machines or
other implementations. Replay checks can detect a changed result.
They cannot validate every possible input or accuracy guarantee.

## Check the suite

Run `python3 -B verify_all.py --verify` to check file digests, timing
structure and supplementary summaries. Run `taskset -c 2 python3 -B
verify_all.py` for all Rust tests, sweeps, exact checks and local clocks.
This takes several minutes. The script verifies the recorded external
comparison files. Rerunning the external solvers requires the per-study
instructions. The four live examples and two studies using their shared
harness have a [separate replay guide](../prototypes/README.md).

## Heap allocation audit

The separate, single-threaded allocations.rs executable counts requests
to Rust’s global allocator. It includes zeroed allocations and counts the
full new size of each reallocation. It records neither peak live bytes
nor stack use. Calls in external libraries that bypass this allocator
are outside its scope. A zero describes the indicated operation on that
fixture in this build. It says nothing about setup that precedes the
operation. A change of compiler or target may change the counts.

Run the following commands here. The allocation run is separate from
the clock measurements. A prepared operation expected to allocate
nothing fails immediately on a nonzero count.

```sh
sha256sum -c allocations.sha256
work=$(mktemp -d)
rustc +1.100.0 --edition 2021 -Ctarget-cpu=native -O allocations.rs -o "$work/audit"
"$work/audit" > "$work/observed.csv"
diff -u allocations.csv "$work/observed.csv"
```
