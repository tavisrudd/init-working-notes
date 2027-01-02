# Least-cost links that survive failures

Each priced link joins two sites. Choose a minimum-cost set that stays
connected after any one or two link failures. This is the graphic
special case of [Surviving Multiple Losses](https://github.com/tavisrudd/surviving-multiple-losses).
The benchmark uses explicit graph cuts. The general subspace algorithm
in the paper has a different complexity bound.

## Decisions and costs

The native optimum matched a zero-gap HiGHS integer program on all
192 generated instances. Removing links from highest price downward
when feasible cost more in 77 cases. In 16 instances with 32 links and
one allowed failure, optimal costs summed to 3916 against 4208 for
reverse deletion. With two failures the totals were 7999 and 8341.

| Sites | Links | Losses | Exact ms | Exhaustive ms | SciPy MILP ms |
|---:|---:|---:|---:|---:|---:|
| 7 | 20 | 1 | 0.078 | 186.14 | 83.63 |
| 7 | 20 | 2 | 0.191 | 34.08 | 172.93 |
| 10 | 32 | 1 | 2.35 | — | 174.16 |
| 10 | 32 | 2 | 12.23 | — | 369.78 |

Each row covers 16 different instances. The native clocks include
generation, sorting, cut construction and solving. The SciPy clock
starts from the recorded edges and includes a fresh cut matrix and
a binary HiGHS solve with Python dispatch. Values are medians of three
batch sums for that control. For comparison, greedy took only 0.167 ms
per 16 in the last row. The search is an option when optimality matters.

## Exact checks and scale limits

Any partition must have at least one more crossing link than the failure
budget. Conversely disconnection after losses would exhibit a violating
cut. Search branches on a cheap link in a tight cut and commits all
remaining choices if a cut requires each. A lower bound sums the cheapest
outstanding requirements only for cuts with disjoint remaining links.

Synthetic instances start with two parallel copies of a ring and add
random links. Prices are integers from 1 to 100. All generated instances
are feasible. An infeasible example and comparisons against removing
links explicitly are in the tests. Every reported solution also undergoes
direct connectivity checks after every permitted failure set. Exhaustive
subset enumeration checks the price through 20 links. The Python program
fixes the other endpoint convention for cuts and independently checks
feasibility and price.

Explicit cuts are exponential in site count and branch search can be
exponential in link count. These tests end at ten sites and 32 links.
The Rust search allocates the graph and cut list before recursion and
uses fixed-size masks during recursion.

Run the parent replay for Rust. From here, use Python 3.12, NumPy
2.2.6 and SciPy 1.15.3 for the independent check.

```sh
sha256sum -c control.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 2 python3 -B control.py
```
