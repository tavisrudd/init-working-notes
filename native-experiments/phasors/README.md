# High moments of a planar random walk

Compute all moments through order K of the squared displacement for
independent uniform angles and fixed step lengths. One residue modulo
998244353 is returned per moment. This is an exact modular comparison,
without integer reconstruction. See [the recurrence paper](https://github.com/tavisrudd/phasor-recurrences)
for the symmetric power construction and the separate question of
minimal scalar recurrence width.

## At order 100000

| Lengths | Copies each | Rust, ms | Rust + FLINT, ms | Fastest FLINT control, ms |
|---|---:|---:|---:|---:|
| 1, 2 | 1 | 2.36 | 21.06 | 20.55 |
| 1, 2 | 2 | 3.99 | 20.92 | 34.08 |
| 1, 2 | 4 | 10.37 | 20.90 | 47.20 |
| 1, 2 | 8 | 37.02 | 21.81 | 61.09 |
| 1, 2 | 16 | 143.80 | 25.80 | 74.78 |
| 1, 2 | 50 | 1393.84 | 42.74 | 124.05 |
| 1, 2, 3 | 2 | 9.95 | 38.82 | 51.89 |
| 1, 2, 3 | 4 | 47.21 | 38.58 | 65.14 |

The best measured choice switches at eight copies for the two-length
grid and four for three lengths. The same choices won at 4096 and
16384. Choosing after timing is descriptive. Unseen cases require
their own validation. The pair-only scalar recurrence has a separate
prepared clock and is excluded from this setup-inclusive table.

## Algorithms

Write y for the series with coefficient 1/(k!)² and z for its Euler
derivative. The Euler derivative of z is t times y. Each length l
replaces t by l²t. The normalized moment series is the product of
the factors. The Rust state counts the number of z factors in each
length group. Visiting indices in descending order keeps the current
and previous coefficients in a single array. For r copies of each of
g lengths the state has (r+1)^g entries. Each order visits all entries.
The output and precomputed inverse table take additional linear space.

The hybrid computes one r-th power by the recurrence in r+1 states.
Rescale its coefficients for each length and multiply the resulting
series with FLINT. This uses equal multiplicities. The FLINT controls
use separate truncated powers, a single logarithm followed by scaling
and exponentiation, or the same reuse with a FLINT truncated power.
The last control is essential at large multiplicity. No recurrence
fitting or external tables are required.

## Evidence and replay

Use the parent replay for the Rust tests and prepared clocks. Direct
convolution checks small orders. The five-method comparison calls
FLINT 3.6.0 directly through the included C adapter on 64-bit Linux.
It checks every coefficient before timing. Twenty rotating rounds
include inverse tables, allocation, initialization, coefficient
generation, scaling, output checksum and disposal. The native compiler
was GCC 15.3.0 alongside Rust 1.100.0. The direct comparison requires
pkg-config metadata for FLINT, GMP and MPFR. Run here with those
already installed.

```sh
sha256sum -c compare.sha256
python3 -B summary.py
taskset -c 2 bash compare.sh > /tmp/phasor-local.csv
```

The first two commands validate the recorded comparison. The last
performs a fresh run with its own coefficient checks. The checksum
is a replay convenience. It is not used in place of elementwise equality.
