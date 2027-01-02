# Reversible softmax attention on a bounded key domain

Consider a scalar response, keys and queries in the unit ball, and
deletions that supply the old key and value. The summary rounds each
monomial contribution once and stores integer sums. Subtracting the
identical contribution erases a record. This implements the reversible
moments construction in [Editable Softmax Attention](https://github.com/tavisrudd/editable-softmax-attention).

## When the summary pays

Each measured workload starts empty, inserts 131072 two-dimensional
records, applies 50000 replacements (100000 edits) and answers a query
batch. Both arms reuse allocated storage. Target error is 0.000001.
The packed store receives a slot index for free on every replacement.

| Queries | Moments, ms | Packed tile, ms |
|---:|---:|---:|
| 128 | 26.21 | 6.82 |
| 512 | 27.18 | 27.01 |
| 1024 | 26.29 | 53.12 |

The crossover is around 512 queries on this trace. Timing ranges overlap
there. Packed storage is preferable for few queries. The integer state
uses 1256 bytes including the count. The packed store uses 786432 bytes.
Neither figure includes the external edit source, fixed coefficients,
temporary registers, vector metadata or allocator bookkeeping. A service
that has to remember the deleted items itself needs additional storage.

| Live records | Apply moments, ms | Apply packed, ms | 128 moment queries, ms | 128 tiled queries, ms |
|---:|---:|---:|---:|---:|
| 1024 | 11.46 | 0.065 | 0.0079 | 0.052 |
| 16384 | 13.37 | 0.085 | 0.0081 | 0.855 |
| 131072 | 26.74 | 0.253 | 0.0089 | 6.724 |

The long test takes 0.997 ms for 16384 moment queries at the largest size.
The direct control decodes 16-bit records once for a tile of 16 queries
and evaluates the degree-11 exponential polynomial. Native code uses
AVX-512 fused multiply-add instructions on the recorded host. Additional
controls use ordinary exponentials on packed or original records and a
random Fourier expansion with the same mutable byte budget rounded down.
Fourier parameters are reported separately. Only one random basis was
tested. The timing loop excludes trace generation and parameter setup.

## Accuracy and limits

Run the parent replay for both key dimensions, all three sizes and error
targets from 0.01 to 0.000001. The uniform-ball and skewed traces use
valid indexed deletions. Every integer array must equal a fresh rebuild
and return to zero after deleting the survivors. The 33 or 797 queries
cover the lattice of spacing 1/16 inside the unit ball. Against a direct
double-precision scan the largest observed error at the tightest target
was 2.38e-9 for moments and 4.02e-7 or less for the packed tile.
At 131072 uniform-ball records in two dimensions the Fourier error
reached 0.0245 on that grid. Invalid denominators are counted separately.

The analytic column uses the paper's real-arithmetic rounding and Taylor
bound. Here the chosen degree makes each scalar remainder at most
epsilon/(16e). Floating-point evaluation is checked empirically.
The trace capacity keeps all integer sums inside signed 64-bit range.
A larger capacity needs its own range check. The number of moments grows
combinatorially with dimension. These numbers cover only one and two
key coordinates. They cannot predict performance for wide model heads.
