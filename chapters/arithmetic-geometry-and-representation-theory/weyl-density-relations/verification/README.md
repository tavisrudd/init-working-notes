# Exact evaluation ranks

Run in a fresh copy of this directory with Rust (tested with rustc 1.100.0).

    sha256sum -c SHA256SUMS
    rustc -O bc_rank_cert.rs -o rank
    ./rank --check > actual.txt && diff -u expected.txt actual.txt

All inputs are in the source. For each prime 1000000007 and 1000000009 the
seed 0x9E3779B97F4A7C15 starts a stream of 21-coordinate points, with first
coordinate 1. For each subsequent coordinate update the unsigned 64-bit state
by multiplication by 6364136223846793005 and addition of 1442695040888963407
modulo 2^64. Shift right by 16, reduce modulo p−1 and add one to obtain the
coordinate, retaining the unshifted state. For each degree 1 through 10 the
program takes the first M+5 points for M spanning monomials and also ranks
the formal coefficient rows. A separate check uses M+3 points for the indicated
reduced subfamilies. All residue products fit in 64 bits.

The two primes cross-check the same implementation. The check trusts the Rust
compiler, determinant evaluations, enumeration and row elimination. The rank
over either field gives a lower bound over the rationals. The chapter proves
the polynomial identities separately, which makes the bounds exact.
