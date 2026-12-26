# Certificates and verification scripts

These statements of the chapter use a computation; no other result does.

| Statement                                             | Bound                                          | Files                                                  |
|-------------------------------------------------------|------------------------------------------------|--------------------------------------------------------|
| four boxes for five states, lower bound               | Λ(5,4) ≥ 7/20                                  | `cert-5-4.json.xz`                                     |
| five boxes for six states, lower bound                | Λ(6,5) ≥ 4/9                                   | `cert-6-5.json.xz`                                     |
| four boxes for six states                             | Λ(6,4) ≥ 2/9, Λ(6,4) ≤ 13/57, c(6,4) ≤ 8/35    | `cert-6-4.json.xz`, `witnesses.json`                   |
| other values                                          | c(7,6) ≤ 41/79, c(8,7) ≤ 27/47                 | `witnesses.json`                                       |
| three boxes for five states (proved by hand; a test)  | Λ(5,3) ≥ 2/15                                  | `cert-5-3.json.xz`                                     |
| quadratic-residue witnesses (n = 24, 264, 480, 5304)  | δ_n ≤ 16/(p(p+1)(3p−5)), up to 1.897935·n^{−3/2} | `verify_one_merger.py`, `verify_one_merger_second.py` |
| one-dimensional half S_α (numerical remark)           | f(S_{1/3}) = 0.259889 at m = 601               | `verify_one_merger.py`                                 |

`witnesses.json` also has the chains for (5,3), (5,4), (6,5) and (9,8), whose upper bounds are proved by hand in the text or known.

## Check

Python 3.10 or later, standard library, exact integers and fractions. All five commands are deterministic, single-threaded, and take a few seconds together.

    python3 -B share_cert.py check cert-5-3.json.xz cert-5-4.json.xz cert-6-4.json.xz cert-6-5.json.xz
    python3 -B second_check.py cert-5-3.json.xz cert-5-4.json.xz cert-6-4.json.xz cert-6-5.json.xz
    python3 -B second_check.py witnesses witnesses.json
    python3 -B verify_one_merger.py
    python3 -B verify_one_merger_second.py

The outputs must equal `share_cert.txt`, `second_check.txt`, `witnesses.txt`, `verify_one_merger.txt`, and `verify_one_merger_second.txt`. The last two scripts also support `--check` to verify byte-for-byte reproduction directly.

## What is checked

*Lower bounds.* For each orientation of the complete graph, up to isomorphism, a certificate has a tree. An inner node takes two boxes and asks which edge between them has the least value; it has one branch for each edge. At a leaf there are nonnegative integer weights on the partitions and multipliers for the inequalities that hold there. They show that the weighted mean of the kept values is at least the bound times the sum of all values. `share_cert.py` visits all orientations and tests that each is isomorphic to a listed one. `second_check.py` shares no code with it: it adds up the sizes of the orbits of the listed orientations, which must give all of them, and forms the remaining polynomial at each leaf. Both test that the multipliers are nonnegative integers and that the indices are in range.

*Upper bounds (small states).* `second_check.py witnesses` tests each list of blocks against the definition of a scale structure, lists all partitions and computes the largest kept share.

*Symplectic half-graphs and quadratic-residue witnesses.* `verify_one_merger.py` checks finite instances of the symplectic half-graph identities (`p = 5, 7, 11, 13`), the topograph quotient structure and repaired local floor inequality (`p = 3, 5, 7, 11, 13`), the critical binary Galton–Watson recursion and exact balancing/Step-4 inequalities, the full `n`-vertex `X_QR` graphs for `p = 7, 23, 31, 103` (including direct all-pairs `K*` recomputation at `p = 7, 23`), the exact orbit-quotient sweep for all primes `p ≡ 3 (mod 4)` below `3000`, and the numerical interior orbit-graph matching for `S_{1/3}` and `S_{1/2}` at `m = 151, 251, 401, 601`. `verify_one_merger_second.py` shares no code with it: it builds `G_{X_QR}` directly from `ad − bc ≡ 1 (mod p)`, checks (P1), (P2), exact uniform weighted degree `W`, value-0 connectivity (BFS for `p ≤ 31`, minimum degree for `p = 103`), exact fraction bounds, direct all-pairs `K*` evaluation for `p = 7, 23`, and independent 60-digit `Decimal` evaluations of `(√6 + √2)/2`, `4√2/3`, and all witness ceiling bounds.

What the programs do not prove: that Λ(n,k) bounds c(n,k) from below, that scale structures are limits of chains, or the asymptotic theorems proved analytically in the text.

## How the certificates were made

`share_cert.py make N K P/Q FILE` branches and solves linear programs in floating point (numpy, scipy) and rounds the dual solutions to integers. The check does not trust this step. The certificate for (6,4) was made with

    uv run --with numpy --with scipy python3 share_cert.py make 6 4 2/9 cert-6-4.json.xz

Hashes of the earlier programs, certificates and outputs are in `runs/RUNS.json` (unchanged from `v0.95.0`). SHA-256 hashes of the added symplectic-half verification files:

- `verify_one_merger.py`: `45db913e2651ca1b9e12a9d08aae3343412014bc3057ec7b0ee387d1dbf2d28a`
- `verify_one_merger.txt`: `1294dfea15f06db71b0e16e4a3943e829dbd2a6459ba0b73837c17ea8daaeb4c`
- `verify_one_merger_second.py`: `ebe9482e4fcbbd3862d5bbf4e0ae803db2ce70e38dc1c6b913a92e907fe55429`
- `verify_one_merger_second.txt`: `211e8d99bb34755a516e6f445eb0ea7130dd7cab8fdaa795a68d1249673f8622`
