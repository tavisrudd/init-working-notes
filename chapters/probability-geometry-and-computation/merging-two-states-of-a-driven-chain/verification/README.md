# Certificates for five and six states

These statements of the chapter use a computation; no other result does.

| Statement                                             | Bound                                          | Files                                                  |
|-------------------------------------------------------|------------------------------------------------|--------------------------------------------------------|
| four boxes for five states, lower bound               | Λ(5,4) ≥ 7/20                                  | `cert-5-4.json.xz`                                     |
| five boxes for six states, lower bound                | Λ(6,5) ≥ 4/9                                   | `cert-6-5.json.xz`                                     |
| four boxes for six states                             | Λ(6,4) ≥ 2/9, Λ(6,4) ≤ 13/57, c(6,4) ≤ 8/35    | `cert-6-4.json.xz`, `witnesses.json`                   |
| other values                                          | c(7,6) ≤ 41/79, c(8,7) ≤ 27/47                 | `witnesses.json`                                       |
| three boxes for five states (proved by hand; a test)  | Λ(5,3) ≥ 2/15                                  | `cert-5-3.json.xz`                                     |

`witnesses.json` also has the chains for (5,3), (5,4), (6,5) and (9,8), whose upper bounds are proved by hand in the text or known.

## Check

Python 3.10 or later, standard library, exact integers and fractions. The three commands take a few seconds together.

    python3 -B share_cert.py check cert-5-3.json.xz cert-5-4.json.xz cert-6-4.json.xz cert-6-5.json.xz
    python3 -B second_check.py cert-5-3.json.xz cert-5-4.json.xz cert-6-4.json.xz cert-6-5.json.xz
    python3 -B second_check.py witnesses witnesses.json

The outputs must equal `share_cert.txt`, `second_check.txt` and `witnesses.txt`.

## What is checked

*Lower bounds.* For each orientation of the complete graph, up to isomorphism, a certificate has a tree. An inner node takes two boxes and asks which edge between them has the least value; it has one branch for each edge. At a leaf there are nonnegative integer weights on the partitions and multipliers for the inequalities that hold there. They show that the weighted mean of the kept values is at least the bound times the sum of all values. `share_cert.py` visits all orientations and tests that each is isomorphic to a listed one. `second_check.py` shares no code with it: it adds up the sizes of the orbits of the listed orientations, which must give all of them, and forms the remaining polynomial at each leaf. Both test that the multipliers are nonnegative integers and that the indices are in range.

*Upper bounds.* `second_check.py witnesses` tests each list of blocks against the definition of a scale structure, lists all partitions and computes the largest kept share.

What the programs do not prove: that Λ(n,k) bounds c(n,k) from below, and that scale structures are limits of chains. Both are theorems of the chapter.

## How the certificates were made

`share_cert.py make N K P/Q FILE` branches and solves linear programs in floating point (numpy, scipy) and rounds the dual solutions to integers. The check does not trust this step. The certificate for (6,4) was made with

    uv run --with numpy --with scipy python3 share_cert.py make 6 4 2/9 cert-6-4.json.xz

Hashes of the programs, certificates and outputs are in `runs/RUNS.json`.
