# Exact certificates for "Extra and Negative Patients"

Python 3.9 or later, standard library, exact fractions. Run in this directory:

| Command                                      | Output                   | Time           |
|----------------------------------------------|--------------------------|----------------|
| `python3 -B extra_and_negative.py check`     | `extra_and_negative.txt` | about a second |

M is the least size of a population that contains the data of every arm, N the least negative mass of a signed population with exactly the data.

What rests on this program: the value N = 9/40 for the trial with six arms, the values M-1 = 1/4 and N = 23/88 for the trial with five arms, and the conclusions from the latter for three treatments and at least four outcomes. The other statements of the chapter have proofs that do not use it.

What is checked for these two trials:

- a population of size M, its images in all arms, and nonnegative weights on the points whose value is M and whose sum is at most 1 for every type. So M is the least size;
- a signed population with exactly the data and negative mass N, and weights whose value is 1 + N and whose sum lies between 0 and 1 for every type. So N is the least negative mass.

All outcome functions are tested. For each function the largest and the least sum of weights over the choices of treatments are computed arm by arm.

The program also tests, in small cases, the measures and weights that the proofs of the two theorems on the size of the difference use.

`certificates.json` holds the measures and weights. It was made with `python3 -B extra_and_negative.py build`, which needs numpy and scipy and solves linear programs in floating point. This search does not have to be trusted or repeated.

`runs/RUNS.json` holds the hashes.
