# Exact certificates for "How Many Extra Patients Explain the Data?"

Python 3.10 or later, standard library, integer arithmetic. Run `python3 -B extra_patients.py`. It must print `extra_patients.txt`, in seconds.

M is the least size of a population that contains the data of every arm, N the least negative mass. For each data set the program

- builds a list of types with nonnegative masses of total M and checks that its image in every arm is at least the data;
- checks weights on the points that prove that no smaller population contains the data;
- for at most three arms, builds a signed list of types with exactly the data and negative mass M - 1. The same weights prove that less is impossible.

A line is printed only if the two sides agree. The cases are

- the table, the population and the ten negative people of the introduction;
- the example with three arms;
- the data with one arm for each function from treatments to two outcomes, for two, three and four treatments, with a signed list and weights for N;
- the formula for two treatments and two outcomes, on all data with up to four arms and shares that are multiples of 1/2 or 1/3, up to three arms and multiples of 1/4, and on random data (seed 1) with four to six arms. The order of the arms does not matter, so each set of laws is taken once.

The last three columns count the data for which Pearl's sums, Bonet's sums or the last sum alone reach the maximum.

No proof of the chapter uses the program. `runs/RUNS.json` has the hashes; the check there runs the program and compares its output.
