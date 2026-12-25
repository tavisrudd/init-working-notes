# Enumerations and finite identities

`four_voters.py` lists all rules for one to four voters up to permutations of the voters and exchange of yes and no for single voters, and the monotone rules up to permutations. It computes the first seven moments of the chance of passage of each class modulo a prime. Different residues prove different laws. For four voters it joins classes whose laws are equal by the three identities proved in the chapter. The number of different vectors, 386, is a lower bound for the number of laws, and the number of sets after the joins, also 386, is an upper bound. The theorems on up to three and on four voters, the last sentence of the theorem on two monotone rules, the classes in the corollary on pairs of rules, and the table of fifteen laws use this program.

`five_voters.rs` does the same for five voters and gives the two bounds of the proposition on five voters. Its header explains why every class is met and why a collision of hash values can only lower the lower bound. Between the bounds nothing is decided. `joins.rs` and `beta_five.rs` below improve the upper bound and treat other laws of the probabilities.

`identities.py` checks finite identities in integers and fractions. The proposition on five voters uses item 4, two masks with equal moments up to order 7 and different moments of order 8. The powers and the three moments quoted in the introduction are printed by item 1. The other items are controls of statements that the chapter proves by hand, and of the remark on elliptic curves, which no proof uses.

The remaining programs belong to the proposition on symmetric Beta voters and to the corollary on the second hidden swap. a is the parameter of the law Beta(a,a) of each voter.

`loop_sets.py` lists the essential pointing graphs for four or five voters, and for each set of closed loops the votes that produce it in the graph and in the reversed graph. Its last line describes the second hidden swap in the same form. `joins.rs` reads this list and joins classes of rules with equal laws. It uses no moments and no arithmetic modulo a prime. It proves the upper bounds: 390 and 1217700 for every a > 0, and with the two further coincidences for uniform voters 386 and 1217624. The three joins of the second hidden swap for five voters are made after all joins by reversal, so no chain of reversals makes them.

`beta_five.rs` proves the lower bound 1217683 for five voters at a = 2, by moments modulo a prime. The moments are rational functions of a, so the bound holds for all but finitely many a.

`beta_four.py` computes the moments of orders 2 to 5 for four voters as polynomials in a with integer coefficients, and all positive a at which these moments fail to separate two sets of joined classes. This gives the lower bound 390 for every a > 0 other than 1/2 and 1.

`monotone_five.py` finds the 210 classes of monotone rules for five voters and 207 different vectors of moments modulo a prime for uniform voters. It checks that the classes with equal residues are the three pairs that the chapter joins.

`reversal_identities.py` holds controls in fractions: the splitting lemma, the round table, the hidden swap as a time reversal, the pair of rules with symmetric chances, and the second hidden swap. It also prints the powers of the voters under that pair. The text proves these statements.

A complete enumeration has no shorter certificate. For four voters, and for monotone rules for five voters, the two bounds meet. Different residues prove different laws; equal residues are used for nothing.

Commands, run in this directory:

- `python3 four_voters.py` (standard library, three seconds); the output must equal `four_voters.txt`
- `sh five_voters.sh` (a Rust compiler without packages, 20 threads, about ten to thirty seconds, 250 MB); the output must equal `five_voters.txt`
- `python3 identities.py` (standard library, about four seconds); the output must equal `identities.txt`
- `sh joins.sh` (a Rust compiler without packages and `python3`, 20 threads, about ten seconds); the output must equal `joins.txt`
- `sh beta_five.sh` (a Rust compiler without packages, 20 threads, about twenty seconds, 250 MB); the output must equal `beta_five.txt`
- `uv run --no-project --with numpy==2.5.5 --with sympy==1.14.0 python beta_four.py` (about ten seconds); the output must equal `beta_four.txt`
- `python3 monotone_five.py` (standard library, a few seconds); the output must equal `monotone_five.txt`
- `python3 reversal_identities.py` (standard library, about a second); the output must equal `reversal_identities.txt`

`runs/RUNS.json` holds the hashes.
