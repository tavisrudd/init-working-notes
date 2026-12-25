# Enumerations and finite identities

`four_voters.py` lists all rules for one to four voters up to permutations of the voters and exchange of yes and no for single voters, and the monotone rules up to permutations. It computes the first seven moments of the chance of passage of each class modulo a prime. Different residues prove different laws. For four voters it joins classes whose laws are equal by the three identities proved in the chapter. The number of different vectors, 386, is a lower bound for the number of laws, and the number of sets after the joins, also 386, is an upper bound. The theorems on up to three and on four voters, the last sentence of the theorem on two monotone rules, the classes in the corollary on pairs of rules, and the table of fifteen laws use this program.

`five_voters.rs` does the same for five voters and gives the two bounds of the proposition on five voters. Its header explains why every class is met and why a collision of hash values can only lower the lower bound. Between the bounds nothing is decided.

`identities.py` checks finite identities in integers and fractions. The proposition on five voters uses item 4, two masks with equal moments up to order 7 and different moments of order 8. The powers and the three moments quoted in the introduction are printed by item 1. The other items are controls of statements that the chapter proves by hand, and of the remark on elliptic curves, which no proof uses.

A complete enumeration has no shorter certificate. For four voters the two bounds meet.

Commands, run in this directory:

- `python3 four_voters.py` (standard library, three seconds); the output must equal `four_voters.txt`
- `sh five_voters.sh` (a Rust compiler without packages, 20 threads, about ten to thirty seconds, 250 MB); the output must equal `five_voters.txt`
- `python3 identities.py` (standard library, about four seconds); the output must equal `identities.txt`

`runs/RUNS.json` holds the hashes.
