# Small cases, stored rules and designs, and the refutations

## Checks that end in seconds

`python3 -B check_small_cases.py` (standard library, some seconds). The output must equal `check_small_cases.txt`. It checks, in exact arithmetic:

- the tables of the examples from the definition, for all subsets: the cyclic order of three points, a matching of the middle levels, rules from a Fano plane, rules from three small designs, and the two rules in `stored_rules.txt`: type (2,2) on nine points and type (1,5) on eleven points;
- that every set of five points lies in exactly one block of S(5,6,12), and that every set of six points lies in exactly four blocks of the 6-(14,7,4) design in `design_6_14_7_4.txt`;
- the numbers 2 and 60 of perfect matchings of the middle levels, how often each point is chosen, and the number 30 of Fano planes on seven points;
- the complete lists of integer sequences that pass, used in the two theorems on exact thresholds;
- the end of the sequence 1 + binom(i,2) for sample sizes 2 to 12, as a control of a theorem proved in the text;
- the polynomial for sample size 14, by a Sturm sequence in rational arithmetic and by a second method.

The formats of the two data files are in the header of the script.

## The refutations

Two theorems and one remark of the chapter are computer-assisted; the refutations are by a SAT solver (CaDiCaL), each with a proof checked by `drat-trim`. `refutations.txt` is the printed result of all runs: for each part the number of families, how many refutations had a proof that `drat-trim` accepted (`VERIFIED`), and the size of the proofs. `python3 -B check_refutations.py` adds up the parts and compares the numbers with those in the text. It reads the stored result and repeats no run.

The proofs themselves have about four gigabytes and are not stored. To make and check them again, with `TMPDIR` set to a directory with some hundred megabytes of space:

    nix shell nixpkgs#cadical nixpkgs#drat-trim nixpkgs#python3 nixpkgs#rustc nixpkgs#gcc --command ./run_refutations.sh colour
    ... ./run_refutations.sh lists
    ... ./run_refutations.sh four PART 4      (PART = 0, 1, 2, 3)
    ... ./run_refutations.sh two PART 16      (PART = 0, ..., 15)

Each command takes from seconds to some minutes on one core and overwrites its own work files. `refutations.txt` is the printed output of `lists`, `colour`, `four` for PART = 0 to 3 and `two` for PART = 0 to 15, joined in this order; of the double counts it keeps only the one for the last step. To see all steps, compile `families.rs` and run it with the arguments that `run_refutations.sh` prints after the word `families`.

- `families.rs` lists the block families up to permutations of the points, one block at a time, and checks the number of labelled families at each step by a double count.
- `refutations.py` writes the formulas, calls the solver and `drat-trim`. Its header describes the formulas. The case of four colours without a condition on the sets with five points is a control and is satisfiable.

The numbers of families before the condition on the smaller sets can also be counted with `genbg` from the package nauty:

    genbg -u -l -d4:4 -D9:4 -Z2 9 11 44:44        (15292)
    genbg -u -l -z -d4:3 -D11:3 7 11 33:33        (10579)

What has to be trusted is the lists of families, the program that writes the formulas, and `drat-trim`.

## The number of matchings for sample size 3

`python3 count_matchings.py 3` prints 2, 60 and 571576320 (standard library, minutes at most). No theorem uses these numbers.

`runs/RUNS.json` holds the hashes.
