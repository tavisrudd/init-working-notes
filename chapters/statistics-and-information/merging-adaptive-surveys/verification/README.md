# Exact checks for "When Can Two Adaptive Surveys Be Merged?"

Python 3.10 or later, standard library, integer arithmetic.

| Program          | Output                  | Used for                                                                    |
|------------------|-------------------------|-----------------------------------------------------------------------------|
| `two_surveys.py` | `runs/two_surveys.txt`  | the lower bound 6 for three answers and three questions; the prices 1 to 31 |
| `three_facts.py` | `runs/three_facts.txt`  | the proposition on all sets of surveys about three facts                    |

Run `python3 -B two_surveys.py` and `python3 -B three_facts.py`. Each must print its output file, in under a minute.

With `--check` a program reads its output file and proves the claim from it.

- `two_surveys.py --check`: each line has two surveys, a signed law and a price. The check walks every type through both surveys, verifies the depths, the law and its negative mass, and a function on the records that proves that less is impossible. The lines for yes/no questions illustrate a theorem that is proved in the text, at the least depths. Only the last line, with three answers, is used in a proof.
- `three_facts.py --check`: each line has a set of records. The check rebuilds the list of all sets that have to be considered. For each set it carries out reductions to disjoint records, or verifies a signed law and an integer combination of records that is nonnegative and has a negative integral. The header of the program explains why the list is complete.

`runs/RUNS.json` has the hashes of the programs and outputs.
