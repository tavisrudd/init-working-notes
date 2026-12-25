# Exact checks for "What Experiments Tell about Individuals"

Two statements of the chapter rest on a computation: that 3^k - 1 types can be determined for k = 3, ..., 7 people (the program also checks k = 2, which is proved in the text), and that no compatible data of three people have a price above 5/2. All arithmetic is exact, and no packages are needed.

| Command                         | Output                     | Time      | Needs                          |
|---------------------------------|----------------------------|-----------|--------------------------------|
| `python3 -B determined_sets.py` | `runs/determined_sets.txt` | 1 second  | Python 3.9 or later            |
| `sh three_people.sh`            | `runs/three_people.txt`    | 7 seconds | the same, and `rustc`          |

- `determined_sets.py` builds one integer function on the 4^k types for each k. It checks that the function is visible and nonnegative, that it has 3^k - 1 zeros, and that the laws of the zeros are linearly independent, by a rank modulo 3. These are the conditions of the lemma "Certificates".
- `three_people.sh` lists all vertices of the polytope of compatible families of three people with `extreme_rays.rs`, by the double description method in checked integers. It compares the list with `three_people.jsonl`, which has one vertex from each of 46 classes, a signed population for it, and a functional that proves that no smaller total mass is possible.
- `python3 -B three_people.py --check` tests the 46 certificates without `rustc`. They cover 53856 vertices, the number that Pironio, Bancal and Scarani published for this polytope. That there are no others is what the enumeration adds. It has no shorter certificate.

`runs/RUNS.json` has the hashes of programs, inputs and outputs.
