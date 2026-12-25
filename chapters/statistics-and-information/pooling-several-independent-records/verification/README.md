# Two independent records and a question with three answers

One result of the chapter, the proposition on the third largest probability, uses a computation. Nothing else rests on one.

| File                                             | Content                                                                                            |
|--------------------------------------------------|----------------------------------------------------------------------------------------------------|
| `third_value.py`                                 | checks the certificate: an upper bound by dual tables, a lower bound by balanced families          |
| `third_value_cert.json`                          | the dual tables, and ten balanced families with their weights, in fractions                        |
| `rays_3x3x3.txt`                                 | the 561 extreme rays of the cone of balanced families of 3 x 3 tables, printed by lrs (lrslib 7.3) |
| `rays.py`                                        | finds all extreme rays by an exact double description, and compares them with the list             |
| `small_cases.py`                                 | exact checks of two cases that the text proves by hand                                             |
| `third_value.txt`, `rays.txt`, `small_cases.txt` | expected outputs                                                                                   |
| `runs/RUNS.json`                                 | hashes of the programs, the inputs and the outputs                                                 |

Python 3.10 or later, standard library, less than a second each:

    python3 -B third_value.py --check third_value_cert.json
    python3 -B rays.py rays_3x3x3.txt
    python3 -B small_cases.py

The outputs must equal `third_value.txt`, `rays.txt` and `small_cases.txt`.

The upper bound needs the list of rays to be complete. `rays.py` establishes this without the output of lrs: it computes the rays by another method, in integers. Tables and weights are exact fractions. In `third_value.py` the logarithms are computed to 50 digits, and the least slack is above 10^-6. In `small_cases.py` they have rational bounds.

The certificate was found with floating-point linear programming (numpy, scipy) and rounded to fractions. The check does not trust this step.
