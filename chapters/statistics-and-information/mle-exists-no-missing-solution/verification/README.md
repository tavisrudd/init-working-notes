# Exact counts of complex solutions

`boundary.py` writes a Singular program that counts, with multiplicity, the complex solutions of the score equations for the examples in the remarks on special totals and on choice among three alternatives. It also checks the count formula on small separated designs and the example of one cell with five outcomes. Each count is made over the rational numbers and again modulo 32003.

Run `python3 boundary.py > boundary.sing`, then `Singular -q --no-warn boundary.sing`. The output must equal `boundary.txt`. Lines marked `sep` have generic totals, and lines marked `unit` have one game or trial for each pair. No proof in the chapter uses these numbers.
