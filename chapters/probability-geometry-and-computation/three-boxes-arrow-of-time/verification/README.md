# Exact flows that hide the arrow of time from three boxes

`three_boxes.py` evaluates the constructions of the chapter for n = 4, 5, 6, 7 and 8. For each of them it checks in exact arithmetic that inflow and outflow agree at every state, lists all partitions of the states into three boxes, and encloses the share of the entropy production that each partition keeps. It prints an interval for the largest share. The upper end bounds the constant c(n) from above. The lower end exceeds 2/(n(n-2)), as the theorem demands of every flow. Two more lines evaluate the construction with small currents for n = 5 and 7, where the limit is 1/7 and 1/17.

Flows are finite sums of rational multiples of powers of 2, so the sums are exact. Logarithms are enclosed by rational numbers that are rounded outwards.

Run `python3 -B three_boxes.py` (Python standard library, a few seconds). The output must equal `three_boxes.txt`. With `--check three_boxes.txt` the program recomputes and compares. No proof in the chapter uses this computation.
