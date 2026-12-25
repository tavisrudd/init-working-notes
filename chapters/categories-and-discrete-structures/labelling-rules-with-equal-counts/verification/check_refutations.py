#!/usr/bin/env python3
"""Reads refutations.txt, the printed result of run_refutations.sh, and compares its numbers with those in the text.
It repeats no run. Replay: python3 -B check_refutations.py ; the output must equal check_refutations.txt
"""
import ast
import re
from pathlib import Path

text = Path(__file__).with_name("refutations.txt").read_text()
for name, classes in (("4 9 11 1,-,-,7", 15292), ("4 9 11 1,2,4,7", 2505), ("3 7 11 -,-,7", 10579), ("3 7 11 2,4,7", 406)):
    assert re.search(re.escape(f"families {name}\nblocks 11 classes {classes} labelled ") + r"\d+ agree\n", text)
    print("families", name, classes)
cases = re.findall(r"colour (None|\[.*?\]) (\w+) \d+", text)
assert cases[0] == ("None", "SAT") and len(cases) == 6
assert cases[1:] == [(str(x), "VERIFIED") for x in ([0, 0, 5], [0, 1, 4], [0, 2, 3], [1, 1, 3], [1, 2, 2])]
print("four colours: the control is satisfiable, five cases refuted with checked proofs")
for points, k, parts, total in ((9, [1, 1, 2, 4, 7, 11], 4, 2505), (9, [1, 2, 4, 7, 11, 16, 22], 16, 406)):
    rows = re.findall(re.escape(f"points {points} k {k} part ") + r"(\d+) of (\d+) families (\d+) (\{.*?\})", text)
    assert sorted(int(r[0]) for r in rows) == list(range(parts)) and all(int(r[1]) == parts for r in rows)
    assert all(ast.literal_eval(r[3]) == {"VERIFIED": int(r[2])} for r in rows) and sum(int(r[2]) for r in rows) == total
    print("points", points, "k", k, "families", total, "all refuted with checked proofs")
