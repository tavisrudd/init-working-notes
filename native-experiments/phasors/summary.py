"""Check the three algorithms and compare native end-to-end clocks."""
from collections import defaultdict
from csv import DictReader
from statistics import median
from pathlib import Path

base=Path(__file__).parent
expected={(int(r["walk"]),int(r["order"])):int(r["checksum"])
          for r in DictReader((base/"result.csv").open())}
groups=defaultdict(lambda:defaultdict(list))
for row in DictReader((base/"compare.csv").open()):
    _,i,k=row["case"].split("-")
    key=(int(i),int(k))
    assert expected[key]==int(row["result"])
    groups[key][row["method"]].append(int(row["ns"])/1e6)
assert len(groups)==24
print("case order Rust FLINT_pow FLINT_log hybrid FLINT_reuse best_FLINT_over_best_recurrence")
for (case,k),methods in groups.items():
    assert all(len(x)==20 for x in methods.values())
    a,b,c,d,e=[median(methods[i]) for i in ("symmetric","flint_pow","flint_log","hybrid","flint_reuse")]
    print(case,k,*(f"{x:.4f}" for x in [a,b,c,d,e,min(b,c,e)/min(a,d)]))
