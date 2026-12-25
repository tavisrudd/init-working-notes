# The cases that the counting of covered cells does not settle, as formulas for an SMT solver. Expected output: formulas.txt
# ERGODIS is the program ergodis, version 0.3.0. It checks a certificate for every answer. The input is plain SMT-LIB.
D=$(mktemp -d) && rustc -O -o "$D/two_partitions" two_partitions.rs &&
"$D/two_partitions" smt6 2>/dev/null | "${ERGODIS:-ergodis}" smt --timeout 100 | sort | uniq -c
