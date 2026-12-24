#!/bin/sh
# sh replay.sh PROGRAM M PART PARTS     compiles PROGRAM.rs (hyper_faces or inner_vertices) and runs one recorded part for M inner vertices.
# sh replay.sh PROGRAM                  runs the cases M = 0, 1, 2, 3, 4, whose output is PROGRAM.txt.
set -e
D=$(mktemp -d)
trap 'rm -f "$D/program"; rmdir "$D"' EXIT
rustc -O -o "$D/program" "$1.rs"
if [ $# -eq 4 ]; then "$D/program" "$2" "$3" "$4"; else for m in 0 1 2 3 4; do "$D/program" $m 0 1; done; fi
