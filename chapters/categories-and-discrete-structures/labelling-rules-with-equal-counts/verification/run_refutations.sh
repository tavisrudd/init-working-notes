#!/usr/bin/env bash
# The long runs: lists of block families, and all refutations with checked proofs. Work files go to TMPDIR.
# usage: run_refutations.sh lists | colour | four PART OF | two PART OF
#   lists:  the numbers of families, with and without the conditions on the smaller sets
#   colour: m = 3, seven points, four colours: the control without a condition, then five cases
#   four:   m = 4, nine points, k = 1,1,2,4,7,11, families of 11 four-sets on nine points; PART = 0..OF-1
#   two:    m = 3, nine points, k = 1,2,4,7,11,16,22, families of 11 three-sets on seven points; PART = 0..OF-1
# needs cadical, drat-trim, python3, rustc and gcc, for instance
#   nix shell nixpkgs#cadical nixpkgs#drat-trim nixpkgs#python3 nixpkgs#rustc nixpkgs#gcc --command ./run_refutations.sh colour
set -e
cd "$(dirname "$0")"
t=${TMPDIR:?}
f=$t/$1-${2:-0}
[ "$1" = colour ] || rustc -O -o "$f.bin" families.rs
case $1 in
  lists)
    for a in "4 9 11 1,-,-,7" "4 9 11 1,2,4,7" "3 7 11 -,-,7" "3 7 11 2,4,7"; do echo "families $a"; "$f.bin" $a | tail -n 1; done ;;
  colour)
    for x in none "0 0 5" "0 1 4" "0 2 3" "1 1 3" "1 2 2"; do python3 -B refutations.py colour $x; done ;;
  four)
    "$f.bin" 4 9 11 1,2,4,7 "$f.txt" | tail -n 1; python3 -B refutations.py rule 9 4 1,1,2,4,7,11 "$f.txt" "$2" "$3" ;;
  two)
    "$f.bin" 3 7 11 2,4,7 "$f.txt" | tail -n 1; python3 -B refutations.py rule 7 3 1,2,4,7,11,16,22 "$f.txt" "$2" "$3" ;;
esac
