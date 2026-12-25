#!/bin/sh
# Lists the loop sets for four and five voters and joins the classes of rules, in a temporary directory, with 20 threads.
# Run in this directory: sh joins.sh
d=$(mktemp -d) && rustc -O -C target-cpu=native -o "$d/joins" joins.rs && python3 loop_sets.py 4 > "$d/4" && python3 loop_sets.py 5 > "$d/5" \
 && "$d/joins" "$d/4" 20 && "$d/joins" "$d/5" 20; s=$?
rm "$d/joins" "$d/4" "$d/5"; rmdir "$d"; exit $s
