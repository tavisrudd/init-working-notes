#!/bin/sh
# Builds five_voters.rs in a temporary directory and runs it with 20 threads. Run in this directory: sh five_voters.sh
d=$(mktemp -d) && rustc -O -C target-cpu=native -o "$d/five_voters" five_voters.rs && "$d/five_voters" 20; s=$?
rm "$d/five_voters"; rmdir "$d"; exit $s
