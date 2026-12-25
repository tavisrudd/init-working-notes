#!/bin/sh
# Builds spectrum_and_table.rs in a temporary directory and runs it, about 20 seconds. Run in this directory: sh spectrum_and_table.sh
d=$(mktemp -d) && rustc -O -o "$d/spectrum_and_table" spectrum_and_table.rs && "$d/spectrum_and_table"; s=$?
rm "$d/spectrum_and_table"; rmdir "$d"; exit $s
