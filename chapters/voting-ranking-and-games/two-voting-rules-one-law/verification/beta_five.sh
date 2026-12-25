#!/bin/sh
# Builds beta_five.rs in a temporary directory and runs it with 20 threads. Run in this directory: sh beta_five.sh
d=$(mktemp -d) && rustc -O -C target-cpu=native -o "$d/beta_five" beta_five.rs && "$d/beta_five" 20; s=$?
rm "$d/beta_five"; rmdir "$d"; exit $s
