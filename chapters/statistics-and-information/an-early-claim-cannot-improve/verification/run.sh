#!/usr/bin/env bash
# Compiles stopsim.rs into $TMPDIR and runs it for alpha = 0.1 and n0 = 100, 1000, without and with the correction
# 0.5607 sqrt(alpha(1-alpha)/n0). Seeds 11 to 14, 12 threads, about six minutes.
set -eu
b=${TMPDIR:?}/stopsim
rustc -O -C target-cpu=native -o "$b" stopsim.rs
"$b" 100 0.1 40000 480000 11
"$b" 100 0.083178 40000 480000 12
"$b" 1000 0.1 200000 120000 13
"$b" 1000 0.0946806 200000 120000 14
