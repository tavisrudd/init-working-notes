#!/bin/sh
# sh census.sh N     compiles census.rs with rustc and lists the counts for n = 2, ..., N states, N <= 6
set -e
D=$(mktemp -d)
trap 'rm -f "$D/census"; rmdir "$D"' EXIT
rustc -O -o "$D/census" census.rs
"$D/census" "$1"
