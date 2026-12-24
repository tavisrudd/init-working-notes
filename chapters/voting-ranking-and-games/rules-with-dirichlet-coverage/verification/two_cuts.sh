#!/bin/sh
# Builds two_cuts.cpp in a temporary directory and runs it. Run in this directory: sh two_cuts.sh
d=$(mktemp -d) && g++ -O2 -std=c++17 -o "$d/two_cuts" two_cuts.cpp && "$d/two_cuts"; s=$?
rm "$d/two_cuts"; rmdir "$d"; exit $s
