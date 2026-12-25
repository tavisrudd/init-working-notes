#!/usr/bin/env bash
# Builds one program in a temporary directory and runs a recorded simulation. Seeds are fixed here or in the program.
#   run.sh one-120 | one-500 | half-120 | half-500 | corners
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bin=$(mktemp -d)
trap 'rm -f "$bin/program"; rmdir "$bin"' EXIT
case $1 in
  one-120)  p=onepath; a="1 120 20000 101" ;;
  one-500)  p=onepath; a="1 500 20000 102" ;;
  half-120) p=onepath; a="2 120 20000 103" ;;
  half-500) p=onepath; a="2 500 20000 104" ;;
  corners)  p=corner;  a="400000 200000" ;;
esac
rustc --edition 2021 -O "$here/$p.rs" -o "$bin/program"
"$bin/program" $a
