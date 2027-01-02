#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -f "$dir/control.o" "$dir/compare"; rmdir "$dir"' EXIT
pkg-config --modversion flint >&2
cc -O3 -march=native -Wall -Wextra -Werror $(pkg-config --cflags flint) -c control.c -o "$dir/control.o"
rustc +1.100.0 -O --edition 2021 -Ctarget-cpu=native -Dwarnings compare.rs \
  -Clink-arg="$dir/control.o" -Clink-arg="-Wl,-rpath,$(pkg-config --variable=libdir flint)" \
  $(pkg-config --libs flint) -o "$dir/compare"
"$dir/compare"
