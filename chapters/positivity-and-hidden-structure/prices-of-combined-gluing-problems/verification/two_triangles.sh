#!/usr/bin/env bash
# compiles two_triangles.rs in a temporary directory and runs it: two_triangles.sh THREADS [HEADS [BOUND]]
set -e; d=$(cd "$(dirname "$0")" && pwd); o=$(mktemp -d); trap 'rm -r "$o"' EXIT
rustc -O -C target-cpu=native -o "$o/two_triangles" "$d/two_triangles.rs" 2>/dev/null; "$o/two_triangles" "$@"
