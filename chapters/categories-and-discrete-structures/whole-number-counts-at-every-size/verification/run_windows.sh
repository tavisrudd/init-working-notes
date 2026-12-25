#!/usr/bin/env bash
# Builds windows/ (Rust) and writes the certificates again: about a minute for m = 3 to 13 and three minutes for m = 14, one core.
# Usage: bash run_windows.sh     The printed lines are windows.txt.
set -eu
cd "$(dirname "$0")"
export CARGO_TARGET_DIR="${TMPDIR:-/tmp}/windows-target"
cargo build --release --quiet --manifest-path windows/Cargo.toml
B="$CARGO_TARGET_DIR/release/windows"; mkdir -p certificates
for a in "3 8" "4 12" "5 17" "6 23" "7 30" "8 38" "9 47" "10 57" "11 68" "12 93" "13 93" "14 107"; do
  set -- $a; "$B" one $1 $2 certificates/one-$1-$2.txt | head -1
done
xz -9 -f certificates/one-13-93.txt certificates/one-14-107.txt
