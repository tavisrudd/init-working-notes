#!/bin/sh
# sh three_people.sh     compiles extreme_rays.rs with rustc, lists all extreme families of three people, and compares them with the certificates
set -e
D=$(mktemp -d)
trap 'rm -f "$D/rows" "$D/rays" "$D/extreme_rays"; rmdir "$D"' EXIT
rustc -O -o "$D/extreme_rays" extreme_rays.rs
python3 -B three_people.py rows > "$D/rows"
"$D/extreme_rays" < "$D/rows" > "$D/rays" 2>/dev/null
python3 -B three_people.py classes < "$D/rays"
