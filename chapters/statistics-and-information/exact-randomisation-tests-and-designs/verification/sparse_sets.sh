set -e
dir=$(mktemp -d)
g++ -O3 -o "$dir/sparse_sets" sparse_sets.cpp
for r in 1 2 3; do "$dir/sparse_sets" $r | tail -n 1; done
rm "$dir/sparse_sets"
rmdir "$dir"
