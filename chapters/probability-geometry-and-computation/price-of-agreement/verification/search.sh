# The exhaustive search, and the control for order 5. Expected output: search.txt
D=$(mktemp -d) && rustc -O -o "$D/two_partitions" two_partitions.rs && "$D/two_partitions" six 2>&1 && "$D/two_partitions" five 2>&1
