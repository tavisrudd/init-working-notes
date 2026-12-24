#!/usr/bin/env bash
# Builds sampler.rs in a temporary directory and runs one of the recorded sets of simulations. Seeds are fixed here.
#   run.sh evidence | data | reweight | rates | path
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bin=$(mktemp -d)
trap 'rm -f "$bin/sampler"; rmdir "$bin"' EXIT
rustc -O "$here/sampler.rs" -o "$bin/sampler"
s="$bin/sampler"
# sufficient statistics S = sqrt(n) theta-hat of the regression for five data sets, standard Gaussian when the truth is zero
data=("1.0 0.5 -0.7 1.2" "-0.32 0.11 0.87 -1.55" "0.05 -0.41 0.38 0.22" "1.93 -0.66 0.29 -1.04" "-0.9 1.7 1.1 0.4")
case $1 in
  evidence)
    for n in 0 1 1e2 1e4 1e6 1e8 1e10; do $s evidence circle $n 4e6 11; done
    $s evidence circle 1e10 14400 12
    for n in 0 1 1e2 1e4 1e6 1e8 1e12; do $s evidence rrr $n 4e6 13; done ;;
  data) for d in "${data[@]}"; do for n in 1e3 1e6 1e12; do $s evidence rrr $n 1e7 14 $d; done; done ;;
  reweight) for d in "${data[@]}"; do for n in 1e3 1e6 1e12; do $s reweight $n 1e7 15 $d; done; done ;;
  rates) $s rates 1e6 16 ;;
  path) $s path rrr 40 100000 17; $s path circle 40 100000 18 ;;
esac
