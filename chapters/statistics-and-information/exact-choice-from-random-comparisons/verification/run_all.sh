#!/usr/bin/env bash
# Usage: run_all.sh WORKDIR ; WORKDIR has the compiled ./sampler and inst/ (from instances.py). Prints all runs in a fixed order; 12 processes.
cd "$1" || exit 1
{
for g in path complete star random; do
  echo s $g-8 40000 51; echo s $g-16 20000 52; echo s $g-32 6000 53; echo s $g-64 1500 54; echo s $g-128 400 55
  echo b $g-8 40000 21; echo b $g-16 20000 22; echo b $g-32 6000 23; echo b $g-64 1500 24
  for n in 8 16 32 64; do echo alg2t $g-$n 2000 62; done
done
for g in path star random; do echo b $g-128 400 25; done; echo b complete-128 60 25
for g in complete star random; do for n in 8 16 32 64 128; do echo alg1 $g-$n 1000 61; done; echo alg1 $g-256 300 61; echo s $g-256 60 56; echo alg2t $g-128 1000 62; done
echo alg2t path-128 100 62; echo alg1 complete-512 200 61; echo s complete-512 30 57
} > jobs
i=0; while read -r m f r s; do i=$((i+1)); printf '%03d %s %s %s %s\n' $i $m $f $r $s; done < jobs > jobs2
xargs -P 12 -L 1 sh -c './sampler "$1" inst/"$2".txt "$3" "$4" > "out.$0"' < jobs2
while read -r i rest; do cat "out.$i"; done < jobs2
