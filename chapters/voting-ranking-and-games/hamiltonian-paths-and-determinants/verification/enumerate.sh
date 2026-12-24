#!/usr/bin/env bash
# usage: enumerate.sh GT N PARTS     GT = gentourng 1.5 built with prune_paths.c
# Runs the PARTS residue classes of gentourng, 16 at a time, and adds up the lines printed by prune_paths.c.
# Build, in the nauty 2.9.3 source directory after ./configure && make gentourng:
#   gcc -O3 -march=native -I. -DPRUNE=prune_paths -DMAXN=16 -DWORDSIZE=32 -o gt gentourng.c prune_paths.c \
#       gtoolsW.o nautyW1.o nautilW1.o naugraphW1.o schreierW.o naurng.o
gt=$1; n=$2; parts=$3
seq 0 $((parts - 1)) | xargs -P 16 -I{} "$gt" -u -q "$n" {}/"$parts" |
  awk '/^n /{k++; a+=$4; s+=$7; g+=$17; if($9<ms||!k0){ms=$9} if($19<mg||!k0){mg=$19} k0=1}
       END{printf "n %s parts reporting %d: H<=1000: %d ; strong %d least %d ; strong with all semidegrees >= 2: %d least %s\n", "'"$n"'", k, a, s, ms, g, (g?mg:"-")}'
