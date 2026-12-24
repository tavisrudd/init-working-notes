# Enumerations and small checks

A strong tournament is one in which every vertex can be reached from every other along arcs. H is the number of Hamiltonian paths and R = sqrt(det(I+2A)).

`lowpaths.rs` supports Lemma "Few paths". It lists, up to isomorphism, all strong tournaments with n vertices and H <= 1000 for n = 4 to 12, by adding one vertex at a time to the list for n - 1. The proof of the lemma says why this list is complete. Each H is computed twice, by a formula for the added vertex and by a direct count for every tournament that is kept. An error in the canonical form could produce repetitions but could not lose a tournament. The results are minima over an enumeration, so there is no short certificate. The proof of the theorem uses only the least values of H with all in- and out-degrees at least 2.

- `rustc -O lowpaths.rs -o lowpaths && ./lowpaths 12 1000`; the output must equal `lowpaths.txt`. This takes about one minute of processor time, spread over 20 threads.

`prune_paths.c` and `enumerate.sh` confirm the lemma with a different method. The generator `gentourng` 1.5 of nauty 2.9.3 (B. D. McKay) produces every tournament, strong or not, once up to isomorphism, and `prune_paths.c` cuts each branch as soon as H > 1000. H is found by listing the paths one by one. The numbers of strong tournaments, their least H, and the same with all in- and out-degrees at least 2 agree with `lowpaths.txt` for n = 10, 11 and 12.

- The header of `enumerate.sh` has the build command. Then `./enumerate.sh ./gt 10 40`, `./enumerate.sh ./gt 11 400` and `./enumerate.sh ./gt 12 4000` give the lines of `enumerate.txt`, which also records the times, two minutes in all with 16 processes.

`check_paths.py` supports Lemma "Six vertices" and checks in exact arithmetic:

- the examples with three and four vertices and the tournament on the residues modulo 7;
- H >= R and the equality case for all tournaments with at most seven vertices up to isomorphism;
- the path identity, the two recursions, the lemmas on untied vertices, nested pairs and regular tournaments, and the inequality of the lemma on tied vertices, for all types with two to six vertices;
- with separate code but the same method as `lowpaths.rs`, that a strong tournament with 9 or 10 vertices and all in- and out-degrees at least 2 has more than 166 Hamiltonian paths. This is all that the theorem needs for 11 and 12 vertices, since 1 + 8 * 167 = 1337 > 1331;
- the least value in Lemma "Six vertices", for all strong tournaments with six vertices and all in-degrees at least 2, and all sets U, V;
- the family F_k for k = 0 to 5;
- the inequality for the expected number of paths, for random rational matrices with a fixed seed.

It stops with an error if a check fails. Not checked by it: the bound H > 1000 for 11 and 12 vertices, which `enumerate.txt` confirms, and the injection in the proof of the lemma on tied vertices.

- `python3 check_paths.py`, about five seconds, standard library only; the output must equal `check_paths.txt`

`runs/RUNS.json` holds the hashes.
