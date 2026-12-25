# Finite checks

`five_vertex_tournaments.py` enumerates all tournaments on four and on five vertices. It gives the density 1/4 of Baber's hypergraph and shows that five vertices span 0 or 2 edges. The value for four calibration points and two misses uses both facts.

`binary_words.py` enumerates all sets of binary words of length 2, 3 and 4 and gives the values for two fair labels. The example on two fair labels uses these numbers. A second part tests the formula for two calibration points and two misses with three labels. The formula itself is proved in the chapter.

`coloured_trees.py` tests the two constructions with coloured binary trees on all trees with up to six leaves. Both constructions are proved in the chapter, so nothing rests on this program.

All three programs run through complete finite lists in exact arithmetic, so the run is the check and there is no separate certificate.

Commands, run in this directory (Python 3.10 or later, standard library only, no packages):

- `python3 -B five_vertex_tournaments.py` (less than a second); the output must equal `five_vertex_tournaments.txt`
- `python3 -B binary_words.py` (a few seconds); the output must equal `binary_words.txt`
- `python3 -B coloured_trees.py` (about a second); the output must equal `coloured_trees.txt`

`runs/RUNS.json` holds the hashes.
