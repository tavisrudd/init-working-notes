# Small games

`check_games.py` tests the statements of the chapter on small games, in exact integers and fractions. The header of the script lists the parts and says which domains are exhaustive and which are random samples with a fixed seed. Ranks in the test of the ring are taken modulo the prime 1000003.

One statement rests on a computation: the counts of games in the example on the Segre cubic. Part 6 lists all 1024 games for six voters that break the ties of equal weights. For each it finds a witness: integer weights that give the game, or four winning teams of three that contain every voter exactly twice, which excludes weights. No game has both and none has neither. The games are then sorted into classes under renaming the voters by applying all 720 permutations. The theorems are proved in the text and do not use the script.

- `python3 check_games.py` (standard library, about three seconds); the output must equal `check_games.txt`.

`runs/RUNS.json` holds the hashes.
