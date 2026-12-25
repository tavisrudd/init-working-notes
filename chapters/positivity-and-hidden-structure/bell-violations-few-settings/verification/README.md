# Signed models and Bell functionals in small cases

`check_boxes.py` compares the statements of the chapter with direct calculations. All arithmetic is in rational numbers, and the random boxes come from a fixed seed. It uses the Python standard library only. No proof depends on it.

- The box of Popescu and Rohrlich: the weights 3/16 and -1/16 on the 16 points give all four pair distributions.
- The general upper bound: for random no-signalling boxes with up to 3 and 4 settings, the signed model is built point by point, and every pair distribution is compared with the box.
- Three settings a side: the path table of the four patterns is computed from the drawings, and the averaged signed model is compared with random boxes.
- Two settings against t: the least and largest values of the functional over all points are computed and compared with the stated range.
- Equations modulo a power of 2: the largest number of equations that hold at one point is computed over all points, for up to 3 x 3 and 2 x 4 settings.

Run from this directory. It takes a few seconds, and the output must equal the stored file and end with `failures 0`.

    python3 -B check_boxes.py     # check_boxes.txt
