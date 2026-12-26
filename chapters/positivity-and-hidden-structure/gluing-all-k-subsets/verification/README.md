# The largest price of all pairs of n bits, n = 3 to 9

Give each pair of n fair bits a sign: the two bits are surely equal or surely opposite. By the proposition on all pairs of n bits in the chapter, the largest price over all compatible pair laws of n bits is reached by such data. Flips and permutations of the bits do not change the price, so one representative of each switching class of signed complete graphs is enough.

`pairs_bits.json` has, for each n and each class, the pairs that are opposite and a signed joint law with rational masses (point: mass). For the classes with the largest price it also has a dual function: one coefficient for each pair and a constant.

`pairs_bits.py check` tests in exact rational arithmetic that every signed law in the file has total mass 1 and the prescribed mean of each product of two bits, written as signs. The file has masses only at points with the first bit equal to 1; the mean over the flip of all bits has the same negative mass and fair bits, so it has the prescribed pair laws. The negative mass is an upper bound for the price of the class. It also tests that each dual function has values between -1 and 0 at all points and that its value on the data is the largest of these negative masses. So this number is the largest price of the classes in the file. Points are numbered in the order of the function `pts`, with the first bit equal to 1.

`classes.py` shows that no class is missing. It computes the number of switching classes from the orbit-counting lemma and tests that the classes in the file are pairwise inequivalent. The numbers agree with the sequence A002854 of the OEIS.

Run from this directory, with the Python standard library only. Each program takes a few seconds, and its output must equal the stored file.

    python3 -B pairs_bits.py check     # pairs_bits.txt
    python3 -B classes.py              # classes.txt

`python3 pairs_bits.py make 9`, with SciPy, writes the file anew. It uses floating-point linear programmes only to find the certificates.
