# Optimal families of mutually unbiased W(17,9)
Yuta Kawakami. Version 1.0.0.

Five is the maximum. The five-matrix families form exactly 71 classes under signed coordinate and row permutations and family permutations. There are 17 classes when the standard basis is also unmarked.

## Fast check of all 71 explicit representatives
Run from the archive root with Python 3.10 or later and NumPy, with assertions enabled.

    python3 -B venue-pilot/check_families.py

The input is venue-pilot/five-family-witnesses.txt.gz. Each uncompressed line consists of 85 rows of 17 digits, grouped into five frames. Digits 0, 1 and 2 denote 0, 1 and -1. The integer check tests every Gram, every cross product, and all support signatures.

## Prove completeness
Obtain the published individual-matrix catalogue. Its SHA-256 is checked on reading. Install nauty/Traces (tested with labelg from 2.9.1), a C++20 compiler and NumPy. Put labelg on PATH or supply its full path. Set CXX to select a compiler. No optimization solver is needed.

    curl -fL 'https://www.math.is.tohoku.ac.jp/~munemasa/research/matrices/data/W-17-9.magma' -o W-17-9.magma
    sh weighing17/replay.sh W-17-9.magma - 4
    python3 -B classification/replay.py W-17-9.magma labelg

The first command after the download regenerates the full rootless case census and compares it to weighing17/census.txt. The second uses that ledger to identify its 190 positive branches, regenerates all 498 five-frame occurrences there, and tests all 6,875 extensions directly for the rooted cases. Colored graph canonicalization compares complete keys. The final totals are in classification/expected.txt. Run both commands for the upper bound and classification. See weighing17/README.md for the optional independent ternary catalogue check.

classification/rooted.py also contains a direct all-subsets completion routine for an independent comparison with the coloring-based C++ routine. It takes branch arrays (anchor W, signed weight-nine lines rows, and signed root) and emits all five-matrix families over each branch.
