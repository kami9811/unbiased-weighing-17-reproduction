# Order 18, weight 9

Run the commands below from the repository root with Python 3.10 or later and a C++17 compiler (Clang or GCC). Python uses only the standard library here. Enable assertions in both languages. Leave PYTHONOPTIMIZE unset. Set CXX to select the compiler. The full cross-check uses little-endian binary data.

## Construction without a catalogue

    python3 -B weighing18/generate8.py
    python3 -B weighing18/verify_lower.py weighing18/lower18-8.txt

The first test recovers the eight matrices from the two generators in generators.txt. The second directly tests the row and cross products. The row strings encode entries 0, 1, −1 by 0, 1, 2.

## Maximum and classification

The proof assumes the completeness of the Harada–Munemasa catalogue of 160 maximal ternary self-orthogonal codes of length 18. The programs read the original data file directly and check its SHA-256
`db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412`.
Catalogue numbers start at 1. The catalogue is not redistributed.

    curl -fL 'https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/data/3/18.magma' -o 18.magma
    python3 -B weighing18/run.py 18.magma --full
    python3 -B weighing18/residual/replay.py 18.magma

Each command builds in a temporary directory. Allow several minutes per command. Keep the directory structure intact.

1. prepare.py checks the codes, counts short dual directions and computes the row groups. Dual minimum weights 1, 2, 3, 4 and at least 5 occur 23, 57, 51, 27 and 2 times. The first three cases are handled by the short-word arguments in the paper.
2. For the 27 codes with dual minimum weight four, [quartets/verify.py](quartets/description.md) excludes eight matrices, with exact counts in quartets/expected.txt. For code 148 it checks the symmetries used to reduce the search. The separate nine-matrix test in short4.cpp is repeated with an alternate quartet generator and without a coloring bound. Search effort counters can depend on traversal order. The mathematical counts are compared across runs.
3. Codes 144 and 160 are the remaining cases. Reconstructing the groups and applying the lattice restriction rules out code 160. For code 144, short5.cpp tests for existence at sizes eight and nine. Its output eight=1 is a Boolean. The alternate search in audit/ enumerates all cliques through size nine. There are 36,880 frames, 26,652,656 compatible pairs, four eight-cliques and no nine-clique. The script eight18.py verifies signed column permutations, allowing independent signed row permutations and reordered frames. Thus all four optimal families give just one marked class. Omitting --full skips the alternate searches and this last equivalence check.
4. The second command after the download independently tests completions in the five cases with eight-cliques and the two with nine-cliques. See [eight slots](residual/README8.md) and [nine slots](residual/README.md). For eight slots at code 148 it checks every first-direction clique without symmetry reduction. At code 134 it tests all 28 pairs for every individually feasible assignment.

## The earlier four matrices

This comparison uses Table 16 of [Araya, Harada, Kharaghani, Suda and Yu](https://doi.org/10.1007/s10623-025-01676-y) ([author version](https://arxiv.org/pdf/2501.15444#page=37)). Transcribe only the 72 numerical rows in matrix order as 18-character strings, one per line, using LF including the last line. The SHA-256 of this input is
`9e7e91423fe8492a6a94f1a997da7977a2a951b9d871f5ada7109ca9ac3f0649`.

    python3 -B weighing18/table16_maximal.py < rows16.txt
    python3 -B weighing18/compare_table16.py < rows16.txt > comparison.txt
    diff -u weighing18/table16.log comparison.txt

The first check prints 6561 150 6056 14 (span size, eligible lines, orthogonal pairs, clique number). An extra matrix would require 18 orthogonal lines. The second checks ranks and weight distributions. These tests do not enter the proof of the maximum or uniqueness.
