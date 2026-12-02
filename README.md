# Optimal families of mutually unbiased W(17,9)
Yuta Kawakami. Version 1.1.0.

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

## Independent replay without nauty (version 1.1.0)

For the orbit check alone, the stored permutations and the 498 input families suffice:

    python3 -B weighing17-orbits/check_certificate.py

To verify that this list is complete from the published catalogue, run the following from the archive root. Use a new workspace for generated data and a catalogue file downloaded as above. The SHA-256 of that input is checked by the parser. This replay requires Python 3.10+, NumPy, and C++20. The native quartet generator independently enumerates all 5,112 rootless branches. The rooted search separately tests pair obstructions for the 464 individually completable candidates. The final comparison binds the independently regenerated occurrences to the exact input of the orbit checker.

    work=$(mktemp -d)
    python3 -B weighing17/ternary.py W-17-9.magma "$work/branches"
    audit=weighing17-orbit-audit
    sh "$audit/replay.sh" W-17-9.magma "$work/branches" "$audit/reference-census.txt.gz" "$audit/reference-positive-inputs.txt.gz" "$audit/reference-all-fives.txt.gz" "$work/audit"
    python3 -c "import gzip; from pathlib import Path; a=Path('weighing17-orbit-audit/reference-all-fives.txt.gz'); b=Path('weighing17-orbits/families.txt.gz'); assert gzip.decompress(a.read_bytes()) == gzip.decompress(b.read_bytes())"
    python3 -B weighing17-orbits/check_certificate.py

The catalogue exhaustiveness is taken from Harada and Munemasa. nauty remains optional for regenerating fresh graph labelings.

## Lean proof of soundness of the orbit certificates

`Weighing17.certificate_sound` proves that a permutation of the 204 oriented vectors preserving the integer Gram entries and the six basis blocks is realized by a single real orthogonal transformation. If the permutation fixes the coordinate block, the transformation preserves it as a set. The proof uses norm-one vectors, so the certificate entries from the norm-three rows are nine times their inner products. The [certificate checker](weighing17-orbits/check_certificate.py) verifies the concrete permutations and distinguishes the orbits among all 498 input families.

The [Lean source](lean/GramEquivalence.lean) includes the statements and their axiom reports. With Elan installed, run these commands from the repository root. The project pins Lean 4.32.2 and the mathlib revision. The cache command downloads the compiled dependencies for the imports in this file.

```sh
cd lean
sed -n 's/^import //p' GramEquivalence.lean | xargs lake exe cache get
lake build
lake env lean GramEquivalence.lean
lake env leanchecker --verbose GramEquivalence
```
