# Residual checks for codes 134 and 148 in the order-18 proof

This standalone verifier covers the two ternary codes for which the first
quartet graph has nine-cliques. It reads the [Harada–Munemasa catalogue](https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/data/3/18.magma)
directly. The classification and the reduction to these two cases are
external to this check. No Magma installation is needed.

Save the catalogue as `18.magma` in this directory or substitute its path
below. Verify its SHA-256 against
`db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412`.
Use a C++17 compiler (Clang or GCC) with assertions enabled.

    shasum -a 256 18.magma
    c++ -std=c++17 -O3 residual.cpp -o residual
    ./residual < 18.magma > actual.txt
    diff -u expected.txt actual.txt

## Method

Use one signed lift per weight-nine line. For each short dual direction,
group the lines meeting it by their unique missing support position, then
take orthogonal transversals. The code checks each oriented sum. All
cross-slot tests use absolute products at most three. Enumerate increasing
nine-cliques and, for code 134, compatible second quartets at the nine
slots. At one slot the two quartets may share lines. Other within-slot
products must vanish.

A slot with *k* missing rows requires an orthogonal basis of the
*k*-dimensional complement of its fixed rows. Keep all lines perpendicular
to those rows and cross-compatible with the other slots' fixed rows.
At every depth pick a remaining line *p* with the fewest nonorthogonal
candidates, counting itself. Every completion contains some line meeting
*p* nonorthogonally, since otherwise its basis would be perpendicular to
the nonzero vector *p* in its span. Branch on the first such line, excluding
earlier alternatives. Remove all lines nonorthogonal to the selected line.
The same argument applies after each selection. Cache results by the exact
pair of candidate set and number required.

For code 148, stop at the first completion of each slot if one exists.
For code 134, list all completions separately, then test each of the 36
slot pairs by comparing the two lists whenever all nine lists are nonempty.
A compatible pair must have every residual cross-product of magnitude at
most three. These are necessary tests for a full family.

## Results

* Code 148 gives 708 quartets and 244,224 nine-cliques. Each has exactly
  two slots with no completion.
* Code 134 gives 738 quartets per direction, 206,064 first nine-cliques
  and 379,584 second assignments. All nine slots are completable separately
  for 5,056 assignments. Each has 6 to 21 incompatible slot pairs, for
  66,560 incompatible pairs among 182,016 tested. No assignment survives.

In `expected.txt`, the empty-slot histogram has bins 0 through 9.
The incompatible-pair histogram records nonzero frequencies by number
of failing pairs. The 564,240 completions count slot occurrences over
the 5,056 assignments, including repeated subproblems.
