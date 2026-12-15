# Excluding eight frames at dual distance four

This additional computation uses the same external list of maximal ternary self-orthogonal codes as the bound for nine. It handles eight frames without assuming that the rows of any frame span the code.

For each code we list all projective lines represented by signed weight-nine words. For a signed lift a of a dual word of weight four, a frame W has exactly four rows with nonzero dot product against a. Indeed Wa/3 is integral and has squared norm four, with coordinates in {0,1,−1}. We generate all orthogonal sets of four lines having absolute dot product three with a. Orienting the lines to give positive dot product, the sum equals 3a by equality in Bessel's inequality.

The graph on these quartets joins two when their cross-products all have absolute value at most three. The first direction in increasing order of support and then signs (+ before −, fixing the first nonzero sign positive) yields no 8-clique in 22 of the 27 codes. In the remaining five cases each 8-clique fixes eight matrix positions. Except in case 148, we choose also the second direction, and exhaust all assignments of its quartets to the positions. Within one position, two chosen lines must coincide or be orthogonal. Between positions the absolute dot product must be at most three. The algorithm fills one position at a time and restricts the remaining choices to compatible quartets.

If two quartets in a position share s lines, their union requires 10+s further lines. With a single quartet the required count is 14. Candidate lines must be perpendicular to those fixed in their own position, and have absolute dot product at most three with those fixed in all other positions. We test first whether every position admits an orthogonal completion separately. For assignments passing that check, we require that every pair of positions admits simultaneous completion. For one member of a pair we enumerate orthogonal completions, retaining for the other only compatible candidates. We stop when any pair fails. The orthogonal subset recursion uses a greedy partition into independent sets, each of which contributes at most one vertex to a clique. This pruning is applied only when a partition has fewer parts than the required number of lines.

Only for 148 we shorten the single-direction calculation by checking 32 explicit signed coordinate permutations. Each entry of a row of auts.txt gives a signed, one-based source coordinate for the corresponding output coordinate. For each transformation the verifier checks that it maps the first direction to itself up to sign and permutes the projective weight-nine lines. It computes its action on quartets. We skip an 8-clique if any of its 32 images, sorted by quartet index, is lexicographically smaller. Any surviving solution would have a lexicographically least first 8-clique among all solutions, which cannot be skipped. This argument does not require the transformations to form a group or to exhaust the stabilizer.

| Code | First quartets | First 8-cliques | Assignments tested | All single positions feasible | All pairs feasible |
|---|---:|---:|---:|---:|---:|
| 134 | 738 | 3,434,400 | 25,928,336 | 591,264 | 0 |
| 138 | 672 | 13,824 | 6,400 | 0 | 0 |
| 148 | 708 | 4,262,400 | 133,776 | 0 | 0 |
| 151 | 828 | 20,736 | 414,720 | 0 | 0 |
| 156 | 656 | 12,288 | 0 | 0 | 0 |

The assignment count for 148 refers to the retained first cliques alone. The remaining assignment counts are for complete choices of both quartets in all eight positions, without any symmetry pruning. The two direction columns of expected.txt give quartet counts, with zero for an unused second direction. The verifier exits with failure if any assignment survives all necessary tests.

## Reproduction

The input is the original Harada–Munemasa catalogue, identified by SHA-256 db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412. The calculation relies on the published catalogue's coverage. Python 3.9+ and Clang or GCC with C++17 and assertions enabled suffice. Keep input.py, eight.cpp, auts.txt, expected.txt and verify.py together. The program compiles into a temporary directory, runs the full search and checks every count against expected.txt.

    python3 -B verify.py /path/to/18.magma

The set of projective weight-nine lines is obtained from all 6,560 nonzero coefficient vectors by choosing a positive leading entry. Each quartet is generated directly by intersecting orthogonality neighborhoods. The first-clique search uses a cardinality bound alone, without any coloring test. These details provide an independent implementation of the earlier quartet strategy for nine frames, applied here to eight.
