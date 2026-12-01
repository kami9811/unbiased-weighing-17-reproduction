# Classification of optimal families of five W(17,9)

There are exactly **71 classes** of unordered families of five mutually unbiased matrices under a common signed permutation of the columns and independent signed permutations of the rows of each matrix. There are exactly **17 classes** under the coarser equivalence that also lets one exchange the standard coordinate basis with any of the five bases.

The [maximum-size proof](../weighing17/PROOF.md) establishes that five is optimal. The [independent enumeration audit](../weighing17-orbit-audit/README.md) starts from the published 2,360 individual-matrix representatives and accounts for all 6,875 anchored ternary extensions. The 1,763 branches containing a weight-three direction give no families of five, including the 41 requiring a completion check. A second search through the other 5,112 branches reproduced the 498 occurrences in this directory in their original anchor coordinates. Repetitions from different choices of anchor or extension are allowed in that count.

## Orbit certificate

Adjoin the standard frame (3I) and take both orientations of all 102 lines of the six frames. Use six additional vertices to mark the frame partition. Join the two orientations of each line, each oriented vector to its frame vertex, and oriented vectors in distinct frames when their dot product is (+3). Color the frame vertices separately, and give the standard frame its own color in the 71-class convention. An isomorphism preserves the antipodes and hence recovers the full signed Gram matrix. Conversely, equal signed Grams of two spanning configurations give an orthogonal map between them. Fixing the standard frame setwise forces that map to be a signed coordinate permutation.

For a quick check, run the following from this directory with Python 3 and NumPy.

```sh
python3 -B check_certificate.py
```

The checker verifies every integer inner product and the frame partition under the stored permutations. It also distinguishes inequivalent representatives directly. For each ordered pair of frames take the absolute transition matrix (entries zero and one), form its row support intersection matrix, and sort the per-row multisets. Retain both directions of the pair and the grouping into frames. These invariants already distinguish all 71 marked and 17 unmarked classes in this census. Within each equal-invariant group the stored permutations give exactly the same ordered Gram and partition. These two checks certify both directions without a graph-isomorphism dependency.

The same checker counts the marked classes in each unmarked class. The counts are three in one class, four in fourteen classes, and six in two classes. Direct row comparison against the archived Table 15 matrices identifies the published family in one of the two classes with six markings.

To generate fresh labelings from the witnesses, build `canon.c` against nauty (tested with 2.9.1) and run the second checker.

```sh
cc -O3 -I/path/to/nauty canon.c /path/to/nauty/nauty.a -o /tmp/five-canon
python3 -B verify_orbits.py /tmp/five-canon families.txt.gz
```
