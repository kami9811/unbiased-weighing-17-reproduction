# Enumeration audit for optimal families of mutually unbiased W(17,9)

This audit independently verifies the coverage of the inputs to the orbit
classification. It uses the complete catalogue of 2,360 individual weighing
matrices of order 17 and weight 9. Within each anchor, it reconstructs every
maximal isotropic ternary extension in the actual column coordinates. This
reproduces all 6,875 extensions and checks the exact reduced generator spaces
of the 5,112 rootless branches. [Harada and Munemasa, catalogue](https://www.math.is.tohoku.ac.jp/~munemasa/research/matrices/w17.htm)

## Rooted branches

The remaining 1,763 extensions have a ternary word of weight three. Choose
one such direction \(a\). Every prospective mate has exactly three rows with
nonzero dot product against \(a\), oriented to have dot product three. These
rows sum to \(3a\). They agree with \(a\) on its support, so their residuals
after subtracting \(a\) are supported outside it. The residuals have squared
norm six, sum to zero and have mutual dot product \(-3\). Residuals from
triples belonging to different mates are perpendicular, because the
cross-products of original oriented rows are all three. The latter follows
by taking the inner product of one oriented row against the other triple's
sum \(3a\), and using the upper bound three on each permitted cross-product.

The coverage audit enumerates these residual triangles and their compatible
sets of four directly. The largest number of compatible triples plus the
anchor is 2 in 45 extensions, 3 in 159, 4 in 1,518 and at least 5 in exactly
41. The recorded 41 rooted arrays match those 41 by anchor and reduced
code, with matching candidate row lines. Independent reconstruction without
those arrays gives the same native input byte for byte. The numeric branch
indices and choices of the first projective root also agree exactly.

The 41 branches have a total of **5,056** compatible sets of four triples.
Completing a prospective mate means adding 14 pairwise orthogonal candidate
rows against its triple. An exact column-deficit test prunes by the number
of remaining nonzeros required to reach nine in each column, and proper
coloring provides a clique upper bound. Local searches found **464** sets
of four triples for which all four mates can be completed individually.
For each of those 464 cases, two of the proposed mates have **no compatible
pair of full completions**. This is checked by enumerating the first mate's
completions and restricting the second mate's row pool by all 14 selected
rows before its completion search. Thus no rooted optimal family exists.
The default joint search and the pair obstruction replay give identical
counts of triples, viable sets, individual completions and full families.

## Rootless branches

Any one stored weight-four dual direction gives a separate enumeration of
full mates. Each mate has four rows whose oriented dot product with that
direction is three. Each such row misses exactly one of its four support
coordinates, and their sum is three times the direction. Consequently one
row misses each coordinate. The native replay takes one from each of the
four bins, checks mutual orthogonality, and completes by 13 orthogonal
rows. It then enumerates compatible mate cliques in increasing order. The
reference export uses all five weight-four directions together instead.

The two runs agree in every branch on the counts of candidate row lines,
full mates, compatible pairs, triangles, and four- and five-cliques. Their
maximum family sizes agree as well. All **498** five-families in **190** positive branches match as exact
branch-aware multisets after allowing row permutations and sign changes
inside a frame and order changes of the five matrices. No column
permutations are used in this comparison. We checked all five Gram
identities and all ten unbiasedness products directly, as well as exact
catalogue anchor and code membership. All 498 families have ternary span
of rank eight and are distinct even as coordinate-fixed unmarked sets.
They are the complete input to the separate orbit classification.

## Replay

Use Python 3.10+ with NumPy and a C++20 compiler. Obtain the matrix
catalogue file `W-17-9.magma`. The input digest is pinned in
`audit_coverage.py`. Prepare the rootless branches using the existing
[branch generator](../weighing17/ternary.py), or use the branch directory
from its upper-bound replay. The three `reference-*.gz` files freeze the
export and its branch census independently of the native replay.

```sh
python3 ../weighing17/ternary.py W-17-9.magma /tmp/weigh17-branches-rebuilt
sh replay.sh W-17-9.magma /tmp/weigh17-branches-rebuilt reference-census.txt.gz \
    reference-positive-inputs.txt.gz reference-all-fives.txt.gz /tmp/weigh17-orbit-replay
```

`WORKERS` controls the rootless replay batch count and defaults to three.
The replay does not need the `.npz` arrays or nauty. To compare a set of
existing rooted `.npz` inputs directly, substitute their directory for
`-` in the `audit_coverage.py` invocation used by the wrapper.
