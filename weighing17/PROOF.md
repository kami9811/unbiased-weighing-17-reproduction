# Five is the maximum at order 17 and weight 9

**Research result, 1 December 2026.** Let a weighing matrix be a real matrix with entries in $\{0,1,-1\}$ satisfying $WW^{\mathsf T}=9I_{17}$. Two such matrices are unbiased if $WV^{\mathsf T}/3$ is a weighing matrix. Then the maximum size of a pairwise unbiased family is **five**. The lower bound is the published construction of Araya, Harada, Kharaghani, Suda and Yu. The upper bound follows from the published classification of the 2,360 individual weighing matrices and an exhaustive integer computation. A second published classification supplies a separate check on all cases with a short ternary word.

## Lower bound and classification inputs

For square weighing matrices, $W^{\mathsf T}W=9I$ also holds. It follows that unbiasedness is equivalent to having all cross-row inner products in $\{0,3,-3\}$. Table 15 in the published construction gives five matrices. The direct check multiplies all five Grams and all ten cross Grams. The first matrix equals representative 33 in the published database. [Araya et al., Proposition 6.9 and Table 15](https://doi.org/10.1007/s10623-025-01676-y) · [Witness check](check_witness.py)

The matrix catalogue contains all 2,360 signed-row/column equivalence classes of individual weighing matrices of order 17 and weight 9. The optional code catalogue contains all 23 monomial equivalence classes of maximal self-orthogonal ternary codes of length 17. Monomial equivalence over the ternary field permutes and changes signs of coordinates, so it preserves the lifted inner products. One may fix any one weighing matrix in a family to a listed representative. Apply its column permutation and signs to the entire family and its row operations to that matrix alone. The fixed-matrix enumeration below covers both types of code directly. Only the separate 23-code check uses completeness of the code catalogue. [Harada and Munemasa, Tables 3 and 10](https://arxiv.org/pdf/1011.5382) · [Matrix database](https://www.math.is.tohoku.ac.jp/~munemasa/research/matrices/w17.htm) · [Code database](https://www.math.is.tohoku.ac.jp/~mharada/research/codes/mso3.htm)

## A common ternary code and a short dual direction

Reduce the rows of all the matrices in a family modulo 3. Their span $S$ is self-orthogonal because within a matrix every inner product is 0 or 9 and between different matrices it is 0 or $\pm3$. Extend $S$ to a maximal self-orthogonal code $C$. Its dimension is eight. Indeed, for an isotropic subspace of dimension $r$, its orthogonal complement modulo the subspace is nondegenerate of dimension $17-2r$. Any ternary nondegenerate form of dimension at least three has an isotropic vector. Diagonalize the form, then choose two opposite diagonal coefficients, or three equal ones. Thus extension continues up to dimension eight. Each weight-nine ternary word has a unique lift with entries $0,\pm1$. The lifts of a word and its negative describe one possible row line. No two rows of a matrix, or of two different matrices in the family, can describe the same line.

Let $a$ be a signed lift of a word in $C^\perp$ of weight $t=3$ or $4$. For every row $x$ of a family member, $x\cdot a$ is divisible by three and has magnitude at most $t$, so its values are $0,\pm3$. Since $W^{\mathsf T}W=9I$,

$$
\sum_{x\in W}(x\cdot a)^2=9t,\qquad
\sum_{x\in W}(x\cdot a)x=9a.
$$

Exactly $t$ rows meet $a$ nontrivially. Orient them so their inner product with $a$ is 3. Their sum is $3a$, and all other rows are perpendicular to $a$.

Seven of the 23 catalogue codes have a dual word of weight one. All possible rows vanish at its unique coordinate, which contradicts $W^{\mathsf T}W=9I$. Fourteen other codes have dual minimum weight three. The remaining two have dual minimum weight four and each has five projective dual words of weight four. Any weight-three word of $C^\perp$ is isotropic and is in $C$, since $C^\perp/C$ is a nondegenerate line. Thus a test for weight three inside a maximal code also detects this case. The published code generators are expanded exactly to verify these counts. [All 23 code checks](triples.txt)

## Triple bound and separate check using the code catalogue

Fix one weight-three dual direction per code. Each possible matrix gives an unordered triple of oriented, mutually orthogonal rows summing to $3a$. To enumerate all triples, take two orthogonal rows $u,v$ with $u\cdot a=v\cdot a=3$ and look for the third row $3a-u-v$. Its norm and its two inner products follow directly or can be checked entrywise.

Suppose $y$ is an oriented row of the triple from a different matrix. Its inner product with the sum of the first triple is 9. All three cross inner products are at most 3, so each must equal 3. Hence a family of size $f$ yields an $f$-clique in the graph of triples, where triples are adjacent if all nine cross inner products equal 3. The exact clique numbers for codes 2, 3, 5, 6, 8, 9, 10, 12, 13, 14, 16, 17, 19 and 20, respectively, are

$$
4, 4, 4, 5, 4, 2, 4, 4, 4, 5, 5, 4, 4, 4 .
$$

This is an upper bound on full families, since each triple would still need to be extended to a full matrix. A second program generates all orthogonal triples directly, tests the original allowed cross-products, identifies vertices with identical open neighborhoods, and tests for six-cliques. [Maximum-clique computation](short_triples.py) · [Independent six-clique check](audit_triples.py)

## Exhaustive coverage from the matrix catalogue alone

Call a code *rootless* here if it has no word of Hamming weight three. For either type of common code, fix the first matrix $W$ among the 2,360 representatives. Let $S$ be its ternary row space. Its dimensions 5, 6, 7 and 8 occur respectively 1, 37, 651 and 1,671 times. We enumerate all maximal self-orthogonal extensions $C\supseteq S$ in the actual coordinates of the representative.

At each step take a basis of $S^\perp/S$, enumerate its isotropic lines and adjoin one. The form descends to the quotient, so every larger self-orthogonal code is reached in this process. Row reduction to a canonical basis identifies repeated subspaces, and a weight-three word remains present under all extensions. The 2,360 anchors give 5,112 rootless branches from 1,857 anchors. The other 503 have no such branch. Overlaps between branches do not affect the upper bound.

An independent check generates all reduced row echelon pivot patterns of dimension $8-r$ directly in the quotient of dimension $17-2r$. It tests total isotropy before lifting the space, checks the per-seed number of maximal isotropic spaces against $\prod_{i=1}^{8-r}(3^i+1)$, and compares the actual rootless canonical bases per anchor. The audit runs on every seed and gives 6,875 maximal extensions. The total also follows from the four rank counts, as 1,671 + 651 × 4 + 37 × 40 + 1 × 1,120 = 6,875. Each of the 5,112 rootless branches has exactly five projective weight-four dual words, verified by expanding its dual. [Extension generation](ternary.py) · [Pivot-pattern audit](audit_extensions.py)

For each of the other 1,763 extensions, choose a weight-three word of the extension itself. Self-orthogonality makes this a dual direction. Restrict its weight-nine row lines to those having inner product 0 or ±3 with every row of the fixed matrix. Form the triple graph on this restricted list by the preceding argument. Each additional matrix would contribute a vertex, and a six-matrix family would require a clique of five additional triples. Including the fixed matrix, the certified upper bounds are 2 in 45 branches, 3 in 159, 4 in 1,518 and 5 in 41. These are bounds from projections onto triples; completion to full matrices is unnecessary in these branches. This covers all 1,763 directly from the matrix catalogue.

## Enumerating unbiased mates and ruling out five simultaneous mates

For each fixed $W,C$, enumerate the weight-nine lines of $C$ and retain precisely the lines whose inner products with every row of $W$ have magnitude 0 or 3. A further matrix unbiased to $W$ is exactly a 17-element mutually orthogonal subset of these candidate lines. Row order and row signs can be discarded independently for each matrix.

For a weight-four dual direction $a$, each of the four oriented rows meeting $a$ agrees with its signs on three of its four support coordinates and vanishes on the fourth. As their sum is $3a$, each support coordinate must be missed exactly once. Conversely, for any four orthogonal rows meeting $a$, Bessel's equality gives that $a$ lies in their span because their four squared projection lengths sum to $4=\|a\|^2$. Every further row then has zero projection. This gives two ways to enumerate all matrices unbiased to $W$.

1. Choose one of the five short dual directions. Test every orthogonal quartet with one row missing each coordinate and complete it by 13 more orthogonal rows. During each completion, a proper coloring of the candidate graph bounds how many further vertices a clique can contain. Finish by computing a maximum clique in the graph on the full matrices. Two vertices are adjacent exactly when all cross-row products are allowed. [Quartet search](frame_search.cpp)
2. Use all five directions simultaneously. For each direction allocate four slots, one for each missed coordinate. Every valid matrix must cover each of the 20 slots exactly once. Choose an uncovered slot, try each eligible row covering it, and remove rows that violate orthogonality or repeat a covered slot. Once every slot is covered, enumerate orthogonal subsets of the required remaining size in increasing order. This last search uses a cardinality test. On the resulting matrices count all cliques of sizes up to five using forward neighbor intersections. [Exact-cover audit](audit_frames.cpp)

For every branch the two implementations agree on the number of row candidates, full matrices and compatible pairs, and on the maximum size after adjoining $W$. Over the 5,112 branches the second search counts 16,715,942 matrices, 125,811,643 pairs, 1,486,117 triangles, **498 four-cliques and zero five-cliques**. These are sums over fixed-anchor branches and can count equivalent or repeated configurations. A six-matrix family containing the anchor would yield a five-clique in this enumeration. Exactly 599 branches have maximum family size three, 4,323 have size four, and 190 have size five. The published family lies in anchor 33, extension 1. Together with the 1,763 other anchored branches and the explicit construction, this proves $W_{\max}(17,9)=5$. [Per-branch census](census.txt) · [Comparison checker](compare.py)
