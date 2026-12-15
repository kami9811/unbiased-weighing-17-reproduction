# Eight-slot residual check for order 18, weight 9

This program checks the five codes with eight-cliques in the first quartet
graph in the dual-distance-four case. The catalogue classification and
the absence of such cliques for the other codes are external inputs.
The check is separate from the nine-slot calculation.

Use the [Harada–Munemasa catalogue](https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/data/3/18.magma)
with SHA-256
`db1110019fa5635f837a433b01ee1996b6b4fa1c9db8a16afcb65e4ad7221412`.
Use Clang or GCC with assertions enabled. Each command runs on one core.

    shasum -a 256 18.magma
    c++ -std=c++17 -O3 residual8.cpp -o residual8
    for id in 134 138 148 151 156
    do
        ./residual8 "$id" < 18.magma || exit 1
    done > actual8.txt
    diff -u expected8.txt actual8.txt

## Method

Read the catalogue and generate all weight-nine lines and the two
projective dual words of weight four, ordered by support. For a fixed
direction each quartet is an orthogonal transversal of the four choices
of missing support position. Verify each oriented sum explicitly.
Enumerate increasing eight-cliques in the first graph by intersecting
candidate lists. For all codes except 148, assign a second quartet at
every slot. In a slot two lines must coincide or be orthogonal. Distinct
slots require absolute inner products at most three.

For each slot retain every line perpendicular to the fixed rows in that
slot and compatible with all other fixed rows. A completion must be a
basis of the orthogonal complement. Choose a remaining nonzero candidate
*p* having the fewest nonorthogonal candidates, including itself. A basis
must contain some line nonorthogonal to *p*. Branch on the first such
line, excluding earlier alternatives and retaining only rows orthogonal
to the selected one. This applies recursively because every remaining
candidate belongs to the new complement. Cache results by exact candidate
set and number required, and stop testing an assignment at its first
impossible slot.

Only code 134 needs all completion lists. If all eight lists are nonempty,
test each of the 28 pairs. For every completion in the first list mark
all lines forbidden by an absolute inner product above three and look for
an entry of the second list avoiding those marks. A failed pair rules out
the assignment.

## Results

| Catalogue ID | First quartets | Eight-cliques | Second assignments | All slots separately feasible | Survivors |
|---|---:|---:|---:|---:|---:|
| 134 | 738 | 3,434,400 | 25,928,336 | 591,264 | 0 |
| 138 | 672 | 13,824 | 6,400 | 0 | 0 |
| 148 | 708 | 4,262,400 | unused | 0 | 0 |
| 151 | 828 | 20,736 | 414,720 | 0 | 0 |
| 156 | 656 | 12,288 | 0 | 0 | 0 |

For code 134 the 591,264 assignments yield 16,555,392 slot pairs, of
which 6,233,008 fail. Every assignment has 4 to 20 failing pairs.
The histogram gives frequencies by number of failing pairs. The completion
count sums the lengths of all eight lists over those assignments, counting
repeated subproblems with multiplicity. The distinct-subproblem count
includes only slots reached before stopping at a failure. For code 148
the second-direction counter stays at zero because the first direction
alone suffices.
