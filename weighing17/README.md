# Mutually unbiased weighing matrices of order 17 and weight 9

The exact maximum is **5**. This research result is unsubmitted. A family of five was published in 2025. The calculation here proves that six cannot coexist. The upper bound uses the published classification of 2,360 individual matrices. The published list of 23 ternary code types supplies a separate check. [Mathematical argument and coverage](PROOF.md) · [23 code cases](triples.txt) · [5,112 anchored branches](census.txt)

## Full replay

Use Python 3.10 or newer with NumPy, a C++20 compiler with standard bit operations, and POSIX sh. The research run used Python 3.12.14, NumPy 2.5.5 and Apple clang 21.0.0 on arm64. Download the matrix classification. Its SHA-256 digest is checked at input.

```sh
curl -fL 'https://www.math.is.tohoku.ac.jp/~munemasa/research/matrices/data/W-17-9.magma' -o W-17-9.magma
sh replay.sh W-17-9.magma
```

Run the command from this directory with the path to the matrix file. To include the separate check on 23 ternary codes, supply the [code catalogue](https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/data/3/17.magma) as the second argument. Use a dash in its place to set a worker count without this optional input, for example `sh replay.sh W-17-9.magma - 6`. Set `PYTHON` or `CXX` to choose different executables; leave Python assertions enabled. The script reproduces the lower bound, all 6,875 extensions including the 1,763 rooted triple bounds, both mate searches and the comparison with the frozen census. No optimization solver is required. The [earlier local investigation](check_published_five.py) separately verifies that each four-matrix subset of the published construction has a unique completion to five.

The [recorded replay](replay-output.txt) gives the per-branch maxima, clique totals and measured wall time.

## Data attribution

The signs in [table15.txt](table15.txt) are transcribed from Table 15 of *Unbiased weighing matrices of weight 9* by Makoto Araya, Masaaki Harada, Hadi Kharaghani, Sho Suda and Wei-Hsuan Yu. Each matrix occupies its own group of lines and uses 2 for −1. [Article and Table 15](https://doi.org/10.1007/s10623-025-01676-y) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
