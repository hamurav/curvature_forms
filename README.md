# Computational supplement to *Curvature-form algebras on partial flag manifolds. I*

This repository accompanies the paper *Curvature-form algebras on partial flag manifolds. I* by G. Nenashev, A. Postnikov, B. Shapiro, M. Shapiro and A. Vaintrob. It contains a self-contained computation for Section 13. Equation, table and theorem numbers below refer to that paper. The programs need no manuscript file or external data.

The 25 rank calculations comprise the 16 flag rows of Table 2, three paths from Table 3, the two smaller graphs in the deletion–contraction example, and the four additional flags needed to cover (b,1,1) for 1 ≤ b ≤ 5. We compute the ranks modulo 65521 and 32749 separately. Either computation together with the integral Schur count suffices to certify all these Hilbert vectors.

The checks also cover all 23 comparisons of team scores, the missing tuple for the path 2–2–2, the interval and four-cycle examples, and the six root systems of Table 4. We verify the degree-two formula (6.3), the graded deletion–contraction identity for (2,2,1,1), and the smaller-path expression for the exact ideal in Corollary 9.2 against the corresponding finite data.

## Reproducing the checks

With Python 3.9 or later and a C++17 compiler available as `c++` (Clang or GCC), run

```sh
python3 -B verify.py
```

Run the command from the top directory of the repository. The program builds its executable in a temporary directory. It verifies the reported vectors, recomputes all pivots and compares them byte for byte with `pivots.txt`. All pivot choices are deterministic. The saved output is in `results.txt`. The largest cases use several hundred megabytes of memory.

## Reading the data

* Each digit in a size string denotes one block. For example, 3211 means (3,2,1,1). All vertices and coordinate indices in the code start at zero.
* In `cases.txt`, each row gives the block sizes, graph, Schur count to be tested and the expected Hilbert vector from degree zero through degree N. Each rank calculation is compared with this vector only after the calculation finishes.
* `complete` and `path` use the given vertex order. For `2211 del`, delete the last edge (between the two singletons) from the complete graph. For `221 contract`, the edges 02 and 12 occur twice and 01 occurs once. These are the only uses of those two modes.
* `counts.py` multiplies the edge factors and block Vandermondes over the integers. It keeps strictly decreasing exponents in each block and subtracts the staircase. For team scores, it instead enumerates bipartite linear orders, adds the contributions of different edges and sorts within each block. It also checks the interval examples and computes the three numbers in Table 4 by Gram determinants, subset sums and the sum of squared multiplicities. Four-bit fields for exponents are adequate for these particular inputs.
* `ranks.cpp` constructs the matrices of exterior forms directly from (2.10) in the graph model (the formula labeled `eq:curv-graph`). For each block it takes traces of successive powers up to the block size. In each degree it forms candidate columns by multiplying these traces by products retained in earlier degrees. A pivot retains the original product. Intermediate coefficients include off-diagonal monomials throughout.
* In testing independence it suffices here to use the rows in which the forward and reverse masks agree. Each such row is, up to sign, a product of the paired variables in (2.9) (the formula labeled `eq:z`). This restriction is just a linear projection. It is applied after multiplication. A nonsingular minor there gives a lower bound for rank in the exterior algebra. Equality of the summed lower bounds with the independently computed integer Schur count, by Theorem 4.3, proves equality degree by degree in characteristic zero. Neither the upper bound nor a printed Hilbert vector is used to choose when to stop row reduction.
* The code uses simultaneous permutations of coordinates within blocks. For a monomial with forward subset F and reverse subset R it sends F to its least representative, carrying R by the same permutation and multiplying the two exterior signs. Any allowed monomial has matching forward and reverse torus weights and matching counts on each edge. These are the two parts of the packed key in the code. This compression does not identify different edge copies.

## Decoding a witness

The fields in `pivots.txt` are size string, graph, prime, half-degree, forward mask in decimal, column index and nonzero pivot before normalization. The reverse mask is the same. There is no record for the unit. Bits run through vertex pairs in lexicographic order, then through edge copies and finally through coordinates in row-major order. All forward one-forms precede all reverse one-forms in each exterior monomial.

The candidate columns start at 0. They run through the nonzero trace generators in vertex order and then in increasing degree at that vertex, using only generators of degree at most the current degree. For each generator of degree j, take the retained columns in degree d−j in the order in which they were discovered. Degree zero consists of the unit. These rules identify the trace monomial of each column recursively. The selected row and column indices in discovery order specify a square minor. Its determinant modulo the prime is the product of the listed pivots in that degree. Earlier rows have zero entries to the left of their leading pivots after elimination, so a later pivot to the left of an earlier one causes no ambiguity.

The calculations address the listed finite cases only. These files are intended to reproduce those cases, with the input sizes and packing limits in the source. For larger graphs the exterior space, integer ranges and running time would have to be reconsidered.

## License and citation

The code is released under the MIT License (see `LICENSE`). If you use it, please cite the paper; `CITATION.cff` gives the details.
